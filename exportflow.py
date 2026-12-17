# -*- coding: utf-8 -*-
"""
Spyder Editor

This is a temporary script file.
"""

import os
import shutil
from prefect import task, flow, get_run_logger
from prefect.task_runners import ConcurrentTaskRunner
from pathlib import Path
import multiprocessing
import yaml
from ensemble_models import sync_solvent, ensemble_merge
import gemmi
import numpy as np
from prefect.context import get_run_context
from datetime import datetime
import traceback
import json
import argparse
from ligands.utils import consolidate_lig_restraints

with open("config.yaml", "r") as yaml_file:
    config = yaml.safe_load(yaml_file)

EXPORT_DATA_DIRECTORY = config["exportflow"]["export_data_directory"]
PANDDA_ANALYSE_DIRECTORY = config["exportflow"]["pandda_analyse_directory"]

EXPORT_FILE_LIST = config["exportflow"]["export_list"]
with open(EXPORT_FILE_LIST, "r") as f:
    export_list = [line.strip() for line in f]


def parse_skip_tuples(value: str) -> list[tuple[str, int, str]]:
    try:
        raw = json.loads(value)
    except json.JSONDecodeError as e:
        raise argparse.ArgumentTypeError(
            f"Invalid JSON for skip tuples: {e.msg}"
        ) from e

    if not isinstance(raw, list):
        raise argparse.ArgumentTypeError("Expected a list.")

    out = []
    for i, item in enumerate(raw):
        if not (isinstance(item, list) and len(item) == 3):
            raise argparse.ArgumentTypeError(
                f"Entry {i} must be [chain, seqid, resname]."
            )
        chain, seqid, resname = item
        if not isinstance(chain, str):
            raise argparse.ArgumentTypeError(f"Entry {i}: chain must be str.")
        if not isinstance(seqid, int):
            raise argparse.ArgumentTypeError(f"Entry {i}: seqid must be int.")
        if not isinstance(resname, str):
            raise argparse.ArgumentTypeError(f"Entry {i}: resname must be str.")
        out.append((chain, seqid, resname))

    return out

# Command-line argument parsing
# -------------------------------------------------
parser = argparse.ArgumentParser(
    description="Export flow script",
    add_help=True
)

parser.add_argument(
    "--datasets",
    type=str,
    default=None,
    help="Comma-separated list of datasets to process (e.g. d1,d2,d3)"
)

parser.add_argument(
    "--eps",
    type=float,
    default=3.3,
    help="epsilon parameter for DBSCAN clustering during occupancy cluster assignment"
)

parser.add_argument(
    "--ignore_datasets",
    type=str,
    default=None,
    help="Skip these datasets when exporting"
)

parser.add_argument(
    "--mix_coeff",
    type=float,
    default=0.5,
    help="proportion of acceptor, donor mix, similar concept to bdc, value of [0,1]"
)

parser.add_argument(
    "--donor_solvent_threshold_dist",
    type=float,
    default=2,
    help="threshold distance which raises an exception if donor solvent altlocs are further apart than this distance in Angstroms",
)

parser.add_argument(
    "--skip_acceptor_solvent_tuples","--skip-acceptor-solvent-tuples",
    type=parse_skip_tuples,
    default=[],
    help='JSON list, e.g. [["A",1556,"HOH"],["B",902,"HOH"]]'
)

parser.add_argument(
    "--skip_clash_check","--skip-clash-check",
    action="store_true",
    help="Skip clash check during export"
)

parser.add_argument(
    "--skip_chain_mismatch_check","--skip-chain-mismatch-check",
    action="store_true",
    help="Skip the donor/acceptor chain name mismatch check during validation"
)

parser.add_argument(
    "--skip_validation","--skip-validation",
    action="store_true",
    help="Skip all validation checks (chain mismatch, clash, solvent clash, B-factor) and treat every dataset as validated"
)

parser.add_argument(
    "--solvent_chain_name", "--solvent-chain-name",
    type=str,
    default=None,
    help="Name of the ensemble model solvent chain"
)

args, _unknown = parser.parse_known_args()

if args.datasets:
    requested_datasets = {
        d.strip() for d in args.datasets.split(",") if d.strip()
    }

    original_count = len(export_list)
    export_list = [d for d in export_list if d in requested_datasets]

    print("Filtering datasets via --datasets")
    print(f"Requested: {sorted(requested_datasets)}")
    print(f"Kept {len(export_list)} of {original_count} datasets")

    if not export_list:
        raise ValueError(
            "No datasets remain after filtering with --datasets."
        )

if args.ignore_datasets:
    ignored_datasets = {
        d.strip() for d in args.ignore_datasets.split(",") if d.strip()
    }
    export_list = [d for d in export_list if d not in ignored_datasets]
    print("ignoring datasets")
    print(f"Ignored: {sorted(ignored_datasets)}")

GROUND_BASENAME = config["exportflow"]["ground_basename"]
CHANGED_BASENAME = config["exportflow"]["changed_basename"]
ENSEMBLE_BASENAME = config["exportflow"]["ensemble_basename"]
VALIDATE_ONLY = config["exportflow"]["validate_only"]

if Path(PANDDA_ANALYSE_DIRECTORY).parts[:6] != Path(EXPORT_DATA_DIRECTORY).parts[:6]:
    raise Exception("Double check export and analyse directories, they should match.")

dir_dict = {
    sample: {
        "source_dir": Path(PANDDA_ANALYSE_DIRECTORY) / Path(sample),
        "export_dir": Path(EXPORT_DATA_DIRECTORY) / Path(sample),
        "ensemble": Path(EXPORT_DATA_DIRECTORY)
        / Path(f"{sample}/{sample}-{ENSEMBLE_BASENAME}.pdb"),
        "restraints": Path(EXPORT_DATA_DIRECTORY)
        / Path(f"{sample}/{sample}-{ENSEMBLE_BASENAME}.ff-refmac.params"),
        "skip_clash_check": args.skip_clash_check,
        "skip_chain_mismatch_check": args.skip_chain_mismatch_check,
    }
    for sample in export_list
}

source_dir_list = [v["source_dir"].is_dir() for v in dir_dict.values()]

if not all(source_dir_list):
    missing_dirs = [
        v["source_dir"] for v in dir_dict.values() if not v["source_dir"].is_dir()
    ]
    raise Exception(f"no analyse directories found for {missing_dirs}")

for sample, dirs in dir_dict.items():
    d = dirs["source_dir"]

    event_maps = list(d.glob("*event*.ccp4"))
    average_map = list(d.glob("*average*.ccp4"))
    ligand_files = list(d.glob("ligand_files/*_[0-9][0-9].cif")) + list(
        d.glob("ligand_files/*_[0-9][0-9].pdb")
    )

    # symlinks
    ground_state = list(d.glob(f"*{GROUND_BASENAME}*.pdb"))
    ground_state_reflections = list(d.glob(f"*{GROUND_BASENAME}*.mtz"))
    changed_state = list(d.glob(f"modelled_structures/*{CHANGED_BASENAME}*.pdb"))

    dir_dict[sample].update(
        {
            "xtal_id": sample,
            "event_maps": event_maps,
            "average_map": average_map,
            "ligand_files": ligand_files,
            "ground_state": ground_state,
            "ground_state_reflections": ground_state_reflections,
            "changed_state": changed_state,
            "messages": [],

        }
    )

def record_message(
        dir_dict: dict,
        stage: str,
        level: str,
        message: str,
        exc: Exception=None,
):
    entry = {
        'time': datetime.utcnow().isoformat(),
        'stage': stage,
        'level': level,
        'message': message,
    }
    if exc is not None:
        entry['exception'] = repr(exc)
        entry['traceback'] = traceback.format_exc()
    
    dir_dict['messages'].append(entry)


@task(name="validate", tags=["validate_job"])
def validate(dir_dict: dict):
    logger = get_run_logger()

    if args.skip_validation:
        record_message(
            dir_dict,
            stage=get_run_context().task_run.name,
            level='info',
            message='validation skipped via --skip_validation'
        )
        dir_dict['validate_ok'] = True
        return dir_dict

    lig_labels: set=set(['UNL'] + [str(k).zfill(2) for k in range(100)])
    try:

        print(dir_dict["ground_state"])
        ground = gemmi.read_structure(str(dir_dict["ground_state"][0]))
        changed = gemmi.read_structure(str(dir_dict["changed_state"][0]))

        # chain mismatch check, allow mismatch for pure solvent chains
        if dir_dict.get('skip_chain_mismatch_check', False) == False:
            ground_chains = {c.name for m in ground for c in m for r in c if r.name != 'HOH'}
            changed_chains = {c.name for m in changed for c in m for r in c if r.name != 'HOH'}

            if ground_chains != changed_chains:
                raise Exception(f"Mismatching chain names between donor/acceptor states for {dir_dict}")

        # check for clash with placed fragments/ligands
        if dir_dict.get('skip_clash_check', False) == False:
            ns = gemmi.NeighborSearch(changed, 2.2, 0) # within 2.2A of model 0
            for nc, chain in enumerate(changed[0]):
                for nr, res in enumerate(chain):
                    for na, atom in enumerate(res):
                        if res.name not in lig_labels:
                            ns.add_atom(atom, nc, nr, na)
            lig_atoms = [a for c in changed[0] for r in c for a in r if r.name in lig_labels]
            if not lig_atoms:
                raise Exception(f"No ligand atoms found for {dir_dict}")
            coordination_ions = [gemmi.Element('ZN')]
            for atom in lig_atoms:
                neighbors = ns.find_atoms(atom.pos)
                clashes = [
                    neighbor
                    for neighbor in neighbors
                    if ns.dist(atom.pos, neighbor.pos) < (
                        1.9
                        if atom.element in coordination_ions or neighbor.element in coordination_ions
                        else 2.2
                    )
                ]
                if clashes:
                    raise Exception(f'found clashing atoms near {atom} for {dir_dict}')

        # water clash
        sync_solvent.check_for_solvent_clash(ground)
        sync_solvent.check_for_solvent_clash(changed)

        # ion/lig/nonpolymer clash
        sync_solvent.check_for_nonpolymer_clashes(ground)
        sync_solvent.check_for_nonpolymer_clashes(changed)

        ground_atoms = [a for m in ground for c in m for r in c for a in r]
        changed_atoms = [a for m in changed for c in m for r in c for a in r]

        # check for b_aniso
        if any([b_eq > 0 for b_eq in [b.b_eq() for b in ground_atoms]]):
            raise Exception(f"Detected aniso adp in ground state for {dir_dict}")

        if np.mean(np.array([a.b_iso for a in ground_atoms])) < 5:
            raise Exception(f"suspiciously low B-factor for {dir_dict}")
        
        record_message(
            dir_dict,
            stage=get_run_context().task_run.name,
            level='info',
            message='validation passed'
        )
        dir_dict['validate_ok'] = True

    except Exception as e:
        print(f"CAUGHT VALIDATION EXCEPTION {e} FOR {dir_dict['xtal_id']}")
        record_message(
            dir_dict,
            stage=get_run_context().task_run.name,
            level='error',
            message=str(e),
            exc=e,
        )
        dir_dict['validate_ok'] = False

    return dir_dict


@task(name="make_export_dir", tags=["make_export_dir_job"])
def make_export_dir(dir_dict: dict):
    Path(dir_dict["export_dir"]).mkdir(parents=True, exist_ok=True)
    return dir_dict


@task(name="merge_ensemble", tags=["merge_ensemble_job"])
def merge_ensemble(dir_dict: dict, write_files=True):
    logger = get_run_logger()

    if dir_dict['validate_ok'] == False:
        record_message(
            dir_dict,
            stage=get_run_context().task_run.name,
            level='info',
            message='skipped due to validation fail'
        )
        return dir_dict

    try:
        ground = gemmi.read_structure(str(dir_dict["ground_state"][0]))
        changed = gemmi.read_structure(str(dir_dict["changed_state"][0]))
        em = ensemble_merge.EnsembleMerger(
            changed,
            ground,
            dir_dict["xtal_id"],
            bdc=args.mix_coeff,
            occupancy_kwargs={"eps": args.eps, "min_samples": 2},
            sync_solvent=True,
            threshold=args.donor_solvent_threshold_dist,
            skip_solvent_tuples=args.skip_acceptor_solvent_tuples,
            solvent_chain_name=args.solvent_chain_name,
        )
        em.run()

        if write_files:
            # write model/restraint files to avoid passing anything to next task
            em.acceptor.write_pdb(str(dir_dict["ensemble"]))
            with open(dir_dict["restraints"], "w") as f:
                f.write(em.refmac_restraints_to_string())

        record_message(
            dir_dict,
            stage=get_run_context().task_run.name,
            level='info',
            message='ensemble merge passed',
        )

        dir_dict['ensemble_merge_ok'] = True

    except Exception as e:


        print(f"ENSEMBLE MERGE TASK FAILED xtal_id {dir_dict['xtal_id']} {e}")
        record_message(
            dir_dict,
            stage=get_run_context().task_run.name,
            level='error',
            message=str(e),
            exc=e,
        )

        dir_dict['ensemble_merge_ok'] = False
        if not VALIDATE_ONLY:
            raise

    return dir_dict


@task(name="copy_files", tags=["copy_files_job"])
def copy_files(dir_dict: dict):

    if dir_dict['ensemble_merge_ok']:
        d = dir_dict["export_dir"]
        files = (
            dir_dict["ground_state"]
            + dir_dict["changed_state"]
            + dir_dict["event_maps"]
            + dir_dict["ligand_files"]
            + dir_dict["ground_state_reflections"]
            + dir_dict["average_map"]
        )
        for f in files:
            dst = Path(d) / Path(f).name
            try:
                shutil.copy2(f, dst, follow_symlinks=True)
            except PermissionError:
                shutil.copyfile(f, dst, follow_symlinks=True)

    return dir_dict

@task(name="event_ccp4_to_mtz", tags=["event_ccp4_to_mtz"])
def event_ccp4_to_mtz(dir_dict: dict):

    def complex_asu_data_to_mtz(
        data: gemmi.ComplexAsuData,
        f_label="F",
        phi_label="PHI",
        dataset_name="default",
    ):
        mtz = gemmi.Mtz(with_base=True)   # adds H K L
        mtz.spacegroup = data.spacegroup
        mtz.cell = data.unit_cell

        mtz.add_dataset(dataset_name)
        mtz.add_column(f_label, "F")
        mtz.add_column(phi_label, "P")

        mtz.set_data(data)
        mtz.update_reso()

        return mtz
    
    if dir_dict['ensemble_merge_ok']:
        if not dir_dict["ground_state_reflections"]:
            return dir_dict

        ground_state_mtz_path = dir_dict["export_dir"] / Path(dir_dict["ground_state_reflections"][0]).name
        ground_state_mtz = gemmi.read_mtz_file(str(ground_state_mtz_path))
        dmin = ground_state_mtz.resolution_high()

        for event_map in dir_dict["event_maps"]:
            ccp4_path = dir_dict["export_dir"] / event_map.name
            if not ccp4_path.exists():
                continue

            ccp4_map = gemmi.read_ccp4_map(str(ccp4_path), setup=True)
            ccp4_map.grid.spacegroup = gemmi.SpaceGroup("P 1")
            ccp4_map.update_ccp4_header()

            fphi = gemmi.transform_map_to_f_phi(ccp4_map.grid)
            complex_asu_data = fphi.prepare_asu_data(dmin=dmin)

            mtz = complex_asu_data_to_mtz(
                complex_asu_data,
                f_label="FWT",
                phi_label="PHWT",
                dataset_name=event_map.stem,
            )
            mtz.write_to_file(str(dir_dict["export_dir"] / f"{event_map.stem}.mtz"))

    return dir_dict

@task(name="combine_lig_restraints", tags=["combine_lig_restraints"])
def combine_lig_restraints(dir_dict: dict):
    if not dir_dict['ensemble_merge_ok']:
        return dir_dict

    lig_restraints_doc = consolidate_lig_restraints(dir_dict["ligand_files"])
    lig_restraints_path = dir_dict["export_dir"] / f"{dir_dict['xtal_id']}_lig.cif"
    lig_restraints_doc.write_file(str(lig_restraints_path))
    return dir_dict



@flow(name="export_flow", task_runner=ConcurrentTaskRunner)
def export_flow(jobs, **kwargs):

    if VALIDATE_ONLY:
        validate_output = validate.map(jobs)
        ensemble_output = merge_ensemble.map(validate_output, write_files=False)
        return ensemble_output
    else:
        validate_output = validate.map(jobs)
        make_dir_output = make_export_dir.map(validate_output)
        merge_output = merge_ensemble.map(make_dir_output)
        # Surface the original merge exception before scheduling dependent tasks.
        for future in merge_output:
            future.result()
        copy_output = copy_files.map(merge_output)
        combine_lig_restraints_output = combine_lig_restraints.map(copy_output)
        event_ccp4_to_mtz_output = event_ccp4_to_mtz.map(combine_lig_restraints_output)
        return event_ccp4_to_mtz_output


if __name__ == "__main__":
    n_cpus = multiprocessing.cpu_count()
    if n_cpus < 30:
        n_chunks = 2
    else:
        n_chunks = 2
    jobs_list = list(dir_dict.values())
    job_chunks = [
        jobs_list[i : i + n_chunks] for i in range(0, len(jobs_list), n_chunks)
    ]

    all_results = []
    for chunk in job_chunks:
        chunk_results = export_flow(chunk)
        all_results.extend([r.result() for r in chunk_results])

    with open("validate.json", 'w') as f:
        json.dump(all_results, f, indent=2, default=str)
