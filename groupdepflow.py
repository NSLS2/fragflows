import argparse
from pathlib import Path
import sys
import gemmi
import pandas as pd
import yaml
from deposition.make_cifs import assemble_group_changed_state_cifs
from deposition.cif_blocks import dimple_mtz_to_cif_block
from deposition.tables import generate_refinement_table, generate_event_table, generate_refinement_validation_table
from validation.cif_checks import (
    diffrn_ids_disjoint_check,
    ground_mtz_to_cif_check,
    has_ligand,
    count_ligands,
    count_event_blocks,
    cif_loop_check,
    diffrn_id_check,
    has_refine_tags,
    map_ligands_to_events,
    mixed_ligand_names,
    r_work_free_label_consistency_check,
    soaked_compound_check,
    poly_entity_check
)
from collections import defaultdict
import os

import os

from deposition.legacy import (
    build_ground_structure_factor_cif,
    build_ground_structure_cif,
    _collect_dimple_metadata,
)
from fragflows_db.utils import sha256sum


# Load yaml config parameters

with open("config.yaml", "r") as yaml_file:
    config = yaml.safe_load(yaml_file)

cfg = config["groupdepflow"]
GROUP_DEP_DIR = cfg["groupdep_directory"]
REFINEMENT_CSV = cfg["refinement_csv"]
EVENT_CSV = cfg["event_csv"]
TEMPLATE_CIF = cfg["template_cif"]
LIGAND_CSV = cfg["ligand_csv"]
PANDDA_INPUT_DIR = cfg["pandda_input_dir"]
PANDDA_ALL_DATASETS_CSV = cfg["pandda_all_datasets_csv"]
GROUP_DEP_CSV = cfg["groupdep_xray_csv"]
EXPORT_DATA_DIRECTORY = cfg["export_data_directory"]
FILTERED_XRAY_CSV = cfg["filtered_xray_csv"]
PANDDA_ANALYSE_EVENT_CSV = cfg["pandda_analyse_event_csv"]
TARGET_NAME = cfg["target_name"] #fancy target name for the CIF metadata, e.g. "Cyclophilin D"
GROUP_DEP_SPACEGROUP = cfg["spacegroup"] #spacegroup for the group deposition CIFs, e.g. "P65"
CHUNK_SIZE = 5
LIGAND_NAMES = {"UNL"}|{str(k).zfill(2) for k in range(100)}

# load dataframes
refinement_df = None
event_df = None
try:
    refinement_df = pd.read_csv(REFINEMENT_CSV)
    event_df = pd.read_csv(EVENT_CSV)
except FileNotFoundError as e:
    print(f"Warning: Could not load CSV files: {e}")
    print("Note: refinement_df and event_df will be None. Use --precheck to generate them first.")

group_dep_df = None
try:
    group_dep_df = pd.read_csv(GROUP_DEP_CSV)
except FileNotFoundError as e:
    print(f"Warning: Could not load GROUP_DEP_CSV: {e}")
    print("Note: group_dep_df will be None. Use --precheck to generate it first.")

if 'mtz_checksum' in group_dep_df.columns:
    print(f'found existing mtz_checksum column in {GROUP_DEP_CSV} continuing...')
else:
    print(f'no existing mtz_checksum column in {GROUP_DEP_CSV}, calculating mtz checksums')
    for row in group_dep_df.iterrows():
        idx, data = row
        mtz_file = data['mtz_path']
        mtz_checksum = sha256sum(mtz_file)
        group_dep_df.at[idx, 'mtz_checksum'] = mtz_checksum
        print(f"Calculated mtz_checksum for {mtz_file}: {mtz_checksum}")

ligand_df = pd.read_csv(LIGAND_CSV)
group_dep_dir = GROUP_DEP_DIR
all_data_combined_df = pd.read_csv(
    PANDDA_ALL_DATASETS_CSV
)
if 'rejection_reason' in all_data_combined_df.columns:
    all_data_combined_df = all_data_combined_df[all_data_combined_df['rejection_reason'].isna()]

def run_assemble_group_changed_state_cifs(only_validate: bool = False, dataset_list=None):

    if refinement_df is None or event_df is None or group_dep_df is None:
        raise RuntimeError(
            "refinement_df, event_df, or group_dep_df not loaded. "
            "Run with --precheck first to generate these CSV files, or ensure "
            f"{REFINEMENT_CSV}, {EVENT_CSV}, and {GROUP_DEP_CSV} exist."
        )

    if not only_validate:
        assemble_group_changed_state_cifs(
            refinement_df, event_df, group_dep_dir, TEMPLATE_CIF, ligand_df, dataset_list=dataset_list
        )
    # check that files are generated for each xtal_id in refinement_df
    for xtal_id in (dataset_list if dataset_list is not None else refinement_df["xtal_id"]):
        sf_cif_path = f"{group_dep_dir}/{xtal_id}-sf.cif"
        assert Path(sf_cif_path).exists(), f"missing {sf_cif_path}"
        cif_path = f"{group_dep_dir}/{xtal_id}.cif"
        assert Path(cif_path).exists(), f"missing {cif_path}"

        # validation checks
        assert has_ligand(cif_path, LIGAND_NAMES), f"ligand UNL or '00,01,...'not found in {cif_path}"
        assert not mixed_ligand_names(cif_path), f"mixed ligand names found in {cif_path}"
        ligand_count = count_ligands(cif_path, LIGAND_NAMES)
        event_count = count_event_blocks(sf_cif_path)
        assert (
            event_count <= ligand_count
        ), f"more event blocks ({event_count}) than ligands ({ligand_count}) in {xtal_id}"
        assert has_refine_tags(cif_path), f"missing refine tags in {cif_path}"

        poly_entity_check(cif_path)
        cif_loop_check(cif_path)
        diffrn_id_check(sf_cif_path, xtal_id)
        diffrn_id_check(cif_path, xtal_id)
        map_ligands_to_events(cif_path, sf_cif_path, ligand_names=LIGAND_NAMES)
        soaked_compound_check(sf_cif_path, ligand_df)
        r_work_free_label_consistency_check(cif_path, sf_cif_path)


def create_ground_state_cifs():
    if group_dep_df is None:
        raise RuntimeError(
            "group_dep_df not loaded. "
            "Run with --precheck first to generate GROUP_DEP_CSV, or ensure "
            f"{GROUP_DEP_CSV} exists."
        )
    
    group_dep_set = [
    k[:-4]
    for k in os.listdir(
        GROUP_DEP_DIR
    )
    if k.endswith(".cif") and "-sf.cif" not in k
    ]
    print(group_dep_set)
    unmodelled_xtal_ids = [
        d for d in all_data_combined_df["dtag"] if d not in group_dep_set
    ]
    unmodelled_xtal_ids = sorted(unmodelled_xtal_ids, key=lambda x: int("".join(ch for ch in x.rsplit("-", 1)[-1] if ch.isdigit() or ch == "0")))
    print(unmodelled_xtal_ids)

    # ground state identifier
    ground_state_identifiers = set([s.split("-")[0] for s in unmodelled_xtal_ids])

    # structure factor cifs, multi-block single file
    if len(ground_state_identifiers) != 1:
        raise ValueError(f"expected exactly one ground state identifier, found: {ground_state_identifiers}")
    ground_state_id = ground_state_identifiers.pop()

    #extract crystal growth conditions
    template_block = gemmi.cif.read_file(TEMPLATE_CIF)[0]
    exptl_crystal_grow_pH = template_block.find_pair('_exptl_crystal_grow.pH')[1]
    exptl_crystal_grow_temp = template_block.find_pair('_exptl_crystal_grow.temp')[1]
    exptl_crystal_grow_pdbx_details = template_block.find_pair('_exptl_crystal_grow.pdbx_details')[1]

    d = build_ground_structure_factor_cif(
        group_dep_df,
        ligand_df,
        PANDDA_INPUT_DIR,
        unmodelled_xtal_ids,
        exptl_crystal_grow_pH=exptl_crystal_grow_pH if exptl_crystal_grow_pH else "?",
        exptl_crystal_grow_temp=exptl_crystal_grow_temp if exptl_crystal_grow_temp else "?",
        exptl_crystal_grow_pdbx_details=exptl_crystal_grow_pdbx_details if exptl_crystal_grow_pdbx_details else "?",
        group_dep_spacegroup=GROUP_DEP_SPACEGROUP
    )
    assert d is not None
    d.write_file(f"{GROUP_DEP_DIR}/{ground_state_id}_ground-sf.cif")
    assert Path(f"{GROUP_DEP_DIR}/{ground_state_id}_ground-sf.cif").exists()

    # now the structure cif, which requires collecting metadata from the dimple logs and PDBs
    # there will be one block and one structure for all
    dimple_metadata = _collect_dimple_metadata(PANDDA_INPUT_DIR, group_dep_df, unmodelled_xtal_ids)

    ground_mtz_to_cif_check(
        dimple_metadata,
        f"{GROUP_DEP_DIR}/{ground_state_id}_ground-sf.cif"
    )

    doc = build_ground_structure_cif(
        group_dep_df,
        [unmodelled_xtal_ids[0]],
        TEMPLATE_CIF,
        dimple_metadata,
        target_name=TARGET_NAME,
    )
    assert doc is not None
    doc.write_file(f"{GROUP_DEP_DIR}/{ground_state_id}_ground.cif")
    assert Path(f"{GROUP_DEP_DIR}/{ground_state_id}_ground.cif").exists()
    poly_entity_check(f"{GROUP_DEP_DIR}/{ground_state_id}_ground.cif")
    r_work_free_label_consistency_check(f"{GROUP_DEP_DIR}/{ground_state_id}_ground.cif", f"{GROUP_DEP_DIR}/{ground_state_id}_ground-sf.cif")



def create_group_dep_index(group_dep_dir: str):
    f_index = defaultdict(dict)
    group_dep_path = Path(group_dep_dir)

    for f in sorted(group_dep_path.glob("*.cif")):
        name = f.name
        if name.endswith("-sf.cif"):
            k = name[:-7]
            f_index[k]["sf"] = name
        else:
            k = name[:-4]
            f_index[k]["model"] = name

    missing = [
        k for k, v in f_index.items() if "model" not in v or "sf" not in v
    ]
    if missing:
        raise ValueError(f"missing model/sf CIF pair(s) for: {', '.join(sorted(missing))}")

    index_path = group_dep_path / "index.txt"
    with open(index_path, "w") as i:
        for k in sorted(f_index):
            v = f_index[k]
            i.writelines(f"label: {k}\nmodel: {v['model']}\nsf: {v['sf']}\n")


def run_prechecks():
    """Generate refinement, event, and refinement validation table CSVs from pandda export."""
    from datetime import datetime
    
    # Generate filenames with format: targetname.YYYYMMDD.stepname.csv
    target_name_lower = TARGET_NAME.lower().replace(" ", "_") # remove spaces
    date_str = datetime.now().strftime("%Y%m%d")
    
    refinement_csv_path = f"{target_name_lower}.{date_str}.refinement.csv"
    event_csv_path = f"{target_name_lower}.{date_str}.event.csv"
    validation_csv_path = f"{target_name_lower}.{date_str}.refinement_validation.csv"
    
    print("Generating refinement table from pandda export...")
    df_refinement = generate_refinement_table(EXPORT_DATA_DIRECTORY, GROUP_DEP_CSV, LIGAND_CSV)
    df_refinement.to_csv(refinement_csv_path, index=False)
    print(f"Refinement table saved to {refinement_csv_path}")

    print("Generating event table...")
    df_event = generate_event_table(EXPORT_DATA_DIRECTORY, PANDDA_ANALYSE_EVENT_CSV, refinement_csv_path)
    df_event.to_csv(event_csv_path, index=False)
    print(f"Event table saved to {event_csv_path}")

    print("Generating refinement validation table...")
    df_validation = generate_refinement_validation_table(refinement_csv_path, event_csv_path, basename='XXXX')
    df_validation.to_csv(validation_csv_path, index=False)
    print(f"Refinement validation table saved to {validation_csv_path}")

    print("Pre-checks completed successfully!")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--validate",
        action="store_true",
        help="Only run validation checks on existing CIF files; skip CIF assembly.",
    )
    parser.add_argument(
        "--datasets",
        type=str,
        default=None,
        help="Comma-separated list of changed state dataset IDs to process (default: all datasets in refinement CSV).",
    )
    parser.add_argument(
        "--ground","--ground-only","--ground_only",
        action="store_true",
        help="only generate the ground state",
    )

    parser.add_argument(
        "--precheck",
        action="store_true",
        help="Run pre-checks, and generate refinement, event, and refinement validation table CSVs before preparing groupdep files.",
    )
    args = parser.parse_args()

    if args.precheck:
        run_prechecks()  # Assuming there is a function to handle pre-checks
        sys.exit(0)

    if args.ground:
        create_ground_state_cifs()
        sys.exit(0)

    if args.datasets:
        dataset_list = [d.strip() for d in args.datasets.split(",")]
        run_assemble_group_changed_state_cifs(only_validate=args.validate, dataset_list=dataset_list)
    else:
        run_assemble_group_changed_state_cifs(only_validate=args.validate)
        create_ground_state_cifs()

    diffrn_ids_disjoint_check(GROUP_DEP_DIR)
    create_group_dep_index(GROUP_DEP_DIR)
