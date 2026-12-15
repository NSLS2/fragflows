## Group deposition preparation

You have completed modeling, autorefinement, and inspected all autorefined output. Now the final step is to compile this information into mmcif files for bulk upload to the RCSB's groupdep portal. The following preparation steps are:

1. Edit template mmcif files with key sample information
2. Edit fragflows `config.yaml` groupdepflow block
3. Run groupdepflow prechecks
4. Inspect precheck generated validation files
5. Make your groupdep output directory
6. Re-edit `config.yaml`
7. Run groupdepflow
8. Compress groupdepflow output directory to `*.tar.gz`
9. Upload `*.tar.gz` to RCSB group dep portal

### 1. Edit template mmcif files with key sample information

This info is typically provided manually through the onedep interface in a conventional deposition. For group depositions, we will edit a template CIF file. Information in this file will be propagated to all files in the group deposition, so edit this carefully.

In your fragflows directory you will see `data_template_Xray_GroupDep.example.cif`. Rename this to have a distinct name, e.g. `data_template_Xray_GroupDep.myproject.cif`.

Some general points:
- Cif item and values must have paired texts, empty values are indicated with "?" char
- Cif values that are strings cannot have spaces and must be bracketed with "", e.g. "SUBJECT OF INVESTIGATION"
- Cif loops (tables) needed to have the keys immediatelly following `loop_` followed by the values
- See https://mmcif.wwpdb.org/ for further information, allowed ranges of keys can be found at this link listed by category. If you are unsure about any value, please check the dictionary definitions first.
- There are 22 sections of the template file that will need editing or inspection.
- Reach out to NSLS-II XCFS staff for support of deposition of fragflows-generated files, we are here to help.

Here we will walk through each section and provide guidance on the appropriate edits.

The `_audit_conform` section can be left as is, this was the version provided to NSLS-II staff (as of April 2026).
```yaml
_audit_conform.dict_name       mmcif_pdbx.dic 
_audit_conform.dict_version    5.287 
_audit_conform.dict_location   http://mmcif.pdb.org/dictionaries/ascii/mmcif_pdbx.dic
```

The `_pdbx_database_status` section is where you indicate your preference on whether coordinates should be "RELEASE NOW" or "HOLD FOR PUBLICATION"
```yaml
# 
#_pdbx_database_status category below records author's instruction on information release 
#            
_pdbx_database_status.entry_id                       ToBeAssigned
_pdbx_database_status.dep_release_code_coordinates   "RELEASE NOW"
_pdbx_database_status.dep_release_code_sequence      "RELEASE NOW"
_pdbx_database_status.title_suppression              ?
_pdbx_database_status.status_code                    PROC
#
```


Grant or funding information is in the `_pdbx_audit_support` loop. Please include our DOE-BER and NIH P30 grants in your list, these contribute to the operation of our facility.
```yaml
##### audit_group #####
#
#_pdbx_audit_support category below records information about grant support
#
loop_
_pdbx_audit_support.ordinal
_pdbx_audit_support.funding_organization
_pdbx_audit_support.country
_pdbx_audit_support.grant_number
1 "National Institutes of Health/National Institute of General Medical Sciences (NIH/NIGMS)" "United States" P30GM133893
2 "Department of Energy (DOE, United States)" "United States" KP1605010
```

Authors that have contributed to the structure solution are listed in the `_audit_author` loop, which is different from the citation authors.
```yaml
#_audit_author category below records list of authors who have contributed to the structure solution
#Name must be provided as quoted text of lastname, comma, a space, and firstname initial with dot
#            
loop_
_audit_author.pdbx_ordinal
_audit_author.name
_audit_author.identifier_ORCID
1 "Meeks, K.R." 0000-0001-9024-6255
2 "Kreitler, D.F." 0000-0003-4758-7913
3 "Lazo, E.O." 0000-0001-8941-301X

```

The `_pdbx_contact_author` is an author that the RCSB PDB can get get in touch with about the deposition.
```yaml
#
#_pdbx_contact_author category below records list of authors who should receive communication regarding the deposition
#Each entry must have at least one author with _pdbx_contact_author.role of "principal investigator/group leader"
#The depositor, if not PI herself/himself, must provide her/his own contact information
#_pdbx_contact_author.identifier_ORCID is mandatory, please go to https://orcid.org/ to verify or apply
#
loop_
_pdbx_contact_author.id           
_pdbx_contact_author.name_last           
_pdbx_contact_author.name_first          
_pdbx_contact_author.name_mi             
_pdbx_contact_author.address_1           
_pdbx_contact_author.address_2           
_pdbx_contact_author.city                
_pdbx_contact_author.state_province      
_pdbx_contact_author.postal_code         
_pdbx_contact_author.country             
_pdbx_contact_author.email               
_pdbx_contact_author.phone               
_pdbx_contact_author.role                
_pdbx_contact_author.organization_type   
_pdbx_contact_author.identifier_ORCID    
1 Kreitler Dale F "745 Brookhaven Ave." ? Upton NY 11973 "United States" dkreitler@bnl.gov 631-344-7318 "principal investigator/group leader" government 0000-0003-4758-7913
2 Lazo Edwin O  "745 Brookhaven Ave." ? Upton NY 11973 "United States" elazo@bnl.gov 631-344-7247 "principal investigator/group leader" government 0000-0001-8941-301X
#_pdbx_deposit_group category below records Group information only for GroupDep deposition
```

The `_pdbx_deposit_group` is a unique key reserved for RCSB PDB group depositions, this key will be assigned to each individual entry within the group deposition, and to our knowledge is currently the only available method for automatically associating related structures (as of 20261210). You may also include a description of these data highlighting the use of "evidence" or "event" maps for determining ligand placement. Many consumers of PDB data are unfamiliar with the nature of these large datasets, and the description field is one of the few opportunities we have to explain ourselves. In the future we predict that the majority of PDB data consumers will be AI agents, so we aim to be as explicit as possible. At a minimum we recommend including the library names (if public/commercial) and the location or format of any unique soaking metadata.
```yaml
#
_pdbx_deposit_group.group_id            ToBeAssigned
_pdbx_deposit_group.group_title         "PanDDA analysis group deposition of Mycobacterium tuberculosis FtsZ fragment screen"
_pdbx_deposit_group.group_description   "M. tuberculosis FtsZ fragment screen against Enamine DSI-poised and Life Chemicals fragment diversity set #3 libraries. Ligands in DMSO were acoustically transferred to crystal drops. Refined ensemble models for hit ligands placed into PanDDA event maps. Changed and ground states within ensembles are designated with altloc labels for each atom. Atoms with no altlocs are assumed to be in the same position in each state. Event maps are primary binding evidence and are appended as additional blocks in structure factor CIF files. All sets of structure factors used for PanDDA analysis are included in this deposition. Structure factors for unmodeled and solvent test datasets not refined to convergence have been concatenated into a multi-block structure factor file with a corresponding representative structure. Chemical information for each added ligand is included for modeled and unmodeled ligand datasets in the _diffrn.crystal_treatment key value pair."
_pdbx_deposit_group.group_type          undefined
```

The `_citation` group can be left as is except for special cases. Usually this will be retroactively filled following deposition processing.
```yaml
##### citation_group #####
#
#_citation category below records information for publication or manuscript to be submitted      
#
_citation.id                        primary 
_citation.title                     "To be published"
_citation.journal_abbrev            "To be published"
_citation.journal_volume            ?
_citation.page_first                ?
_citation.page_last                 ?
_citation.year                      ?
_citation.pdbx_database_id_PubMed   ?
_citation.pdbx_database_id_DOI      ?
```

Similarly the `_citation_author` field can be retroactively filled following manuscript publication.
```yaml
# 
#_citation_author category below records alist of uthors for publication or manuscript to be submitted      
#
loop_
_citation_author.citation_id 
_citation_author.name 
primary "Meeks, K.R."
primary "Kreitler, D.F."     
primary "Lazo, E.O."    
```

The `_struct` field is our opportunity to format the title of your individual entries. For example in the `groupdepflow` block in `config.yaml` you can set `target_name`, e.g. thermolysin. Leave the XXXX keyword in place, this will be found and replaced with each hit structure's `catalog_id`, e.g. Z123456.
```yaml
###### struct_group #####     
#
#_struct category below records general information about the structure
#_struct.pdbx_CASP_flag value should be "?" except for target of Critical Assessment of Structure Prediction 
#
_struct.entry_id                     ToBeAssigned      
_struct.title                        "Crystal Structure of thermolysin with XXXX"
_struct.pdbx_CASP_flag               ?
```

`_struct_keywords` are restricted to certain fields (see mmcif dictionary reference). This field is your opporunity to describe and index your target's function for searching through the PDB's API. Here our template cif is a mish-mash of several recently deposited inhouse structures, in this case the example field is for the M. tuberculosis FtsZ, a protein involved in cell division.
```yaml
# 
#_struct_keywords category below records keywords to be associated with the structure, with one pair of quotes, separated by comma
#
_struct_keywords.entry_id        ToBeAssigned
_struct_keywords.pdbx_keywords   "CELL CYCLE"
_struct_keywords.text            "tuberculosis, FtsZ, cell division"
```

The `_pdbx_struct_assubmely_depositor_info` is the same as required for single entries. Most fragment targets will likely only need the identity matrix.
```yaml
#
#_pdbx_struct_assembly_depositor_info category below records general description of biological assembly
#
_pdbx_struct_assembly_depositor_info.id                  1
_pdbx_struct_assembly_depositor_info.details             "asymmetric unit represents biological assembly"
_pdbx_struct_assembly_depositor_info.oligomeric_count    1
#
#_pdbx_struct_assembly_gen_depositor category below records operations to generate biological assembly
#
_pdbx_struct_assembly_gen_depositor_info.id                  1           
_pdbx_struct_assembly_gen_depositor_info.assembly_id         1
_pdbx_struct_assembly_gen_depositor_info.chain_id_list       A
_pdbx_struct_assembly_gen_depositor_info.all_chains          Y
_pdbx_struct_assembly_gen_depositor_info.at_unit_matrix      Y
_pdbx_struct_assembly_gen_depositor_info.full_matrices       
;1 0 0 0
0 1 0 0
0 0 1 0
;
```

If you have provided anything beyond the identity operation you can include evidence in `_pdbx_struct_assembly`. Otherwise leave this unchanged.
Check the mmcif dictionary for reference on allowed `experimental_support`.
```yaml
#      
#_pdbx_struct_assembly_auth_evidence_depositor_info category below records experimental evidence for biological assembly
#
_pdbx_struct_assembly_auth_evidence_depositor_info.assembly_id           1
_pdbx_struct_assembly_auth_evidence_depositor_info.id                    1
_pdbx_struct_assembly_auth_evidence_depositor_info.experimental_support  ?
_pdbx_struct_assembly_auth_evidence_depositor_info.details               ?
#
```

The `_pdbx_entry_details` can be left as is for all hit structures. We automatically generate the corresponding loop table with ligand names later, e.g. UNL or 00, 01. These names are mostly placeholders and will be reassigned by RCSB PDB anyways. You should not need to alter this field.

```yaml
#_pdbx_entry_details category below specifies if the structure contains a ligand that is the research focus 
# or ligand of interest such as binding to active site, inhibitor, potential drug, etc.
#
_pdbx_entry_details.entry_id                ToBeAssigned
_pdbx_entry_details.has_ligand_of_interest  Y
#
#_pdbx_entity_instance_feature category below specify which ligand (three letter code) is the ligand of interest
#
#
```

The `_exptl` field can be left as is, we hope to someday support experiments beyond X-ray diffraction, but until then...

```yaml
###### exptl_group #####
#
#_exptl catetory below records experimental method and crystal number
#
_exptl.entry_id                   ToBeAssigned
_exptl.method                     "X-RAY DIFFRACTION"
_exptl.crystals_number            1 
```

`_exptl_crystal` can be left as is, do not edit this field.

```yaml
#
#_exptl_crystal category below records information about crystals
#
_exptl_crystal.id                           1
_exptl_crystal.density_Matthews             ?
_exptl_crystal.density_percent_sol          ?
```

Include the crystallization conditions used for `_exptl_crystal_grow`. Currently we assume that these conditions are applied across all plates. If there is a special need in the future we can granularize this to per sample. However, it is assumed that the goal is to generate crystals that are as isomorphous as possible.

```yaml
#
#_exptl_crystal_grow category below records information about crystal growth
#
_exptl_crystal_grow.crystal_id      1
_exptl_crystal_grow.method          "VAPOR DIFFUSION, SITTING DROP"
_exptl_crystal_grow.pH              6.5
_exptl_crystal_grow.temp            294
_exptl_crystal_grow.pdbx_details    "protein solution: 25 mg/mL tlys in 50 mM NaOH, well solution: 0.1 M MES pH 6.5, 10 mM CaCl2, 5% (w/v) PEG2000MME; mix 1:1 and dispense 1 uL drops"
_exptl_crystal_grow.pdbx_pH_range   ? 
#
```

The `_diffrn` field can be left as is. We will automatically update `_diffrn.id` with our inhouse sample names and we assume for now that all collections are cryogenic.

```yaml
###### diffrn_group #####
#
#_diffrn category below records general information about diffraction      
#
_diffrn.id                              1 
_diffrn.crystal_id                      1
_diffrn.ambient_temp                    100
#
#_diffrn_source category below records information about diffraction source
#
```

Leave the `_diffrn_source` field un-edited, we will automatically update these per entry to the appropriate values and can accommodate multiple beamlines or facilities. Presently support is only provided for NSLS-II AMX/FMX/NYX and DLS I03/I04-1 beamlines, though support for the latter might require updating.

```yaml
_diffrn_source.diffrn_id                      1
_diffrn_source.source                         Synchrotron
_diffrn_source.type                           "DIAMOND BEAMLINE I24"
_diffrn_source.pdbx_wavelength_list           1.54180
_diffrn_source.pdbx_synchrotron_beamline      ?
_diffrn_source.pdbx_synchrotron_site	      ?
```

Similary, do not worry about editing `_diffrn_detector` or `_diffrn_radiation`, we will update these automatically depending on the beamline at which the dataset was collected.
```yaml
#
#_diffrn_detector category below records information about data collection date and diffraction detector      
# 
_diffrn_detector.diffrn_id              1
_diffrn_detector.details		?
_diffrn_detector.detector               PIXEL
_diffrn_detector.type                   "DECTRIS PILATUS3 6M"
_diffrn_detector.pdbx_collection_date   2000-01-01
#
#_diffrn_radiation category below records further information about diffraction       
#
_diffrn_radiation.diffrn_id                        1
_diffrn_radiation.pdbx_scattering_type		   x-ray
_diffrn_radiation.pdbx_diffrn_protocol             "SINGLE WAVELENGTH"
_diffrn_radiation.wavelength_id                    1
_diffrn_radiation.pdbx_monochromatic_or_laue_m_l   m
_diffrn_radiation.monochromator                    ?
#
#_diffrn_radiation_wavelength category below records information about wavelength      
# 
_diffrn_radiation_wavelength.id           1
_diffrn_radiation_wavelength.wavelength   1.54180
#
```

The mmcif standard allows for the entity concept, a unique chemical descriptor that can be instantiated multiple times. For example, if your target has three identical chains in the asymmetric unit, there will be three instances of one entity. Similarly if there is another unique chain or peptide fragment that will be a separate, distinct entity. The entity descriptor covers all chemical entities, polymer and non-polymer alike. For our pipeline, entire only the **polymer** entities in `_entity`. We will automatically update the non-polymer entities separately. Also use serial integers for the `_entity.id`, e.g. 1, 2, etc. Most targets will haev `_entity.src_method` of `man`. The thermolysin example here is a more complicated case in which thermolysin is isolated from the source organism. Edit this section carefully, it will dictate how you fill in the following two sections. Read and internalize the comment text.
```yaml
###### entity_group #####
#
#_entity category below records information about polymer entity
#_entity.src_method, the method to obtain protein, can only take one of the following 3 values:
#"man" if the polymer was over-expressed from recombinant DNA in a living organism,
#      and then _entity_src_gen category must be filled with match between _entity.id and _entity_src_gen.entity_id;
#"nat" if the polymer was extracted/purified from a natural source 
#      and then _entity_src_nat category must be filled with match between _entity.id and _entity_src_nat.entity_id;
#"syn" if the polymer was chemically synthesized without using living organism
#      and then _pdbx_entity_src_syn category must be filled with match between _entity.id and _pdbx_entity_src_syn.entity_id.
#
loop_
_entity.id
_entity.type
_entity.src_method
_entity.pdbx_description
_entity.pdbx_mutation
_entity.pdbx_fragment
_entity.details
1 polymer nat "G. stearothermophilus thermolysin" ? "UNP residues 236-551" ?
2 polymer nat ? ? "unknown dipeptide" ?
```

In the `_entity_poly` field, put the sequence of the entities that were crystallized. This sequence may vary slightly from what was cloned and expressed. For example, if you cleaved a 6xHis-tag, you would have the residual tag cleavage scar in your sequence. Reference t
```yaml
#
#_entity_poly category below records information about polymer type and sequence      
#_entity_poly.pdbx_seq_one_letter_code must take one letter code for standard amino acid or nucleotide
#except for modified residue such as MSE(Se-Met) or cap residue suhc as ACE(Acetyl),
#where PDB 3-letter code must be provide in parenthesis, e.g. "(ACE)MGTF(MSE)..."  
#
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_seq_one_letter_code
_entity_poly.pdbx_strand_id
_entity_poly.pdbx_seq_db_id
_entity_poly.pdbx_seq_db_name
1 "polypeptide(L)" "ITGTSTVGVGRGVLGDQKNINTTYSTYYYLQDNTRGNGIFTYDAKYRTTLPGSLWADADNQFFASYDAPAVDAHYYAGVTYDYYKNVHNRLSYDGNNAAIRSSVHYSQGYNNAFWNGSQMVYGDGDGQTFIPLSGGIDVVAHELTHAVTDYTAGLIYQNESGAINEAISDIFGTLVEFYANKNPDWEIGEDVYTPGISGDSLRSMSDPAKYGDPDHYSKRYTGTQDNGGVHINSGIINKAAYLISQGGTHYGVSVVGIGRDKLGKIFYRALTQYLTPTSNFSQLRAAAVQSATDLYGSTSQEVASVKQAFDAVGVK" A P43133 UNP
2 "polypeptide(L)" "LY" B ? ?
```

`_entity_src_gen, _entity_src_nat, _pdbx_entity_src_syn` are filled in depending on the source organism, see the template mmcif comments for details. This section mirrors exactly what is required for individual onedep entries.
```yaml
#
#_entity_src_gen category below records source information only for polymer where _entity.src_method has value of "man"     
#
_entity_src_gen.entity_id                      1
_entity_src_gen.pdbx_src_id                    1
_entity_src_gen.pdbx_gene_src_scientific_name  "Geobacillus stearothermophilus"
_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id 1422
_entity_src_gen.pdbx_host_org_scientific_name  "Geobacillus stearothermophilus"
_entity_src_gen.pdbx_host_org_ncbi_taxonomy_id 1422
_entity_src_gen.pdbx_host_org_vector_type      ?
_entity_src_gen.pdbx_host_org_vector           ?
_entity_src_gen.plasmid_name                   ?
#
#_entity_src_nat category below records source information only for polymer where _entity.src_method has value of "nat"
#
#_entity_src_nat.entity_id                 1
#_entity_src_nat.pdbx_src_id               1
#_entity_src_nat.pdbx_organism_scientific  "Homo sapiens"
#_entity_src_nat.pdbx_ncbi_taxonomy_id     9606
#_entity_src_nat.details                   ?
#
#_pdbx_entity_src_syn category below records source information only for polymer where _entity.src_method has value of "syn"
#
#_pdbx_entity_src_syn.entity_id              1
#_pdbx_entity_src_syn.pdbx_src_id            1
#_pdbx_entity_src_syn.organism_scientific    "Homo sapiens"
#_pdbx_entity_src_syn.ncbi_taxonomy_id       9606
#_pdbx_entity_src_syn.details                ?
#
```

Finally, you will need to provide the starting reference model used for the initial phasing run in `_pdbx_initial_refinement_model`. Every fragment screening or HTX campaign should use molecular replacement in the initial steps.

```yaml
###### pdbx_group #####
#
_pdbx_initial_refinement_model.id               1
_pdbx_initial_refinement_model.type             "experimental model"
_pdbx_initial_refinement_model.source_name      PDB
_pdbx_initial_refinement_model.accession_code   2Q1X
_pdbx_initial_refinement_model.details          "initial MR model"
#
```

Questions, comments, or issues? Please reach out to NSLS-II XCFS staff.


### Step 2-7. Edit fragflows `config.yaml` groupdepflow block

Currently groupdepflow is designed to be run in two passes, first edit the groupdepflow block of `config.yaml` leaving the `refinement_csv` and `event.csv` sections blank. Run:
```bash
pixi run -e analysis groupdepflow --precheck
```
This will create three files: `mytarget.YYYYMMDD.refinement, mytarget.YYYYMMDD.event.csv, mytarget.YYYYMMDD.refinement_validation.csv`. Manually inspect the refinement validation table for ligands that were displaced during refinement. Careful attention should be given to outliers in which ligands move ~1 Angstrom or more during refinement.

Once you are satisified with the refinement validation table, edit the `config.yaml` groupdepflow blocks `refinement_csv` and `event_csv` to look at the newly created files during precheck.
```bash
pixi run -e analysis groupdepflow
```

| Parameter | Example Value | Description |
|---|---|---|
| `groupdep_directory` | `"../fragflows_groupdep_target_YYYYMMDD"` | the output directory for structure and sf cif files|
| `filtered_xray_csv` | `"mytarget.YYYYMMDD.filtered.csv"` | (not needed unless legacy project) diffraction data csv file, requires xray collection metadata columns|
| `export_data_directory` | `"../fragflows_exportflow_YYYYMMDD"` | the directory which contains all merged, auto-refined ensemble models and event maps|
| `refinement_csv` | `"mytarget.YYYYMMDD.refinement.csv"` | an automatically generated csv containing paths to the hit structure ensemble refinements, can be blank during pre-check|
| `pandda_analyse_event_csv` | `"../pandda_analyse_ccp4-7.0_YYYYMMDD/analyses/pandda_inspect_events.csv"` | pandda inspect will update a csv called pandda_inspect_events.csv which contains position and other info about flagged events|
| `event_csv` | `"mytarget.YYYYMMDD.event.csv"` | an automatically generated csv containing the mapping of xray dataset to unique events, can be blank during precheck|
| `template_cif` | `"data_template_Xray_GroupDep.YYYYMMDD.cif"` | edit the template file file (see instructions above)|
| `ligand_csv` | `"mytarget.YYYYMMDD.ligands.csv"` | The mxplate generated mapping of fragment/ligand IDs to xray dataset sample names|
| `pandda_input_dir` | `"../models_YYYYMMDD-X"` | The dimpleflow output which is pandda.analyse input for the final pandda.analyse run, mined for unmodeled ligand structures|
| `pandda_all_datasets_csv` | `"../pandda_analyse_XXXX_YYYYMMDD-Y/analyses/all_datasets_info_combined.csv"` | the final sample name list used for pandda.analyse is contained here|
| `groupdep_xray_csv` | `"mytarget.YYYYMMDD.filtered.csv"` | diffraction data csv file output by latest version of the gather-xray-data flow, contains collection metadata keys, older projects may need this file created manually|
| `target_name` | `"FtsZ"` | the name that will go in the struct title of each entry|
| `spacegroup` | `"P65"` | the expected space group|
| `poly_entities[].id` | `1` | entity id defined in template file|
| `poly_entities[].num_chains` | `2` | number of instances of the entity id in each structure|


### 8. Compress your groupdepflow directory for upload
If groupdepflow completed successfully, you are ready to prepare your files for PDB upload. There should be `.cif` and `*-sf.cif` files for each hit structures. Structures that were used in pandda analysis, but for which it was determined there was no identifiable ligand, are included in the `*ground*` structure and structure factor cif files. For 1500+ campaigns, depending on the size of the unit cell and the resolution, these files may be too large for the RCSB PDB groupdep server and will need to be split up.

```bash
tar -czvf fragflows_groupdep_mytarget_YYYYMMDD.tar.gz fragflows_groupdep_target_YYYYMMDD
```
Keep a record of this file, the PDB will process these entries.

Please get in touch with NSLS-II XCFS staff via Slack or email if you run into any issues, we're here to help.