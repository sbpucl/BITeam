#!/usr/bin/env bash
# Settings read by every step. Edit the paths, then run each step as
#   source /absolute/path/to/config.sh && python 01_pairwise_tests.py

# Collaborators' POKEMON bundle (not in this repository): POKEMON/ (POKEMON.py, VCT.py,
# extract_filter_df.py), data/ (comparison tables and population.tsv), color_pdb_2.py and the
# residue-to-UniProt mapping of the structure
export POK_BUNDLE=/path/to/pokemon_bundle
export ATOM_MAP=${POK_BUNDLE}/7DTD1.ATOM.uniprot_mapped.txt

# New case groups as name=variant table (PatientID, ref_aa, uniprot_position, alt_aa, EUR)
export NEW_GROUPS="Dravet=/path/to/ds_variants.tsv GELcarrier=/path/to/carrier_variants.tsv"
# Bundle groups tested against the new ones; controls come from CONTROLS_FROM, and allele
# counts are recounted over the AC_FROM alleles plus the new groups
export BUNDLE_GROUPS="EE GGE NAFE"
export CONTROLS_FROM=EE
export AC_FROM=EPI
# Display labels, name=label separated by ';'
export LABELS="Dravet=DS;GELcarrier=Carriers"
# eur (European samples only) or all
export POP=eur

export GENE=SCN1A
export UNIPROT=P35498
export ENSP=ENSP00000303540.4
export PDB_ID=7DTD
export CHAIN=A

# Groups left out of the corrected grid, and comparisons drawn on the structure
export GRID_EXCLUDE="NAFE"
export STRUCTURES="DravetvsGELcarrier GELcarrier"

export OUT=/path/to/pokemon_out
