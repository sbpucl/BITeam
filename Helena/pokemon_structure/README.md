# Rare missense variants on the protein structure (POKEMON)

Tests whether the missense variants of two groups sit in different places on a protein structure,
with POKEMON (Jin et al. 2022, Genome Res 32:778-790): a variance component test where carriers
are similar when their variants are close in 3D, and each variant is weighted by its BLOSUM62
substitution score (less conservative changes count more). With frequency weighting on, rare
variants also count more (Beta(MAF; 1, 25)); with it off, they do not. Both are reported.

These scripts add new case groups (for example a case cohort and carriers of variants in the same
gene without the disease) to an existing cross-phenotype comparison, test every pair of groups,
correct for the number of comparisons and draw the variants on the structure.

## What is not here

The scripts run on a bundle from Siwei Chen's lab, which is not in this repository: their
adaptation of POKEMON (`POKEMON/POKEMON.py`, `VCT.py`, `extract_filter_df.py`), `color_pdb_2.py`,
the residue-to-UniProt mapping of the structure, and the comparison tables of their groups and
controls (`data/`). Ask them for the bundle. The public POKEMON release is a different
command-line tool and does not work with these scripts. No variant lists or sample data go in
this repository.

## Setup

1. `conda env create -f environment.yml && conda activate pokemon3d`
2. Copy `config.sh` and set the paths: the bundle, the variant table of each new group and `OUT`.
3. Run each step as `source config.sh && python <step>`.

New group variant tables are tab-separated with a header: `PatientID`, `ref_aa`,
`uniprot_position`, `alt_aa`, `EUR` (`Yes` or `No`), one row per carrier allele, UniProt
positions of the canonical isoform.

## Steps

| Script | What it does | Output in `OUT` |
|---|---|---|
| `01_pairwise_tests.py` | Maps the new groups onto the structure (positions not resolved are dropped and reported), recounts allele counts over all case alleles, tests each group against the controls and every pair of groups, frequency weighting on and off | `pokemon_pvalues.tsv`, `pairwise_pvalue_grid.png`, the comparison tables |
| `02_corrected_grid.py` | Bonferroni over the comparisons left after `GRID_EXCLUDE`, each pair shown once | `pokemon_pvalues_bonferroni<n>.tsv`, `pvalue_grid_corrected.png` |
| `03_structure_labels.py` | Downloads the PDB entry, labels each residue by group (first only, second only, both) with the same filters as the tests, PyMOL sessions | `<PDB>_<comparison>_labels.tsv`, `.pse` |
| `04_render_structures.py` | PNG of each structure, white background (`--black` renders the sessions) | `<comparison>_<pop>_white.png` |

Settings fixed as in the bundle's analysis: distance scale t = 14 A, alpha = 0.5 (pairs of
variants at the same residue and at different residues weighted equally), allele count below 10,
at least 2 variants and 3 carriers per group.
