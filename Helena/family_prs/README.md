# PRS in families of the case cohort

Polygenic scores for probands and their relatives from a separate joint-called family VCF, on
the same scale as the main case-control analysis. The family samples go through the same site
QC as the case cohort, are checked against it (identity, ancestry), and are scored with the
SNPs and weights of the main analysis at thresholds fixed in advance. The tests then ask
whether probands carry a higher (or lower) score than relatives who share their variant but
are unaffected, following Ellis et al. 2025, with a pTDT option (Weiner et al. 2017).

Runs locally (bash, Python 3 with pandas, numpy, matplotlib, R with data.table, lme4 and
ggplot2, bcftools, PLINK 1.9 and 2). Step 4 uses the `ancestry_inference` pipeline and its
outputs for the case cohort.

## Setup

1. Copy `config.sh` and set the paths.
2. `export PIPELINE_CONFIG=/absolute/path/to/config.sh`
3. Run the steps in order from any folder: `bash 00_check_inputs.sh`, and so on. Outputs go to
   `OUT/<step>/`, each with a short report to read before the next step.

## Inputs

Sample sheet (`SAMPLE_SHEET`), tab-separated with a header, one row per person:

| Column | Content |
|---|---|
| `family` | family label |
| `role` | `Proband` or `Relative` |
| `relation` | `mother`, `father`, `brother`, `sister`, `twin`, `grandmother (paternal)`, `Trio relative 1` (parent of unrecorded sex), ... |
| `vcf_id` | ID in the family VCF, empty if there is no genome |
| `sample_id` | participant ID; for probands, the ID in the case cohort |
| `sex` | `M` or `F` (genetic) |
| `bam_qc` | `PASS` or `FAIL`; failed samples are removed before site QC |
| `carrier` | `yes`, `no` or empty: carries the proband's variant according to the clinical record |
| `affected` | `yes` or `no`: relative with the same diagnosis as the proband |

Proband variants (`PROBAND_VARIANTS`), tab-separated with a header: `sample_id`, `pos`, `ref`,
`alt`, `label`, GRCh38, inside `GENE_REGION`. Leave `pos` empty for CNVs.

Main analysis: the case cohort genotypes after the same site QC (`COHORT_PLINK`), the exported
individual scores (`PRS_EXPORT`: `IID`, `cohort`, `PRS_<name>`), and per score the weights,
PRSice summary and case/control mean and SD (`WEIGHTS_DIR`).

## Steps

| Script | What it does | Read |
|---|---|---|
| `00_check_inputs.sh` | md5, header tags, sample sheet against the VCF, sample map | `00_inputs/sample_map_report.txt` |
| `01_site_qc.sh` | Site QC with the case cohort's thresholds, no MAF or HWE; split multiallelic positions removed | `01_site_qc/site_qc_summary.txt` |
| `02_sample_qc.sh` | Call rate, het F against the case cohort, Ti/Tv, KING for all pairs against the recorded relations | `02_sample_qc/sample_qc_report.txt` |
| `03_identity_vs_cohort.sh` | Each sample against every case-cohort sample: probands should match themselves, relatives nobody | `03_identity/identity_report.txt` |
| `04_ancestry.sh` | Projection onto the case cohort's 1000 Genomes PCs and the same random forest | `04_ancestry/ancestry_report.txt` and the PC plot |
| `05_variant_carriers.sh` | Genotypes each proband's variant in the relatives | `05_carriers/carrier_report.txt` |
| `06_local_weights.sh` | Optional: weights clumped locally when they cannot be exported (see below) | `WEIGHTS_DIR/threshold_match.txt` |
| `07_score.sh` | Scores at the main analysis threshold and at P < 0.5, z on the case cohort scale | `07_scores/score_checks.txt` |
| `08_family_tests.R` | Main test, test 2 (group means), pTDT; all ancestries and EUR only | `08_tests/` |

After steps 2 and 3, list any VCF ID to drop in `OUT/exclude_manual.txt` (one per line);
step 8 reads it. Of the sample QC flags, only call rate and Ti/Tv exclude on their own.

`check_dedup_loss.sh` is a standalone check of a joint-called VCF: it estimates how many alleles
`bcftools norm -d both` removed after the multiallelic split.

## Weights

Preferred: run `re_export_weights.sh` in the GEL RE on the case-control PRSice run (`bsub <`),
request Airlock export of its output folder (summary level only) and put the files in
`WEIGHTS_DIR`.

Without an export, `06_local_weights.sh` clumps each base GWAS on the EUR cases with the PRSice
defaults (r2 0.1, 250 kb, extended MHC removed) and takes the threshold whose local scores
correlate best with the exported ones. Check `threshold_match.txt`: a negative r means the
base file has A1 and A2 the other way round from the main analysis.

## Notes

- An absent PRS or PCA SNP (no record in the VCF) is counted as hom-ref, since joint calling only
  writes sites where someone carries ALT. A SNP that is in the VCF but failed QC gets the case
  cohort mean dosage for everyone, so it cancels within families.
- Scores are PRSice `avg` (sum of BETA x dosage over the number of SNPs), and z uses the case
  cohort mean and SD at the same threshold. Step 7 prints two checks: the local scorer against
  the exported scores of the cases (r > 0.99 with exported weights), and probands called in
  both runs against their own case-cohort scores.
- The one-sided direction of the main test comes from the main result: if the controls' mean
  is below the cases', probands are expected above their relatives.
