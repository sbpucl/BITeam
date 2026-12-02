# Localised PRS: is the case excess driven by one locus?

Add-on to the case-control PRS pipeline in `Helena/prs`: it uses that pipeline's `config.sh`,
target, `cov.txt`, `pheno.txt` and core results, so run the core first. Each score is rebuilt from the
base GWAS with one locus only, and with that locus removed, and then compared with the full score.
Default locus: *SCN1A* at 2q24.3, the top hit of the ILAE epilepsy GWAS.

Each set here gets its own clumping and best threshold. Removing the whole LD region before clumping also means no proxy of the locus can come back as a new index SNP. The PRSice options are the same as in `06_run_prsice.sh`, so the locus is the only difference from the core run.

## Setup

Run the core pipeline first (steps 01-06). Then add these lines to `config.sh`:

```bash
# scn1a_locus module
export LOCUS_NAME=SCN1A
export LOCUS_CHR=2
export LOCUS_START=165797313    # GRCh38; r2 >= 0.1 with rs60055328 (ILAE3 lead SNP) in 1000G EUR
export LOCUS_END=166297256
export LOCUS_PRS_LIST="epilepsy intelligence mvage"
```

The locus is every SNP with r² ≥ 0.1 to the GWAS lead SNP in 1000 Genomes EUR (503 samples,
plink 1.9 `--r2`).

## Scripts, in order

| Script | What it does | Run |
|---|---|---|
| `01_prsice_locus.sh` | PRSice for each score in `LOCUS_PRS_LIST`: `--extract` the base SNPs in the locus (`<name>_<LOCUS>only`) and `--exclude` them (`<name>_no<LOCUS>`). If PRSice stops on duplicated SNPs, it reruns on the `.valid` list | `bsub <` |
| `02_compare_locus.R` | Table of each set at its own best threshold (Pt, Num_SNP, R2, P) and how many SNPs of the full score are in the locus. Cases vs each control (`PRS_z ~ cohort + PC1-4 + Sex`, as in `07_plot_boxplots.R`) for the full and the no-locus score, plus a plot | Rscript |

Run the R script as `source $PIPELINE_CONFIG && Rscript 02_compare_locus.R`, as for the core.

Outputs in `WORKDIR/locus_<LOCUS>/`: the PRSice runs, `<LOCUS>_locus_prsice_summary.tsv`,
`<LOCUS>_locus_cohort_contrasts.tsv` and `<LOCUS>_locus_contrasts.png/.pdf`.

## Reading the results

- Compare the **no-locus** score with the full one. If the case excess holds with the locus removed,
  the locus does not explain it.
- The **locus-only** score has few SNPs. A null result there is expected and says little on its own.

R packages: ggplot2, dplyr.
