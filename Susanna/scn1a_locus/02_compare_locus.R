#!/usr/bin/env Rscript
# Full score vs locus-only vs locus-removed, for every score in LOCUS_PRS_LIST.
#  - PRSice best threshold, Num_SNP, R2 and P of each set (each set picked its own threshold)
#  - how many SNPs of the full score sit in the locus at its best threshold
#  - cases vs each control, PRS_z ~ cohort + PC1-4 + Sex (as in 07_plot_boxplots.R), full vs locus removed
# Usage: Rscript 02_compare_locus.R [WORKDIR]   (needs 01_prsice_locus.sh; in RStudio set the defaults below)
suppressPackageStartupMessages({ library(ggplot2); library(dplyr) })

args       <- commandArgs(trailingOnly = TRUE)
WORKDIR    <- if (length(args) >= 1) args[1] else Sys.getenv("WORKDIR", "/re_gecip/<your_gecip>/<project>/<cohort>")
PRS_LIST   <- strsplit(Sys.getenv("LOCUS_PRS_LIST", Sys.getenv("PRS_LIST", "epilepsy intelligence mvage")), "[[:space:]]+")[[1]]
LOCUS      <- Sys.getenv("LOCUS_NAME", "SCN1A")
CASE_LABEL <- Sys.getenv("CASE_LABEL", "Cases")
RES        <- file.path(WORKDIR, "results")
OUT        <- file.path(WORKDIR, paste0("locus_", LOCUS))

read_iid <- function(f) if (file.exists(f) && file.size(f) > 0) read.table(f, colClasses = "character")[, 2] else character()
coh <- list("GEL Epi" = read_iid(file.path(WORKDIR, "merged/epi_samples.txt")),
            "HC"      = read_iid(file.path(WORKDIR, "merged/hc_samples.txt")),
            "DEE"     = read_iid(file.path(WORKDIR, "merged/dee_samples.txt")))
coh <- c(setNames(list(read_iid(file.path(WORKDIR, "merged/case_samples.txt"))), CASE_LABEL), coh)
label_cohort <- function(iid) {
    lab <- rep(NA_character_, length(iid))
    for (k in rev(names(coh))) lab[iid %in% coh[[k]]] <- k       # cases win if in two lists
    factor(lab, levels = names(coh))
}
cov <- read.table(file.path(WORKDIR, "cov.txt"), header = TRUE, colClasses = c(IID = "character"))

# one PRSice run: best-threshold summary and the score at that threshold
load_run <- function(prefix) {
    if (!file.exists(paste0(prefix, ".summary"))) return(NULL)
    s <- read.table(paste0(prefix, ".summary"), header = TRUE, check.names = FALSE)
    f <- paste0(prefix, ".all.score"); if (!file.exists(f)) f <- paste0(prefix, ".all_score")
    x <- read.table(f, header = TRUE, check.names = FALSE, colClasses = c(IID = "character"))
    pt <- setdiff(names(x), c("FID", "IID"))
    best <- pt[which.min(abs(as.numeric(sub("^Pt_", "", pt)) - s$Threshold[1]))]
    list(s = s[1, ], d = data.frame(IID = x$IID, PRS = x[[best]]))
}

contrasts <- function(d) {
    d <- merge(d, cov, by = "IID")
    d$cohort <- droplevels(label_cohort(d$IID))
    d <- d[!is.na(d$cohort), ]
    d$PRS_z <- as.numeric(scale(d$PRS))
    bind_rows(lapply(setdiff(levels(d$cohort), CASE_LABEL), function(ref) {
        d$cohort_ref <- relevel(d$cohort, ref = ref)
        fit <- lm(PRS_z ~ cohort_ref + PC1 + PC2 + PC3 + PC4 + factor(Sex), data = d)
        co <- summary(fit)$coefficients[paste0("cohort_ref", CASE_LABEL), ]
        data.frame(comparison = paste(CASE_LABEL, "vs", ref), beta = co[1], se = co[2], p = co[4])
    }))
}

summ <- list(); cont <- list()
for (phe in PRS_LIST) {
    runs <- list(full        = file.path(RES, paste0("PRS_", phe)),
                 no_locus    = file.path(OUT, sprintf("PRS_%s_no%s", phe, LOCUS)),
                 locus_only  = file.path(OUT, sprintf("PRS_%s_%sonly", phe, LOCUS)))
    r <- lapply(runs, load_run)
    if (is.null(r$full) || is.null(r$no_locus)) { message("skip ", phe, ": run 06_run_prsice.sh and 01_prsice_locus.sh first"); next }

    # full-score SNPs inside the locus at the full score's best threshold
    snp <- read.table(paste0(runs$full, ".snp"), header = TRUE, colClasses = c(SNP = "character"))
    ids <- readLines(file.path(OUT, sprintf("%s_%s_base_snps.txt", phe, LOCUS)))
    n_in <- sum(snp$SNP %in% ids & snp$P <= r$full$s$Threshold)

    for (set in names(r)) if (!is.null(r[[set]])) {
        s <- r[[set]]$s
        summ[[length(summ) + 1]] <- data.frame(score = phe, set = set, best_Pt = s$Threshold, Num_SNP = s$Num_SNP,
                                               R2 = s$PRS.R2, P = s$P, locus_SNPs_in_full = n_in)
    }
    for (set in c("full", "no_locus"))
        cont[[length(cont) + 1]] <- cbind(score = phe, set = set, contrasts(r[[set]]$d))
}
summ <- bind_rows(summ); cont <- bind_rows(cont)
write.table(summ, file.path(OUT, sprintf("%s_locus_prsice_summary.tsv", LOCUS)), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(cont, file.path(OUT, sprintf("%s_locus_cohort_contrasts.tsv", LOCUS)), sep = "\t", row.names = FALSE, quote = FALSE)
cat("\nPRSice, each set at its own best threshold:\n"); print(summ, row.names = FALSE, digits = 3)
cat("\nCases vs each control, full vs", LOCUS, "removed:\n"); print(cont, row.names = FALSE, digits = 3)

# P of each contrast with and without the locus
cont$set <- factor(cont$set, levels = c("full", "no_locus"), labels = c("Full score", paste(LOCUS, "removed")))
p <- ggplot(cont, aes(comparison, -log10(p), fill = set)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
    facet_wrap(~ tools::toTitleCase(score), nrow = 1) +
    scale_fill_manual(values = c("#332288", "#CC6677"), name = NULL) +
    labs(x = NULL, y = expression(-log[10](italic(P))),
         title = sprintf("PRS with and without the %s locus", LOCUS),
         subtitle = "PRS_z ~ cohort + PC1-4 + Sex; dashed line P = 0.05") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "top", axis.text.x = element_text(angle = 30, hjust = 1),
          plot.title = element_text(face = "bold"))
ggsave(file.path(OUT, sprintf("%s_locus_contrasts.png", LOCUS)), p, width = 9, height = 5, dpi = 300)
ggsave(file.path(OUT, sprintf("%s_locus_contrasts.pdf", LOCUS)), p, width = 9, height = 5)
cat("outputs in", OUT, "\n")
