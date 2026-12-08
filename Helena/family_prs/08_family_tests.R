#!/usr/bin/env Rscript
# Family tests at both thresholds, all ancestries and EUR only. Main test: proband against unaffected
# relatives carrying the same variant, one-sided in the direction of the case-control result.
# Test 2: adjusted mean z by group. Option: pTDT in complete trios (child minus mid-parent).
# Usage: Rscript 08_family_tests.R [OUT]
suppressPackageStartupMessages({ library(data.table); library(lme4); library(ggplot2) })
args <- commandArgs(TRUE)
OUT <- if (length(args)) args[1] else Sys.getenv("OUT", "/path/to/family_prs_out")
D <- file.path(OUT, "08_tests"); dir.create(D, showWarnings = FALSE)

sc  <- fread(file.path(OUT, "07_scores/family_scores.tsv"), colClasses = list(character = c("vcf_id", "sample_id", "carrier", "affected")))
car <- fread(file.path(OUT, "05_carriers/carrier_status.tsv"), colClasses = list(character = "member"))
qc  <- fread(file.path(OUT, "02_sample_qc/sample_qc_table.tsv"), colClasses = list(character = "IID"))
anc <- fread(file.path(OUT, "04_ancestry/family_ancestry.tsv"), colClasses = list(character = "vcf_id"))
pcs <- fread(file.path(OUT, "04_ancestry/ancestry_ancestry_assignments.tsv"), colClasses = list(character = "IID"))
excl_f <- file.path(OUT, "exclude_manual.txt")
excl <- if (file.exists(excl_f)) readLines(excl_f) else character(0)

# het F is judged against the case cohort, so non-European and consanguineous samples get flagged
# for ancestry rather than quality; only call rate and Ti/Tv flags exclude
drop <- unique(c(qc[grepl("call rate|Ti/Tv", flag), IID], excl))
sc <- sc[!vcf_id %in% drop]
# carrier status from the VCF where the variant could be checked, otherwise from the sample sheet
vc <- car[vcf_call %in% c("carrier", "non-carrier"), .(vcf_id = member, vcf_call)]
vc <- unique(vc)[, .(vcf_call = if (any(vcf_call == "carrier")) "carrier" else "non-carrier"), by = vcf_id]
sc <- merge(sc, vc, by = "vcf_id", all.x = TRUE)
sc[, carrier := fifelse(role == "Proband", "proband",
               fifelse(!is.na(vcf_call), vcf_call,
               fifelse(tolower(carrier) %in% "yes", "carrier", "unknown")))]
sc[, is_affected := role == "Proband" | tolower(affected) %in% "yes"]
sc[, group := fifelse(role == "Proband", "proband",
             fifelse(is_affected, "affected relative",
             fifelse(carrier == "carrier", "unaffected carrier relative",
             fifelse(carrier == "non-carrier", "non-carrier relative", "relative, carrier unknown"))))]
sc <- merge(sc, anc[, .(vcf_id, ancestry = AncestryGEL)], by = "vcf_id", all.x = TRUE)
sc <- merge(sc, pcs[, .(vcf_id = IID, PC1, PC2, PC3, PC4)], by = "vcf_id", all.x = TRUE)
sc[, sex := factor(sex)]
fwrite(unique(sc[, .(family, role, relation, vcf_id, sample_id, ancestry, carrier, is_affected, group)])[order(family, -role)],
       file.path(D, "analysis_membership.tsv"), sep = "\t")
cat("Members by group (all scores share these):\n"); print(unique(sc[, .(vcf_id, group)])[, .N, by = group])

one_sided_t <- function(x, alt = "greater") { x <- x[is.finite(x)]; if (length(x) > 1) t.test(x, alternative = alt)$p.value else NA_real_ }
one_sided_w <- function(x, alt = "greater") { x <- x[is.finite(x)]; if (length(x) > 1) suppressWarnings(wilcox.test(x, alternative = alt)$p.value) else NA_real_ }

# cases above the controls in the main analysis -> probands expected above their relatives
dir_tab <- sc[Pt_role == "main (best Pt)" & is.finite(controls_mean_z), .(ctl = controls_mean_z[1]), by = prs]
dir_tab[, alt := fifelse(ctl < 0, "greater", "less")]
alt_of <- function(p) { a <- dir_tab[prs == p, alt]; if (length(a)) a else "greater" }
res_main <- list(); res_g2 <- list(); res_ptdt <- list()
for (anc_set in c("all", "EUR")) for (key in unique(sc[, paste(prs, Pt_role, sep = "|")])) {
  p <- strsplit(key, "|", fixed = TRUE)[[1]]
  d <- sc[prs == p[1] & Pt_role == p[2]]
  if (anc_set == "EUR") d <- d[family %in% d[role == "Proband" & ancestry == "EUR", family]]

  # main test: one value per family, proband minus the mean of its eligible relatives
  m <- d[group %in% c("proband", "unaffected carrier relative")]
  m <- m[family %in% m[, .(ok = any(group == "proband") & any(group != "proband")), by = family][ok == TRUE, family]]
  if (nrow(m)) {
    per_fam <- m[, .(diff = z[group == "proband"][1] - mean(z[group != "proband"]),
                     n_rel = sum(group != "proband")), by = family]
    lmm_p <- NA_real_; lmm_b <- NA_real_
    if (uniqueN(m$family) >= 3) {
      f <- lmer(z ~ I(group == "proband") + (1 | family), data = m, REML = TRUE)
      tt <- coef(summary(f))[2, ]; lmm_b <- tt[1]
      lmm_p <- pt(tt[3], df = nrow(m) - uniqueN(m$family) - 1, lower.tail = alt_of(p[1]) == "less")
    }
    res_main[[length(res_main) + 1]] <- data.table(prs = p[1], Pt = p[2], ancestry = anc_set,
      n_families = nrow(per_fam), n_relatives = sum(per_fam$n_rel), mean_diff_SD = mean(per_fam$diff),
      expected = fifelse(alt_of(p[1]) == "greater", "proband higher", "proband lower"),
      p_paired_t_1sided = one_sided_t(per_fam$diff, alt_of(p[1])), p_wilcoxon_1sided = one_sided_w(per_fam$diff, alt_of(p[1])),
      lmm_beta = lmm_b, lmm_p_1sided = lmm_p)
  }

  # test 2: group means with a family random effect and sex, plus PCs when there are enough families;
  # standardised PCs and sum-coded sex put each group mean at average ancestry and sex
  g <- d[group %in% c("proband", "unaffected carrier relative", "non-carrier relative")]
  g[, group := factor(group, levels = c("proband", "unaffected carrier relative", "non-carrier relative"))]
  for (pc in c("PC1", "PC2", "PC3", "PC4")) set(g, j = pc, value = as.numeric(scale(g[[pc]])))
  g[, sex := factor(sex)]; contrasts(g$sex) <- contr.sum(nlevels(g$sex))
  if (uniqueN(g$family) >= 5 && uniqueN(g$group) > 1) {
    fml <- if (uniqueN(g$family) >= 15) z ~ 0 + group + sex + PC1 + PC2 + PC3 + PC4 + (1 | family) else z ~ 0 + group + sex + (1 | family)
    f <- lmer(fml, data = g, REML = TRUE)
    cf <- coef(summary(f)); cf <- cf[grepl("^group", rownames(cf)), , drop = FALSE]
    res_g2[[length(res_g2) + 1]] <- data.table(prs = p[1], Pt = p[2], ancestry = anc_set,
      group = sub("^group", "", rownames(cf)), n = as.integer(table(g$group)[sub("^group", "", rownames(cf))]),
      mean_z_adj = cf[, 1], se = cf[, 2], controls_mean_z = d$controls_mean_z[1],
      model = deparse(fml, width.cutoff = 200L))
  }

  # pTDT: proband and both parents ("Trio relative 1/2", or mother and father)
  tri <- d[, .(child = z[role == "Proband"][1],
               par = list(z[grepl("^Trio relative|^mother$|^father$", relation, ignore.case = TRUE)])), by = family]
  tri <- tri[lengths(par) == 2]
  if (nrow(tri)) {
    tri[, mid := sapply(par, mean)]
    tri[, dev := child - mid]
    res_ptdt[[length(res_ptdt) + 1]] <- data.table(prs = p[1], Pt = p[2], ancestry = anc_set, n_trios = nrow(tri),
      mean_dev = mean(tri$dev), expected = fifelse(alt_of(p[1]) == "greater", "child higher", "child lower"),
      p_1sided = one_sided_t(tri$dev, alt_of(p[1])))
  }
}
show <- function(x, f, title) { x <- rbindlist(x); cat("\n==", title, "==\n")
  if (!nrow(x)) { cat("not enough families for this test\n"); return(invisible()) }
  fwrite(x, file.path(D, f), sep = "\t"); print(x, digits = 3) }
show(res_main, "main_test_proband_vs_carrier_relative.tsv", "Main test: proband vs unaffected carrier relatives (one-sided)")
show(res_g2, "test2_groups.tsv", "Test 2: adjusted mean z by group (case cohort = 0)")
show(res_ptdt, "option_ptdt.tsv", "Option: pTDT in complete trios")

pd <- sc[Pt_role == "main (best Pt)"]
pd[, fam_lab := factor(family, levels = rev(sort(unique(family))))]
gp <- ggplot(pd, aes(z, fam_lab)) +
  geom_vline(xintercept = 0, colour = "#332288", linetype = 2) +
  geom_vline(aes(xintercept = controls_mean_z), colour = "#CC6677", linetype = 3) +
  geom_line(aes(group = family), colour = "grey70") +
  geom_point(aes(shape = group, colour = group), size = 2.4) +
  scale_colour_manual(values = c("proband" = "#332288", "unaffected carrier relative" = "#CC6677",
    "non-carrier relative" = "#88CCEE", "affected relative" = "#117733", "relative, carrier unknown" = "grey50")) +
  facet_wrap(~ prs, nrow = 1) + theme_bw(base_size = 10) +
  labs(x = "PRS (z on the case cohort scale: dashed = case mean, dotted = control mean)", y = NULL, colour = NULL, shape = NULL) +
  theme(legend.position = "bottom")
ggsave(file.path(D, "family_prs_by_family.png"), gp, width = 3 + 3 * uniqueN(pd$prs), height = 7, dpi = 200)
cat("\nOutputs in", D, "\n")
