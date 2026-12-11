# 15_lsc17_survival.R
# Session 15 (v2): does a published "stemness" score predict survival?
#
# The LSC17 score (Ng et al., Nature 2016) is a weighted sum of 17 genes that
# are switched on in leukaemic stem cells, the few cells that can regrow the
# leukaemia after treatment. The weights were fixed in the original paper, so
# nothing here is fitted to our data: we only calculate the score and ask
# whether patients with a high score die sooner. That makes it a fair test.
#
#  1. The 17 genes and their published weights, matched by Ensembl ID (several
#     have been renamed since 2014, for example GPR56 is now ADGRG1).
#  2. Beat AML main cohort (276): VST expression -> LSC17 score -> high / low at
#     the cohort median (the rule used by Ng et al.).
#  3. TCGA-LAML main cohort (111): the same score from GDC STAR counts.
#  4. Sanity checks: the score should be higher in ELN adverse-risk AML and
#     lower in NPM1-mutated AML (NPM1-mutated AML is CD34-low and less stem-like).
#  5. Survival in each cohort: Kaplan-Meier high vs low (log-rank test); Cox
#     per 1 SD of score, unadjusted, + age, + age + genetic risk group (ELN 2017
#     in Beat AML, cytogenetic risk in TCGA). Harrell's C (how often the model
#     ranks two patients in the right order) with and without the score.
#     Exploratory extra: the same Cox inside NPM1-mutated AML only.
#
# Survival definitions are the Session 9 ones (results/survival_beataml.csv and
# the cBioPortal OS_MONTHS / OS_STATUS for TCGA). Treatment varied a lot and is
# not modelled, so like Session 9 this is exploratory.
#
# Run from the repo root:  Rscript scripts/15_lsc17_survival.R
# Needs data/ (01_download.R), results/cohort.csv (02),
# results/survival_beataml.csv (10) and results/tcga_cohort.csv (08).
# Downloads the TCGA STAR counts (about 650 MB) and the cBioPortal clinical
# table into data/tcga/ if 08 hasn't already.

suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
  library(dplyr)
  library(jsonlite)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

set.seed(2026)   # nothing here is random; set for consistency
options(timeout = 3600)
dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
tcga_dir <- "data/tcga"
dir.create(file.path(tcga_dir, "star"), recursive = TRUE, showWarnings = FALSE)
gdc  <- "https://api.gdc.cancer.gov"
cbio <- "https://www.cbioportal.org/api/studies/laml_tcga_pub"

lsc_cols <- c(low = "#0072B2", high = "#D55E00")
save_fig <- function(p, file, w = 7, h = 5) {
  ggsave(file.path("figures", file), p, width = w, height = h, dpi = 300)
  cat("Saved figures/", file, "\n", sep = "")
}

# ---- 1. The 17 genes and their weights ----------------------------------------
# Weights from Ng et al., Nature 2016 (540:433), as reprinted in Vasseur et al.,
# Blood Advances 2023 (ALFA study, doi 10.1182/bloodadvances.2023010155). Positive weight = higher expression pushes the
# score up (more stem-like); negative weight pushes it down.
lsc17 <- data.frame(
  gene_2016 = c("DNMT3B", "ZBTB46", "NYNRIN", "ARHGAP22", "LAPTM4B", "MMRN1",
                "DPYSL3", "KIAA0125", "CDK6", "CPXM1", "SOCS2", "SMIM24", "EMP1",
                "NGFRAP1", "CD34", "AKR1C3", "GPR56"),
  weight = c(0.0874, -0.0347, 0.00865, -0.0138, 0.00582, 0.0258, 0.0284, 0.0196,
             -0.0704, -0.0258, 0.0271, -0.0226, 0.0146, 0.0465, 0.0338, -0.0402,
             0.0501),
  ensembl = c("ENSG00000088305", "ENSG00000130584", "ENSG00000205978",
              "ENSG00000128805", "ENSG00000104341", "ENSG00000138722",
              "ENSG00000113657", "ENSG00000226777", "ENSG00000105810",
              "ENSG00000088882", "ENSG00000120833", "ENSG00000095932",
              "ENSG00000134531", "ENSG00000166681", "ENSG00000174059",
              "ENSG00000196139", "ENSG00000205336"))

# ---- 2. Beat AML ---------------------------------------------------------------
cohort <- read.csv("results/cohort.csv") %>% filter(main_cohort)
stopifnot(nrow(cohort) == 276)
raw <- fread("data/beataml_waves1to4_counts_dbgap.txt")
lsc17$symbol_beataml <- raw$display_label[match(lsc17$ensembl, raw$stable_id)]
stopifnot(!anyNA(lsc17$symbol_beataml))
cnt_b <- as.matrix(raw[, cohort$dbgap_rnaseq_sample, with = FALSE])
rownames(cnt_b) <- raw$stable_id
storage.mode(cnt_b) <- "integer"

# VST = variance-stabilising transform: a log2-like scale on which a 1-unit
# change means about a doubling. Same low-count rule as Sessions 3 and 13 (at
# least 10 reads in at least 100 samples), with the 17 genes always kept.
vst_of <- function(cnt, n_small) {
  keep <- rowSums(cnt >= 10) >= n_small
  keep[lsc17$ensembl] <- TRUE
  cd <- data.frame(row.names = colnames(cnt), x = rep(1, ncol(cnt)))
  assay(vst(DESeqDataSetFromMatrix(cnt[keep, ], colData = cd, design = ~ 1),
            blind = TRUE))
}
vst_b <- vst_of(cnt_b, 100)
lsc_score <- function(v) colSums(v[lsc17$ensembl, ] * lsc17$weight)

ba <- read.csv("results/survival_beataml.csv") %>%
  left_join(data.frame(dbgap_rnaseq_sample = colnames(vst_b),
                       lsc17 = lsc_score(vst_b)), by = "dbgap_rnaseq_sample")
# Median of all 276 main-cohort patients, so the split doesn't depend on who
# has follow-up.
med_b <- median(lsc_score(vst_b))
ba <- ba %>% mutate(
  lsc_group = factor(ifelse(lsc17 > med_b, "high", "low"), levels = c("low", "high")),
  lsc17_sd  = (lsc17 - mean(lsc17)) / sd(lsc17),
  age = ageAtDiagnosis,
  # Three clean ELN 2017 groups; mixed calls (FavorableOrIntermediate etc.) and
  # missing karyotype are left out of the adjusted model only.
  risk = factor(ifelse(ELN2017 %in% c("Favorable", "Intermediate", "Adverse"),
                       ELN2017, NA), levels = c("Favorable", "Intermediate", "Adverse")),
  NPM1 = factor(NPM1, levels = c("wt", "mut")))
cat("Beat AML: ", nrow(ba), " patients with survival, ", sum(ba$death),
    " deaths; LSC17 median ", round(med_b, 3), "\n", sep = "")

# ---- 3. TCGA-LAML ----------------------------------------------------------------
gdc_files <- function(filters, fields) {
  body <- toJSON(list(filters = filters, fields = paste(fields, collapse = ","),
                      size = 2000, format = "JSON"), auto_unbox = TRUE)
  r <- httr::POST(paste0(gdc, "/files"), body = body, httr::content_type_json())
  httr::stop_for_status(r)
  fromJSON(httr::content(r, as = "text", encoding = "UTF-8"))$data$hits
}
f_and <- function(...) list(op = "and", content = list(...))
f_eq  <- function(field, value) list(op = "=", content = list(field = field, value = value))
fetch_gdc <- function(file_id, md5, dest) {
  if (file.exists(dest) && unname(tools::md5sum(dest)) == md5) return(invisible(TRUE))
  for (attempt in 1:6) {
    ok <- tryCatch({ download.file(paste0(gdc, "/data/", file_id), dest,
                                   mode = "wb", quiet = TRUE); TRUE },
                   error = function(e) FALSE, warning = function(w) FALSE)
    if (ok && unname(tools::md5sum(dest)) == md5) return(invisible(TRUE))
    Sys.sleep(2^attempt)
  }
  stop("Download failed or md5 mismatch for ", file_id)
}

# TCGA is optional: if GDC or cBioPortal can't be reached (some cloud setups
# block them), the script carries on with Beat AML alone and says so.
load_tcga <- function() {
  tcga_pt <- read.csv("results/tcga_cohort.csv") %>% filter(main_cohort)
  stopifnot(nrow(tcga_pt) == 111)

  # Same manifest file and folder as 08, so either script can reuse the other's
  # downloads. Only the 111 main-cohort aliquots are needed here.
  star_manifest_file <- file.path(tcga_dir, "star_manifest.csv")
  if (!file.exists(star_manifest_file)) {
    hits <- gdc_files(f_and(f_eq("cases.project.project_id", "TCGA-LAML"),
                            f_eq("analysis.workflow_type", "STAR - Counts"),
                            f_eq("data_type", "Gene Expression Quantification")),
                      c("file_id", "md5sum", "cases.submitter_id",
                        "associated_entities.entity_submitter_id"))
    write.csv(data.frame(file_id = hits$file_id, md5sum = hits$md5sum,
                         patient = sapply(hits$cases, function(x) x$submitter_id[1]),
                         aliquot = sapply(hits$associated_entities,
                                          function(x) x$entity_submitter_id[1])),
              star_manifest_file, row.names = FALSE)
  }
  man <- read.csv(star_manifest_file) %>% filter(aliquot %in% tcga_pt$aliquot)
  stopifnot(nrow(man) == 111)
  for (i in seq_len(nrow(man))) {
    fetch_gdc(man$file_id[i], man$md5sum[i],
              file.path(tcga_dir, "star", paste0(man$file_id[i], ".tsv")))
  }
  one <- function(id) fread(file.path(tcga_dir, "star", paste0(id, ".tsv")), skip = 1,
                            select = c("gene_id", "unstranded"))[!grepl("^N_", gene_id)]
  first <- one(man$file_id[1])
  cnt_t <- sapply(man$file_id, function(id) {
    x <- one(id)
    stopifnot(identical(x$gene_id, first$gene_id))
    x$unstranded
  })
  rownames(cnt_t) <- sub("\\..*$", "", first$gene_id)   # drop the version suffix
  colnames(cnt_t) <- man$aliquot
  cnt_t <- cnt_t[!duplicated(rownames(cnt_t)), ]        # PAR_Y copies
  storage.mode(cnt_t) <- "integer"
  stopifnot(all(lsc17$ensembl %in% rownames(cnt_t)))
  vst_t <- vst_of(cnt_t, 31)

  cbio_file <- file.path(tcga_dir, "cbioportal_laml_tcga_pub_clinical.csv")
  if (!file.exists(cbio_file)) {
    get_cbio <- function(type) fromJSON(paste0(cbio, "/clinical-data?clinicalDataType=",
                                               type, "&projection=SUMMARY&pageSize=100000"))
    long <- rbind(get_cbio("PATIENT")[, c("patientId", "clinicalAttributeId", "value")],
                  get_cbio("SAMPLE")[, c("patientId", "clinicalAttributeId", "value")])
    wide <- dcast(as.data.table(long), patientId ~ clinicalAttributeId,
                  value.var = "value", fun.aggregate = function(x) x[1], fill = NA)
    write.csv(wide, cbio_file, row.names = FALSE)
  }
  tcga_clin <- read.csv(cbio_file)

  med_t <- median(lsc_score(vst_t))
  tc <- tcga_pt %>%
    select(patient, aliquot, NPM1, FLT3_ITD, age, cyto_risk) %>%
    left_join(data.frame(aliquot = colnames(vst_t), lsc17 = lsc_score(vst_t)), by = "aliquot") %>%
    left_join(tcga_clin[, c("patientId", "OS_MONTHS", "OS_STATUS")],
              by = c("patient" = "patientId")) %>%
    mutate(os_months = as.numeric(OS_MONTHS), death = as.integer(OS_STATUS == "1:DECEASED"),
           lsc_group = factor(ifelse(lsc17 > med_t, "high", "low"), levels = c("low", "high")),
           lsc17_sd = (lsc17 - mean(lsc17)) / sd(lsc17),
           risk = factor(recode(cyto_risk, "Intermediate/Normal" = "Intermediate",
                                "Poor" = "Adverse"),
                         levels = c("Favorable", "Intermediate", "Adverse")),
           NPM1 = factor(NPM1, levels = c("wt", "mut"))) %>%
    filter(!is.na(os_months), !is.na(death))
  cat("TCGA-LAML: ", nrow(tc), " patients with survival, ", sum(tc$death),
      " deaths; LSC17 median ", round(med_t, 3), "\n", sep = "")
  list(tc = tc, vst = vst_t)
}
tcga <- tryCatch(load_tcga(), error = function(e) {
  message("TCGA-LAML skipped: ", conditionMessage(e)); NULL })
have_tcga <- !is.null(tcga)
if (have_tcga) { tc <- tcga$tc; vst_t <- tcga$vst }

# Per-patient scores (no expression values, only the score and the split)
write.csv(rbind(
  ba %>% transmute(cohort = "Beat AML", id = dbgap_rnaseq_sample, NPM1, risk, lsc17,
                   lsc_group),
  if (have_tcga) tc %>% transmute(cohort = "TCGA-LAML", id = patient, NPM1, risk,
                                  lsc17, lsc_group)),
  "results/lsc17_scores.csv", row.names = FALSE)

# Per-gene check: how much does each gene move the score? (weight x SD of its
# expression). A gene with a big weight but almost no spread contributes little.
gene_tab <- lsc17 %>% mutate(
  current_symbol = c("DNMT3B", "ZBTB46", "NYNRIN", "ARHGAP22", "LAPTM4B", "MMRN1",
                     "DPYSL3", "FAM30A", "CDK6", "CPXM1", "SOCS2", "SMIM24", "EMP1",
                     "BEX3", "CD34", "AKR1C3", "ADGRG1"),
  sd_vst_beataml = apply(vst_b[ensembl, ], 1, sd),
  sd_vst_tcga    = if (have_tcga) apply(vst_t[ensembl, ], 1, sd) else NA,
  contribution_beataml = abs(weight) * sd_vst_beataml,
  contribution_tcga    = abs(weight) * sd_vst_tcga,
  cor_with_score_beataml = as.numeric(cor(t(vst_b[ensembl, ]), lsc_score(vst_b))),
  cor_with_score_tcga    = if (have_tcga) as.numeric(cor(t(vst_t[ensembl, ]),
                                                     lsc_score(vst_t))) else NA)
write.csv(gene_tab, "results/lsc17_genes.csv", row.names = FALSE)

# ---- 4. Sanity checks ------------------------------------------------------------
both <- rbind(ba %>% transmute(cohort = "Beat AML", NPM1, risk, lsc17_sd),
              if (have_tcga) tc %>% transmute(cohort = "TCGA-LAML", NPM1, risk, lsc17_sd))
sanity <- do.call(rbind, lapply(split(both, both$cohort), function(d) {
  r <- d[!is.na(d$risk), ]
  data.frame(cohort = d$cohort[1],
             check = c("NPM1-mutated vs wild-type (Wilcoxon)",
                       "Trend across risk groups (Spearman, Fav < Int < Adv)"),
             estimate = c(median(d$lsc17_sd[d$NPM1 == "mut"]) -
                            median(d$lsc17_sd[d$NPM1 == "wt"]),
                          cor(as.numeric(r$risk), r$lsc17_sd, method = "spearman")),
             p = c(wilcox.test(lsc17_sd ~ NPM1, data = d)$p.value,
                   cor.test(as.numeric(r$risk), r$lsc17_sd, method = "spearman",
                            exact = FALSE)$p.value))
}))
print(sanity)
write.csv(sanity, "results/lsc17_sanity_checks.csv", row.names = FALSE)

p_box <- ggplot(both %>% filter(!is.na(risk)) %>%
                  mutate(NPM1 = ifelse(NPM1 == "mut", "NPM1-mutated", "NPM1 wild-type")),
                aes(risk, lsc17_sd)) +
  geom_boxplot(outlier.shape = NA, fill = "grey92") +
  geom_jitter(aes(colour = NPM1), width = 0.15, size = 1, alpha = 0.7) +
  scale_colour_manual(values = c("NPM1-mutated" = "#D55E00", "NPM1 wild-type" = "grey45"),
                      name = NULL) +
  facet_wrap(~ cohort) +
  labs(x = if (have_tcga) "Genetic risk group (ELN 2017 in Beat AML, cytogenetic risk in TCGA)" else "Genetic risk group (ELN 2017)",
       y = "LSC17 score (SD units, 0 = cohort mean)",
       title = "The stem-cell score is highest in adverse-risk AML",
       subtitle = "Each dot is one patient") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
save_fig(p_box, "15_lsc17_by_risk.png", w = 8, h = 4.5)

# ---- 5. Survival ------------------------------------------------------------------
cox_rows <- function(fit, cohort, model) {
  s <- summary(fit); ci <- s$conf.int
  i <- grep("^lsc17_sd$|^lsc_grouphigh$", rownames(ci))
  data.frame(cohort = cohort, model = model, term = rownames(ci)[i],
             HR = ci[i, "exp(coef)"], CI_low = ci[i, "lower .95"],
             CI_high = ci[i, "upper .95"], p = s$coefficients[i, "Pr(>|z|)"],
             n = fit$n, deaths = fit$nevent, C = s$concordance[1], row.names = NULL)
}
cindex <- function(f, d) summary(coxph(f, data = d))$concordance[1]

run_cohort <- function(d, name) {
  cc <- d[!is.na(d$risk) & !is.na(d$age), ]
  cox <- rbind(
    cox_rows(coxph(Surv(os_months, death) ~ lsc_group, data = d), name, "High vs low (median split)"),
    cox_rows(coxph(Surv(os_months, death) ~ lsc17_sd, data = d), name, "Per 1 SD"),
    cox_rows(coxph(Surv(os_months, death) ~ lsc17_sd + age, data = d), name, "Per 1 SD + age"),
    cox_rows(coxph(Surv(os_months, death) ~ lsc17_sd + age + risk, data = cc), name,
             "Per 1 SD + age + risk group"),
    cox_rows(coxph(Surv(os_months, death) ~ lsc17_sd + age,
                   data = d[d$NPM1 == "mut", ]), name, "NPM1-mutated only: per 1 SD + age"),
    # Same adjustment as the Session 9 subgroup model (age + FLT3-ITD), because
    # FLT3-ITD is the main known modifier of outcome in NPM1-mutated AML.
    cox_rows(coxph(Surv(os_months, death) ~ lsc17_sd + age + FLT3_ITD,
                   data = d[d$NPM1 == "mut", ]), name,
             "NPM1-mutated only: per 1 SD + age + FLT3-ITD"))
  ph <- cox.zph(coxph(Surv(os_months, death) ~ lsc17_sd + age + risk, data = cc))$table
  conc <- data.frame(cohort = name, n = nrow(cc), deaths = sum(cc$death),
                     C_age_risk = cindex(Surv(os_months, death) ~ age + risk, cc),
                     C_age_risk_lsc17 = cindex(Surv(os_months, death) ~ age + risk + lsc17_sd, cc),
                     lrt_p_adding_lsc17 = anova(
                       coxph(Surv(os_months, death) ~ age + risk, data = cc),
                       coxph(Surv(os_months, death) ~ age + risk + lsc17_sd, data = cc)
                     )[2, "Pr(>|Chi|)"],
                     ph_p_lsc17 = ph["lsc17_sd", "p"], ph_p_global = ph["GLOBAL", "p"])
  km <- survfit(Surv(os_months, death) ~ lsc_group, data = d)
  lr <- survdiff(Surv(os_months, death) ~ lsc_group, data = d)
  tb <- summary(km)$table
  s3 <- summary(km, times = 36, extend = TRUE)
  kmt <- data.frame(cohort = name, group = c("low", "high"), n = tb[, "records"],
                    deaths = tb[, "events"], median_OS_months = tb[, "median"],
                    OS_3yr = s3$surv,
                    logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE), row.names = NULL)
  list(cox = cox, conc = conc, km = km, kmt = kmt)
}
res_b <- run_cohort(ba, "Beat AML")
res_t <- if (have_tcga) run_cohort(tc, "TCGA-LAML") else NULL
cox_all <- rbind(res_b$cox, res_t$cox)
print(cox_all, digits = 3)
print(rbind(res_b$conc, res_t$conc), digits = 3)
print(rbind(res_b$kmt, res_t$kmt), digits = 3)
write.csv(cox_all, "results/lsc17_cox.csv", row.names = FALSE)
write.csv(rbind(res_b$conc, res_t$conc), "results/lsc17_concordance.csv", row.names = FALSE)
write.csv(rbind(res_b$kmt, res_t$kmt), "results/lsc17_km_summary.csv", row.names = FALSE)

# Kaplan-Meier: one panel per cohort, numbers at risk under each
km_panel <- function(res, title, xmax = 60, by = 12) {
  fit <- res$km
  strata <- rep(sub("^[^=]*=", "", names(fit$strata)), fit$strata)
  d <- rbind(data.frame(time = 0, surv = 1, n.censor = 0, group = c("low", "high")),
             data.frame(time = fit$time, surv = fit$surv, n.censor = fit$n.censor,
                        group = strata))
  d$group <- factor(d$group, levels = c("low", "high"))
  p_lr <- res$kmt$logrank_p[1]
  p <- ggplot(d, aes(time, surv, colour = group)) +
    geom_step(linewidth = 0.8) +
    geom_point(data = d[d$n.censor > 0, ], shape = 3, size = 1.3) +
    scale_colour_manual(values = lsc_cols, name = "LSC17 score",
                        labels = c(low = "Low (below median)", high = "High (above median)")) +
    scale_x_continuous(breaks = seq(0, xmax, by)) +
    scale_y_continuous(labels = scales::percent) +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1)) +
    annotate("text", x = xmax, y = 0.97, hjust = 1, size = 3.2,
             label = paste0("log-rank p = ", formatC(p_lr, format = "g", digits = 2))) +
    labs(x = "Months from diagnosis", y = "Overall survival", title = title) +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
  r <- summary(fit, times = seq(0, xmax, by), extend = TRUE)
  risk <- data.frame(time = r$time, n = r$n.risk,
                     group = factor(sub("^[^=]*=", "", as.character(r$strata)),
                                    levels = c("high", "low")))
  tab <- ggplot(risk, aes(time, group, label = n, colour = group)) +
    geom_text(size = 2.8, show.legend = FALSE) +
    scale_colour_manual(values = lsc_cols) +
    coord_cartesian(xlim = c(0, xmax)) +
    labs(x = NULL, y = NULL, subtitle = "Number at risk") +
    theme_minimal(base_size = 9) +
    theme(panel.grid = element_blank(), axis.text.x = element_blank())
  p / tab + plot_layout(heights = c(4, 1))
}
p_km <- km_panel(res_b, paste0("Beat AML (n = ", nrow(ba), ")"))
if (have_tcga) p_km <- p_km | km_panel(res_t, paste0("TCGA-LAML (n = ", nrow(tc), ")"))
p_km <- p_km +
  plot_annotation(title = "Patients with a high leukaemic stem cell score (LSC17) die sooner",
                  caption = "Split at each cohort's median score. Exploratory: treatment varied and is not modelled.")
save_fig(p_km, "15_lsc17_km.png", w = if (have_tcga) 10 else 6, h = 5.5)

# Forest plot of the per-SD hazard ratios
fp <- cox_all %>% filter(model != "High vs low (median split)") %>%
  mutate(model = factor(model, levels = rev(c("Per 1 SD", "Per 1 SD + age",
                                              "Per 1 SD + age + risk group",
                                              "NPM1-mutated only: per 1 SD + age",
                                              "NPM1-mutated only: per 1 SD + age + FLT3-ITD"))),
         label = sprintf("%.2f (%.2f to %.2f)", HR, CI_low, CI_high))
p_fp <- ggplot(fp, aes(HR, model)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2) +
  geom_point(size = 2.2, colour = "#D55E00") +
  geom_text(aes(label = label), vjust = -0.9, size = 2.8) +
  facet_wrap(~ cohort) +
  scale_x_log10() +
  labs(x = "Hazard ratio of death per 1 SD higher LSC17 score (log scale)", y = NULL,
       title = "Each step up in the score means a higher risk of death, until genetic risk is added",
       subtitle = "Above 1 = higher risk of death. Bars are 95% confidence intervals.") +
  theme_bw(base_size = 10)
save_fig(p_fp, "15_lsc17_forest.png", w = 9, h = 4)

# ---- 6. Link to the NPM1 subgroups (Sessions 4, 5, 8) -------------------------
# Is the primitive-like (NEK10/FTO/USP44-high) group also the high-LSC17 group?
blk <- read.csv("results/block_nek10_fto_scores.csv") %>%
  select(dbgap_rnaseq_sample, core_score, block_group) %>%
  inner_join(data.frame(dbgap_rnaseq_sample = colnames(vst_b),
                        lsc17 = lsc_score(vst_b)), by = "dbgap_rnaseq_sample")
stopifnot(nrow(blk) == 100)
link <- data.frame(
  check = c("Spearman: LSC17 vs NEK10/FTO/USP44 core score (NPM1-mutated)",
            "Median LSC17, high (primitive-like) group",
            "Median LSC17, low (committed-like) group",
            "Wilcoxon p, high vs low group"),
  value = c(cor(blk$lsc17, blk$core_score, method = "spearman"),
            median(blk$lsc17[blk$block_group == "high"]),
            median(blk$lsc17[blk$block_group == "low"]),
            wilcox.test(lsc17 ~ block_group, data = blk)$p.value))
print(link)
write.csv(link, "results/lsc17_vs_subgroup.csv", row.names = FALSE)

writeLines(capture.output(sessionInfo()), "results/sessionInfo_15_lsc17.txt")
cat("Done.\n")
