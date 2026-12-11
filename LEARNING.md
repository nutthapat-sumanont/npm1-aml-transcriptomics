# Learning log

## Session map

Each session has one number, used in this log, CLAUDE.md and the script headers. Sessions 6 and 7, and 9 and 10, ran at the same time.

| Session | Date | Topic | Script | Pull request |
|---|---|---|---|---|
| 1 | 2026-10-26 | Setup, download, cohort | `01_download.R`, `02_cohort.R` | #1 |
| 2 | 2026-10-26 | QC of the counts | `03_qc.R` | #2 |
| 3 | 2026-10-26 | Differential expression | `04_deseq2.R` | #2 |
| 4 | 2026-10-26 | Gene-set enrichment, three-group plot | `05_enrichment.R` | #3 |
| 5 | 2026-10-26 | Subgroup vs published NPM1 subtypes | `06_subgroup.R`, `06b_deseq2_subgroups.R` | #4 |
| 6 | 2026-10-27 | Cell maturity (cell-type scores) | `07_cell_composition.R` | #5 |
| 7 | 2026-10-27 | Replication in TCGA-LAML | `08_tcga_replication.R` | #6 |
| 8 | 2026-10-27 | Ex vivo drug response | `09_drug_response.R` | #7 |
| 9 | 2026-10-27 | Survival (exploratory) | `10_survival.R` | #8 |
| 10 | 2026-10-27 | FTO vs IFEX9 (TCGA coverage) | `11_fto_locus.R` | #9 |
| 11 | 2026-10-27 | Project web page (GitHub Pages) | `12_build_site.R` | #10 |
| 12 | 2026-10-27 | Final session: README results, clean run, renv, TCGA in the gene lookup | `run_all.R`, `12_build_site.R`, `setup/renv_snapshot.R` | #11 |
| 13 | 2026-10-28 | Optional: NPM1 classifier (LASSO, nested CV, locked test in TCGA) | `13_classifier.R` | #12 |
| 14 | 2026-10-28 | Optional: paper figures and supplementary tables | `14_paper_figures.R` | #13 |
| 15 | 2026-12-11 | v2: LSC17 stem-cell score vs survival (Beat AML, repeated in TCGA-LAML); README rewrite, report, interview guide | `15_lsc17_survival.R` | none yet (branch `v2-lsc17-survival`, not merged) |

Three early commit messages carry the wrong number. They were already pushed, so they were left as they are rather than rewriting history:
- `bb97e57` says "Session 6" but belongs to Session 7 (TCGA).
- `bde346d` and `a448bd6` say "Session 9" but belong to Session 10 (FTO vs IFEX9).

## Results at a glance

One row per finding, with the number to remember and the figure that shows it (all in `figures/`). Details are in the session entries below.

| Session | Finding | Key number | Figure |
|---|---|---|---|
| 1, 2 | Main cohort: de novo AML at diagnosis, no APL or KMT2A fusions, one possible sample swap dropped | 276 patients: 100 NPM1-mutated, 176 wild-type | `03_pca_npm1.png` |
| 2 | NPM1 status is the biggest structured signal in the data; no batch effect by wave or specimen | NPM1 explains 43% of PC2; wave and specimen type < 5% of any PC | `03_pca_npm1.png` |
| 2 | Recorded sex vs expression: one mismatch (BA2294R), dropped | 276 of 277 agree | `03_sex_check.png` |
| 3 | Differential expression, NPM1-mutated vs wild-type | 1,019 genes at padj < 0.05 and abs(log2FC) > 1: 307 up, 712 down | `04_volcano.png` |
| 3 | Positive controls all pass | HOXA9 +1.60, HOXA10 +1.51, MEIS1 +1.60, PBX3 +1.91, HOXB2-9 +1.35 to +3.10, CD34 -4.00 | `04_volcano.png` |
| 3 | The top 50 genes put NPM1-mutated samples in one branch | 11 of the top 50 up, 38 down | `04_heatmap_top50.png` |
| 3 | Robust to adding FLT3-ITD to the model | 42 of top 50 stay in the top 50; log2FC r = 0.98 | none (`results/deseq2_sensitivity_flt3_summary.csv`) |
| 4 | The published Verhaak NPM1 signature is reproduced | UP NES +3.31 (FDR 2.4e-36); DN NES -3.76 (FDR 1.4e-96) | `05_gsea_verhaak_up.png`, `05_gsea_verhaak_dn.png` |
| 4, 5 | GO BP: HOX terms (and cilium terms) up; MHC class II and cell cycle down | 468 terms at FDR < 0.05, 154 after collapsing | `05_gsea_dotplot_gobp_collapsed.png` |
| 4 | Every significant Hallmark set is down | 23 of 49 at FDR < 0.05, all down | `05_gsea_dotplot_hallmark.png` |
| 4 | NPM1-mutated and KMT2A-rearranged AML share high HOXA9 and MEIS1 | Median HOXA9 12.2 vs 12.3 (p = 0.42), about 2.7 above other AML | `05_three_group_hoxa9_meis1.png` |
| 4, 8 | A NEK10/FTO/USP44-high group inside NPM1-mutated AML | 37 high, 63 low (three-gene k-means); bimodality coefficient 0.73 | `05_block_nek10_fto_usp44_wdr86.png` |
| 5, 8 | The high group is the Mer et al. "primitive" subtype | 32 of 37 high primitive-like, 54 of 63 low committed-like; primitive score vs core score Spearman 0.90 | `06_subgroup_primitive_committed.png` |
| 5, 8 | Co-mutations: TET2 and IDH2 in the high group, RAS pathway and DNMT3A in the low group | TET2 33% vs 11%, IDH2 39% vs 13%; NRAS and PTPN11 0% vs 20% and 25% | none (`results/subgroup_comutations.csv`) |
| 5, 8 | The HOX program is shared by both subgroups; NEK10, FTO, USP44 rise only in the high group | Of 1,019 genes: 521 shared, 381 mostly high, 117 mostly low | `06_subgroup_shared_vs_specific.png` |
| 6 | NPM1-mutated AML is less HSC-like and cDC-like, more promonocyte-like | Glass's d: HSC-like -0.75, cDC-like -0.87, Promono-like +0.54 | `07_celltype_scores.png` |
| 6 | Cell maturity explains only a small part of the NPM1 signal (two-score model; all six scores is an upper bound only) | log2FC r = 0.89, average 0.85x; 49 of top 50 still significant; HOXA9 105%, CD34 97% of size | `07_celltype_adjusted_lfc.png` |
| 7 | The Beat AML signature separates NPM1-mutated from wild-type in TCGA-LAML | ROC AUC 0.992 (95% CI 0.981 to 1.000), 111 patients | `08_tcga_signature_score_roc.png` |
| 7 | Fold changes agree between cohorts | Pearson r 0.74 (all 17,498 shared genes), 0.84 (Beat AML significant genes); 95.4% same direction; 48 of 49 top genes significant again | `08_tcga_lfc_vs_beataml.png` |
| 7 | The three-group HOXA9 / MEIS1 picture replicates | TCGA median HOXA9 11.3 (NPM1-mut) vs 11.3 (KMT2A-r) vs 8.6 (other) | `08_tcga_three_group_hoxa9_meis1.png` |
| 7 | The NEK10/FTO/USP44 module replicates, with a smaller high group | Pairwise Spearman 0.72 to 0.76; 6 of 31 high (19%) | `08_tcga_block_nek10_fto_usp44_wdr86.png` |
| 8 | NPM1 status alone barely changes ex vivo drug response | 0 of 123 drugs at FDR < 0.05 | `09_drug_volcano.png` |
| 8 | Venetoclax: primitive-like NPM1 AML far more sensitive; monocyte-like score drives resistance | Median AUC 65 vs 204 (FDR 8e-6); +13 AUC per monocyte-like unit | `09_venetoclax.png` |
| 8 | The Mer et al. kinase-inhibitor result doesn't come back clearly | Sunitinib FDR 0.32, sorafenib 0.41, quizartinib 0.99 | `09_subgroup_kinase_inhibitors.png` |
| 8 | No menin (or DOT1L) inhibitor in the Beat AML drug panel | 0 of 166 drugs | none (`results/drug_menin_check.csv`) |
| 9 | NPM1-mutated AML without FLT3-ITD (ELN 2022 favorable) survives longer | HR 0.41 (0.25 to 0.67) vs everyone else, age-adjusted | `10_km_npm1_flt3.png` |
| 9 | Survival of the NEK10/FTO/USP44 group is inconclusive | HR 1.19 (0.64 to 2.21), adjusted for age and FLT3-ITD; 25% power for HR 1.5 | `10_km_nek10_fto_usp44.png` |
| 10 | The "FTO" rise is IFEX9, a transcript starting in FTO intron 8 | IFEX9 exon 1 mean coverage 238 vs 4; exon 9 about 12-fold up; exons 1-8 not higher; IFEX9 junction reads 61 to 434 in all 6 high samples | `11_fto_coverage.png` |
| 11, 12 | Project web page with a gene lookup (Beat AML and TCGA side by side) | 19,654 genes; 17,681 with a TCGA result; `docs/` 8.4 MB | none (`docs/`) |
| 13 | A LASSO model predicts NPM1 status from expression | 33 genes; nested CV AUC 0.985 (10 repeats, 0.984 to 0.987); 5 genes already 0.976 | `13_classifier_roc.png` |
| 13 | The locked model holds up in TCGA-LAML | AUC 0.996 (95% CI 0.989 to 1.000); 108 of 111 called correctly | `13_classifier_roc.png` |
| 13 | HOXA9 + CD34 alone: good, but worse | CV AUC 0.950; TCGA 0.966 (0.934 to 0.997), 103 of 111; paired DeLong p = 0.046 | `13_classifier_roc.png` |
| 15 | A high LSC17 score goes with shorter survival, in both cohorts | Beat AML 3-yr OS 33% vs 55%, HR 1.84 (1.30 to 2.61); TCGA 19% vs 49%, HR 2.19 (1.38 to 3.48) | `15_lsc17_km.png` |
| 15 | ...but it adds little once genetic risk is known | per SD after age + risk: HR 1.16 (0.92 to 1.48) Beat AML, 1.28 (0.94 to 1.74) TCGA; C 0.718 to 0.717 and 0.714 to 0.726 | `15_lsc17_forest.png` |

## Candidate limitations and next steps (updated in Session 12, all sessions; Session 13 added)

This replaces the Session 5 list as the one to use for the README's Limitations and Next steps.

**Candidate limitations**

*Data and cohort*
- Observational data: associations, not cause and effect.
- Cohort limited to de novo AML at diagnosis; results may not carry over to secondary, therapy-related or relapsed AML.
- Bulk RNA-seq mixes leukaemic and non-leukaemic cells. The cell-type scores only describe the malignant hierarchy; T cells, B cells and other normal cells aren't separated, and blast percentage isn't in any model.
- NPM1 status is the clinical consensus call; the exome detects NPM1 in only 81 of 97 NPM1-mutated samples, so the exome can't fully cross-check it.
- KMT2A-PTD isn't tested consistently in Beat AML; 8 wild-type samples with PTD in their notes stay in the main cohort.
- Sex is unbalanced (64% female in NPM1-mutated vs 41% in wild-type); chrY genes and XIST had to be removed before enrichment, and one female sample (BA3206R) has partial Y expression.
- One sample dropped as a possible swap (BA2294R); others could exist that the sex check can't catch.
- Batch: the wave "Both" level has only 5 samples, and none of them has cell-type scores.
- Old gene annotation in Beat AML (Ensembl 75, GRCh37, 2014 symbols), and only gene-level counts are open, so FTO and IFEX9 can't be separated in Beat AML itself.

*Main analysis*
- Thresholds are choices: padj < 0.05 with abs(log2FC) > 1, the low-count filter (10 reads in 100 samples), the 2x rule for "shared vs mostly one subgroup", the 20-per-group rule for drugs, the k-means splits.
- Age, ELN risk and blast percentage aren't in the DESeq2 model.
- GSEA: gene sets overlap; Hallmark sets lean "down" as a group in our ranking; FDR is corrected within each collection, not across all of them. The cilium terms are unexplained.

*Subgroup*
- The NEK10/FTO/USP44 group was found in the same data it's tested in; the k-means split and the bimodality (coefficient 0.73) are modest evidence of two clean groups. The definition changed once (four genes to three, Session 8), which moved 4 samples.
- The primitive/committed call uses 11 marker genes, an approximation of Mer et al.'s method; both scores come from the same RNA-seq.
- Co-mutation tests rest on small numbers (36 vs 61 with exome data); the exome may miss subclonal mutations; FLT3-ITD comes from a clinical assay.
- TET2, IDH1 or IDH2 in the high group is a consistency check, not an independent test: the grouping was formed after looking at TCGA, partly from Beat AML itself.

*Cell maturity (Session 6)*
- Maturity is partly a consequence of NPM1 (a mediator), not only a confounder, so adjusting for it can remove real NPM1 biology (CD34 is the clearest case).
- The scores are built from the same RNA-seq, so a gene inside a signature is adjusted for itself (MEIS1 in HSC-like; TRH and POU4F1 in GMP-like).
- Only 270 of 276 samples have scores, so wave has two levels in those models. The all-six model is an upper bound only (the scores predict NPM1 with AUC 0.93).

*Replication in TCGA-LAML (Session 7)*
- TCGA is small (31 NPM1-mutated, 80 wild-type, 9 KMT2A-rearranged) and came from a single centre with younger patients.
- Different genome build and annotation (GRCh38, GENCODE v36); 96.4% of Beat AML genes match by Ensembl ID, so a few genes can't be compared.
- NPM1 calls needed a rule where the paper and the clinical test disagree (3 patients dropped), and the KMT2A FISH cut-off (20% of cells) was set by looking at the data.
- The model has no batch terms (TCGA has no waves; plate was checked by PCA only).
- The high group is smaller in TCGA (19% vs 37%), and the co-mutation pattern differs (mainly IDH1 in TCGA, TET2 and IDH2 in Beat AML).

*Drug response (Session 8)*
- Ex vivo, 3-day, single-drug AUC isn't clinical response (no bone marrow environment, no combinations such as venetoclax + azacitidine).
- Only 211 of 276 main-cohort samples have drug data on the same specimen (206 in the analysis set); many drugs were tested on fewer samples and 42 were skipped.
- NPM1-mutated cells have lower AUC for most drugs (90 of 123), which may be a general survival-in-the-dish effect rather than anything drug-specific.
- Subgroup and HOX-score drug results are report only, from a split found in the same data, and largely the same patients as Mer et al. used.
- No menin or DOT1L inhibitor in the panel, so the menin hypothesis can't be tested with drug data.

*Survival (Session 9)*
- Treatment varied a lot and isn't modelled; transplant can't be used as a simple yes/no variable (immortal time bias).
- Underpowered within NPM1-mutated AML: 44 deaths give 25% power for HR 1.5; TCGA (22 deaths, 2 in the high group) gives almost no information.
- Time zero was inferred from the data, not the data dictionary; ELN 2022 risk isn't available (only ELN 2017); the proportional hazards assumption is borderline for age and for the high vs low term.

*FTO vs IFEX9 (Session 10)*
- Only 6 high samples in TCGA; the coverage is unstranded (the junctions give the strand); recount3 uses GENCODE v26, not the v36 used in Session 7.
- Whether IFEX9 drives anything or is only a marker of the primitive state is unknown.

*Reproducibility and the web page (Sessions 11, 12)*
- `renv.lock` records exact versions, but a full `renv::restore()` from source was only tested for a few packages, and `setup/cloud_setup.sh` installs the newest r2u binaries, which can drift from the lockfile over time.
- The pipeline downloads from GitHub, GDC, cBioPortal, recount3 and Ensembl; if any of them changes or goes offline, a rerun can fail or differ.
- The gene lookup shows quartiles only (no per-sample values); its KMT2A-rearranged box is for comparison and isn't in any model; "not tested in TCGA" covers both "no matching ID" and "too few reads".

*NPM1 classifier (Session 13)*
- NPM1 status has one of the strongest expression signatures in AML, so a high AUC is expected; the classifier shows the signal is easy to read and travels between cohorts, not new biology, and it doesn't replace the DNA test.
- The 33 genes are one good panel among many: LASSO keeps one gene from a correlated group (HOXA9 and MEIS1 aren't in it), and only 3 genes were picked in all 50 outer fits.
- TCGA is small (31 NPM1-mutated), so its AUC has a wide-ish interval (0.989 to 1.000) and one patient moves accuracy by 0.9 points.
- The TCGA rescaling uses the mean and SD of the whole TCGA cohort, so it needs a batch of samples (it can't score one new patient on its own) and assumes a similar case mix (28% vs 36% NPM1-mutated).
- The Beat AML VST and gene filter were fitted on all 276 samples before cross-validation (no labels used); the 0.5 cut-off for calls isn't tuned for any purpose.
- 9 of the 33 genes are lncRNAs, antisense genes or pseudogenes with 2014 Ensembl names, harder to interpret and partly renamed since.

**Candidate next steps**
- Test published menin-inhibitor response signatures (genes that fall after revumenib or VTP-50469) against our NPM1 and subgroup rankings; the gene lists have to come from papers. Or use a dataset with menin-inhibitor response (cell-line screens or newer patient cohorts).
- Test "TET2, IDH1 or IDH2 in the high group" in a third cohort (for example Leucegene) as a stated hypothesis.
- IFEX9: check DNA methylation at IFEX9 exon 1 in TCGA (450k arrays); define the subgroup by IFEX9 directly in TCGA; look at the 2 wild-type samples that express IFEX9 and whether IFEX9 is on/off or a dial.
- Replicate the venetoclax, MEK and panobinostat subgroup differences in independent ex vivo data (for example FIMM / Helsinki, or the Kuusanmäki et al. venetoclax screen); check venetoclax within FLT3-ITD-negative cases and by specimen type.
- Drug data: correct for each sample's general sensitivity (its average AUC across drugs); consider adding the 4 wild-type patients with diagnostic drug data on another specimen.
- Survival: a landmark analysis from day 60 (separating early deaths), a pooled Beat AML + TCGA model stratified by cohort, ELN 2022 risk groups, or a larger published cohort (Mer et al.).
- Deconvolution that includes non-leukaemic cells (CIBERSORTx-style), as a second way to ask the cell-mix question; adjust for blast percentage or NPM1 VAF as a purity proxy.
- Look at the genes that fall most with cell-type adjustment (CLIP3, FGD5, CLEC9A).
- The two TCGA wild-type samples with an NPM1-like score (TCGA-AB-2851, 2873): a missed NPM1 mutation, or NPM1-like AML without it?
- Identify the HOXA9-high "other AML" cases (KMT2A-PTD, NUP98 fusions, other lesions?).
- Check why CD34 is lower in the primitive-like group than in the committed-like group, against Mer et al.
- Look into the cilium terms (leading-edge genes, literature).
- A full `renv::restore()` on a fresh machine, to prove the lockfile end to end.
- Classifier: test the locked model in a third cohort (for example Leucegene) and outside de novo AML at diagnosis; build a single-sample version (gene pairs or ranks) that needs no cohort-level rescaling.
- Switch on GitHub Pages, and write the README and overview placeholders (Summary, Background, Question, Interpretation, Limitations, Next steps, AI use).

## Session 1 (2026-10-26): setup, download, first look at the cohort

**What we did**
- Installed R 4.6.1 and all 12 packages from r2u, which serves CRAN and Bioconductor packages as ready-built Ubuntu binaries. Nothing compiles, so the whole install took about 1 minute. `setup/cloud_setup.sh` repeats it for new cloud sessions.
- `scripts/01_download.R` downloads six Beat AML 2.0 files into `data/` and checks none is a Git LFS pointer (a ~130 byte text stub that stands in for the real file).
- `scripts/02_cohort.R` (part 1) prints every clinical column. No filtering yet.

**Key numbers**
- Files: raw counts 117 MB, normalized expression 268 MB, drug AUCs 18 MB, mutations 3.5 MB, clinical 0.5 MB, sample mapping 0.07 MB.
- Clinical summary: 942 samples from 805 patients, 95 columns. One row is one sample, so some patients appear more than once.
- 698 samples have an RNA-seq ID, but only 671 are in the counts matrix (the rest failed RNA QC).

**What I should understand**
- Git LFS: big files on GitHub are replaced by small pointer files. Download the wrong way and you get the pointer, which still "downloads fine". Always check file size.
- The clinical `NPM1` column is the clinical lab call (usually PCR). It agrees with the exome calls in 862 of 903 samples; 39 are positive clinically but not in the exome data, which is expected because the NPM1 4-base insertion is hard for exome variant callers.

**Cohort (approved plan, `scripts/02_cohort.R` part 2)**

| Step | Filter | Samples | Patients | NPM1 mut / wt |
|---|---|---|---|---|
| 0 | All samples | 942 | 805 | 240 / 698 |
| 1 | RNA-seq in counts matrix | 671 | 613 | 174 / 493 |
| 2 | AML at sampling | 654 | 596 | 174 / 476 |
| 3 | Initial diagnosis | 445 | 443 | 125 / 320 |
| 4 | NPM1 known | 445 | 443 | 125 / 320 |
| 5 | One sample per patient | 443 | 443 | 125 / 318 |

- Final cohort: 443 patients, 125 NPM1-mutated and 318 wild-type. Saved in `results/cohort.csv`, with the step counts in `results/cohort_flow.csv`.
- Duplicate rule: keep the earliest sample, and bone marrow first if two are tied. Patient 2280 kept a bone marrow sample. Patient 2403 kept a leukapheresis sample, because it was collected a day before their bone marrow sample.
- Specimen type is unbalanced: bone marrow is 66% of mutated samples but 59% of wild-type. That's a reason to put specimen type in the DESeq2 design.

**Cohort refinement (steps 6 to 8, added after review)**

| Step | Filter | Samples | NPM1 mut / wt | % mutated |
|---|---|---|---|---|
| 5 | One sample per patient | 443 | 125 / 318 | 28.2 |
| 6 | De novo AML only | 317 | 102 / 215 | 32.2 |
| 7 | Drop APL | 301 | 102 / 199 | 33.9 |
| 8 | Drop KMT2A fusions | **277** | **100 / 177** | **36.1** |

Why each filter:
- **De novo only.** NPM1-mutated AML is almost always de novo, but secondary AML (transformed from MDS/MPN) and therapy-related AML have their own expression programs. When those cases sit mostly in the wild-type group, some genes look "NPM1-related" when they're really "secondary-AML-related". Beat AML marks a sample as not de novo if the patient had *any* earlier cancer, even an untreated one. The 1 sample with unknown status was also dropped.
- **No APL.** Acute promyelocytic leukemia (PML-RARA) is a biologically separate disease with its own treatment (ATRA and arsenic). All 18 APL cases were wild-type, so they would add a strong, unrelated signal to the wild-type side.
- **No KMT2A fusions in the main comparison.** KMT2A-rearranged AML depends on menin too, and it switches on the same HOXA/MEIS1 genes as NPM1-mutated AML. In the wild-type group, these cases would hide the very signal we want to find. They aren't thrown away: `cohort.csv` keeps them with `main_cohort = FALSE` and `group = "KMT2A_r"`, so later we can plot NPM1-mutated, KMT2A-rearranged and other AML side by side.

What the KMT2A flag means:
- `KMT2A_rearranged` comes from `consensusAMLFusions`, which Beat AML built by manually reviewing clinical cytogenetics plus RNA-seq fusion calls. So it means a **fusion** (a chromosome translocation): `MLLT3-KMT2A` is t(9;11), and `KMT2A_re` is a KMT2A rearrangement whose partner isn't named. It is **not** a KMT2A partial tandem duplication (PTD).
- KMT2A-PTD only shows up in free-text lab reports (as "MLL (PTD)" in `variantSummary`). It isn't tested consistently, so I didn't filter on it. 8 wild-type samples in the main cohort mention it.
- 2 of the 24 KMT2A-fusion cases also carry an NPM1 mutation, both t(9;11). That combination is rare. They sit in the `KMT2A_r` group, not `NPM1_mut`.

**Open questions for the DESeq2 step**
- Design formula: `~ specimenType + NPM1` at minimum. Should sex, age or sequencing cohort (wave) be added? Bone marrow is 67% of mutated samples but 58% of wild-type ones in the main cohort.
- Should the 8 wild-type samples with KMT2A-PTD in their notes stay in the comparison?

## Session 2 (2026-10-26): QC of the counts (`scripts/03_qc.R`)

**What we did**
- Built a DESeq2 dataset for the 277 main-cohort samples. The script pulls count columns in cohort order and stops with an error if `colnames(counts)` and the cohort sample IDs aren't identical. It also stops if any count is negative or not a whole number.
- Stored the planned design `~ wave + specimen_type + NPM1_status` (wt as reference) but didn't fit it. All QC is "blind" to the design.
- Library sizes, VST + PCA, a sex check, and the HOXA9 / MEIS1 / CD34 sanity check. Figures in `figures/03_*.png`, tables in `results/qc_*.csv`.

**Key numbers**
- Low-count filter: keep a gene if it has at least 10 reads in at least 100 samples (100 = size of the smaller group, NPM1-mutated). 63,677 genes in, **19,406 kept** (13,694 protein coding). All positive-control genes pass.
- Library size: median 40.5 M reads, range 20.0 to 74.9 M. **No outliers** (rule: more than 3 MADs from the median on log10 scale). Waves 3+4 run a bit deeper than Waves 1+2, which size factors handle.
- PCA (top 500 variable genes): PC1 19.7%, PC2 13.0%, PC3 7.8%, PC4 6.0%. No sample more than 4 SD out on PC1 or PC2.
  - R squared with NPM1 status: PC1 0.10, **PC2 0.43**. Specimen type and wave: under 0.05 on every PC. Sex: PC2 0.25, **PC4 0.55**.
- Sex check: 276 of 277 agree. **1 mismatch: BA2294R** (patient 2499, t(8;21) AML), recorded female but XIST is off and RPS4Y1 is fully on. That looks male. 5 recorded males have partly reduced RPS4Y1, which fits loss of chromosome Y in the leukemia cells (common in AML, especially t(8;21)), so they are not flagged.
- Sanity genes, median VST (roughly log2), mutated minus wild-type: **HOXA9 +2.7, MEIS1 +2.2, CD34 -7.3**. All three go the expected way, with very small p values.

**What I should understand**
- *Why filter low counts?* Genes with almost no reads can't show a real difference and they add to the multiple-testing burden. Tying the threshold to the smaller group size means a gene that's on only in NPM1-mutated cases still survives.
- *VST* puts counts on a log2-like scale where the noise is roughly the same for low and high genes. PCA on raw counts would be dominated by a handful of very highly expressed genes.
- *Reading the PCA:* NPM1-mutated samples sit together at the top of PC2. Wave and specimen type don't form their own clusters, which is good news: no big batch effect.
- *Sex is a confounder here.* 64% of NPM1-mutated patients are female vs 41% of wild-type. NPM1-mutated AML is known to be more common in women. Without sex in the model, X and Y genes (XIST, RPS4Y1, KDM5D, ...) will show up as "NPM1 genes" even though they are just about sex.

**Open questions (need your decision before Session 3, DESeq2)**
1. **Add sex to the design?** My suggestion: `~ wave + specimen_type + sex + NPM1_status`. Sex explains a large share of PC2 and PC4 and is unbalanced between groups.
2. **BA2294R:** drop it, keep it, or keep it but use the expression-based sex if sex goes in the design? I'd lean towards dropping it, because a sex mismatch can mean a sample mix-up, and then its NPM1 call could be wrong too.
3. **Wave "Both" level** has only 6 samples (3 wt, 3 mut). It works as a factor level, but we could ask whether those should be merged with another wave.
4. **Leukapheresis:** for the design I grouped the 10 leukapheresis samples with peripheral blood (`specimen_type = Blood`), since both are blood. The PCA plot still shows all three types separately.

**Deviations**
- Specimen type in the design is two levels (BM vs Blood), with leukapheresis counted as blood. CLAUDE.md just says "specimen_type". Reason: leukapheresis is blood, and 10 samples is too few for its own level.
- Wave uses the clinical `cohort` column as is, three levels (Waves1+2, Waves3+4, Both).
- I picked the low-count rule (10 reads in 100 samples) myself because the task asked me to choose and explain one. It's easy to change at the top of section 2 in the script.
- `dds` and `vsd` are saved as .rds files in `data/` (gitignored), not committed. Re-run `scripts/03_qc.R` to rebuild them (about 2 minutes).

**Decisions after the Session 2 QC (approved before Session 3)**
- Design: `~ wave + specimen_type + sex + NPM1_status`, wild-type as reference. Wave keeps three levels; leukapheresis counts as Blood.
- BA2294R is dropped. Main cohort is now **276** (100 mutated, 176 wild-type).
- Worth remembering: **BA3206R** (recorded female, NPM1 wild-type) has XIST about 13.5 but also partial RPS4Y1, about 10 on the VST scale (1,121 normalized reads; every other female is under 20). XIST says female, so it isn't a mismatch and it stays in. Possible explanations: some male cells in the sample (for example after a past transplant or transfusion, or a mixed sample), or a sex-chromosome abnormality. It turns out to matter for the Y genes in Session 3, see below.

## Session 3 (2026-10-26): differential expression (`scripts/04_deseq2.R`)

**What we did, step by step**
1. **Dropped BA2294R in `scripts/02_cohort.R`** as a new step 9, so `cohort.csv` is still the single place that says who is in the main cohort. The row stays in the file with `main_cohort = FALSE`, `group = "QC_excluded"` and a `qc_exclusion` reason. Nothing else in `cohort.csv` changed (checked with `all.equal`).
2. **Fitted DESeq2** with `~ wave + specimen_type + sex + NPM1_status` on the 276 samples, same low-count filter as Session 2 (10 reads in 100 samples, 19,398 genes kept). DESeq2 estimates sequencing depth per sample, a noise level (dispersion) per gene, then fits one negative binomial model per gene. The NPM1 coefficient is "mutated vs wild-type, holding wave, specimen type and sex fixed".
3. **Shrunk the fold changes with apeglm.** Raw fold changes for low-count, noisy genes can be huge just by chance. apeglm pulls those towards 0 and leaves well-measured genes almost unchanged. The p-values and the Wald statistic still come from the unshrunken fit; only the log2FC column is shrunken.
4. **Saved everything** to `results/deseq2_npm1.csv`, sorted by the absolute Wald statistic (same order as the p-value, but no ties when p rounds to 0). Extra columns: biotype, the unshrunken log2FC, rank, and up / down / ns.
5. **Figures:** `figures/04_volcano.png`, `figures/04_ma_plot.png`, `figures/04_heatmap_top50.png`.
6. **Positive-control and sex-gene checks**, then a **FLT3-ITD sensitivity run**.

**Key numbers**
- 6,713 genes at padj < 0.05. With padj < 0.05 **and** |log2FC| > 1: **1,019 genes, 307 up and 712 down** in NPM1-mutated.
- Top 10 by significance: NEK10 (up), TRH, TSPAN7, APP, SDK2, DUSP27, BAALC (down), FTO (up), CD34, LINC00865 (down). Of the top 50, 11 are up and 38 down (1 just misses the fold-change cut).
- **Positive controls all pass**, every one significant in the expected direction:

| Gene | log2FC (shrunken) | padj |
|---|---|---|
| HOXA9 | +1.60 | 5.3e-08 |
| HOXA10 | +1.51 | 8.9e-09 |
| HOXB2 to HOXB9 | +1.35 to +3.10 | 1.3e-05 to 2.5e-19 |
| MEIS1 | +1.60 | 6.8e-12 |
| PBX3 | +1.91 | 1.0e-42 (rank 16) |
| CD34 | -4.00 | 2.8e-50 (rank 9) |

  HOXB1 and HOXB13 didn't pass the low-count filter (barely expressed in blood cells, as expected).
- **Sex genes are not top hits.** XIST: log2FC -0.03, padj 0.88, rank 17,885 of 19,398. No sex gene in the top 50. But RPS4Y1 (log2FC -1.19, rank 1,517) and KDM5D (-1.04, rank 1,363) do pass the 1,019-gene cut-off, see the next section.
- **FLT3-ITD sensitivity:** **42 of the top 50 stay in the top 50**, and 49 of 50 stay significant. 866 genes are significant in both models (1,019 main, 938 with FLT3-ITD). Shrunken fold changes correlate at 0.98 across all genes. Genes that leave the top 50: POU4F1, CLIP3, HPGDS, AC096677.1, WDR86, KLRG2, SCG2, CD1C.

**What I should understand**
- *Why NPM1-mutated AML looks like this.* The "up" side is the HOX program (HOXA, HOXB, MEIS1, PBX3) that NPM1-mutant protein keeps switched on, with menin and KMT2A at those genes. That's exactly what menin inhibitors are meant to switch off. The "down" side is stem and progenitor genes (CD34, BAALC, MN1, SPARC): NPM1-mutated AML is usually CD34-negative. So more genes go down than up.
- *Reading the volcano plot:* x = how big the change is, y = how sure we are. With 276 samples, small changes become very significant, which is why we also ask for |log2FC| > 1 (a 2-fold change).
- *The heatmap* clusters samples using only the top 50 genes, and NPM1-mutated samples (orange bar) fall almost entirely into one branch. FLT3-ITD and sex don't line up with the branches.
- *Why RPS4Y1 still shows up as "down".* With sex in the model, DESeq2 fits **one** NPM1 effect for both sexes. For a Y gene, females have almost no reads, so any female with some reads moves the estimate a lot on a log scale. In males alone, RPS4Y1 barely differs (log2 ratio of medians -0.08). The "down" call comes from females: the wild-type group includes BA3206R with 1,121 reads, while mutated females average about 1. So this is an artefact of one sample, not NPM1 biology. KDM5D is the same story with a smaller push.
- *FLT3-ITD sensitivity:* FLT3-ITD is in 41% of mutated and 19% of wild-type cases here, so it could leak into the NPM1 result. 42 of 50 staying, and a 0.98 correlation, says the NPM1 signal mostly stands on its own.

**Open questions**
1. RPS4Y1 and KDM5D in the significant list are an artefact (see above). Options: leave them and note it; drop Y-chromosome genes (and XIST) from the results before enrichment; or drop BA3206R. My lean is to remove chrY genes plus XIST before gene-set enrichment, since a sex-adjusted model still can't handle near-zero counts in one sex well. Your call.
2. Next step: gene-set enrichment (fgsea with the Wald statistic as the ranking), checking that VERHAAK_AML_WITH_NPM1_MUTATED_UP is enriched, then the three-group HOXA9 / MEIS1 plot with KMT2A-rearranged cases.
3. NEK10 and FTO are the top "up" genes. Worth a quick literature look: are they known NPM1 targets, or something specific to this cohort?

**Deviations**
- BA2294R is removed in `02_cohort.R` (new step 9) rather than only inside `04_deseq2.R`, so `cohort.csv` stays the one source of truth. The Session 2 QC outputs (`results/qc_*.csv`, `figures/03_*.png`) were **not** re-run and still show 277 samples, which is right: they're the evidence for dropping it. Re-running `03_qc.R` now would use 276.
- `04_deseq2.R` rebuilds the dataset from the counts instead of loading `data/dds_filtered.rds` from Session 2, because that object had 277 samples and the old design.
- Wave "Both" has **5** samples in the main cohort (3 mutated, 2 wild-type), not 6 as the Session 2 notes said. BA2294R was in Waves1+2, so this didn't change.
- Extra outputs not asked for: `results/deseq2_npm1_summary.csv`, `results/deseq2_positive_controls.csv`, `results/deseq2_sex_genes.csv`, `results/deseq2_sensitivity_flt3_top50.csv` and `_summary.csv`. The sex-gene check also looks at six other Y genes (KDM5D, DDX3Y, UTY, EIF1AY, ZFY, USP9Y) as a wider net.
- The heatmap uses `vst(blind = FALSE)`, the usual choice after fitting; Session 2 QC used `blind = TRUE`.
- "Top 50" / "10 most significant" = ranked by absolute Wald statistic (same order as p-value, without ties at p = 0). The volcano plot floors padj at 1e-300 so nothing is lost off the top.

## Session 4 (2026-10-26): gene-set enrichment (`scripts/05_enrichment.R`)

**What we did, step by step**
1. **Removed sex-chromosome genes from the ranked list.** The DESeq2 table has no chromosome column, so the script asks the Ensembl GRCh37 server (same genome version as the Beat AML counts) for every gene on chrY once and saves the list to `results/chrY_genes_grch37.csv`. Later runs read the file and don't need the internet. Only the male-specific part of Y goes; the pseudoautosomal genes (CD99, CRLF2, IL3RA, IL9R, ...) are on both X and Y and expressed in both sexes, so they stay. XIST goes too.
2. **Preranked GSEA with fgsea.** Every remaining gene is ranked by the DESeq2 Wald statistic (log2FC divided by its standard error), so the top of the list is "clearly up in NPM1-mutated" and the bottom is "clearly down". Gene sets: MSigDB Hallmark (50 sets) and GO Biological Process (7,538 sets), MSigDB version 2026.1.Hs via msigdbr. Sets with 15 to 500 of our genes are tested. Genes are matched by Ensembl ID, which matches more genes than symbols do (our symbols date from 2014). Seed 2026.
3. **Positive controls:** VERHAAK_AML_WITH_NPM1_MUTATED_UP and _DN, each with an enrichment plot. The script stops with an error if either goes the wrong way.
4. **Dot plots** of the top 15 up and top 15 down pathways by NES, one for Hallmark and one for GO BP.
5. **Three-group plot** of HOXA9 and MEIS1 (VST) for NPM1-mutated, KMT2A-rearranged and other AML.
6. **NEK10 / FTO / USP44 / WDR86 check** inside the 100 NPM1-mutated samples. Report only, nothing filtered.

**Key numbers**
- **Sex-gene filter removed 26 of 19,398 genes** (25 male-specific chrY + XIST), leaving **19,372**. Only 2 of them were significant in Session 3: RPS4Y1 and KDM5D, the artefacts we expected. 25 PAR genes kept. Full list in `results/enrichment_removed_sex_genes.csv`.
- **Positive controls pass, very strongly:**

| Gene set | Genes | NES | FDR |
|---|---|---|---|
| VERHAAK_AML_WITH_NPM1_MUTATED_UP | 174 | +3.31 | 2.4e-36 |
| VERHAAK_AML_WITH_NPM1_MUTATED_DN | 237 | -3.76 | 1.4e-96 |

- **Hallmark:** 49 sets tested, **23 at FDR < 0.05, all 23 down** in NPM1-mutated. In fact all 49 have a negative NES. Strongest: E2F targets (NES -2.48), G2M checkpoint (-2.20), apical junction, interferon alpha and gamma response, heme metabolism, mitotic spindle, allograft rejection.
- **GO BP:** 3,540 sets tested, **468 at FDR < 0.05: 43 up, 425 down.**
  - Up: embryonic skeletal system morphogenesis (NES +2.57) and anterior/posterior pattern specification (+2.04). Their leading edges are HOXA2 to HOXA11, HOXB2 to HOXB7 and PBX3: **this is the HOX program showing up in GO's language.** A group of cilium terms (cilium organization, intraciliary transport) is also up.
  - Down: MHC class II antigen presentation (HLA-DRA, HLA-DRB1, HLA-DQ/DP, CD74), antigen receptor signalling, cell-cycle terms.
- **Three-group plot** (median VST, roughly log2):

| | NPM1-mutated (n=100) | KMT2A-r (n=24) | Other AML (n=176) |
|---|---|---|---|
| HOXA9 | 12.2 | 12.3 | 9.5 |
| MEIS1 | 12.2 | 12.1 | 10.1 |

  NPM1-mutated and KMT2A-r are each about 2 to 2.8 log2 units above other AML (Wilcoxon p < 1e-8). NPM1-mutated vs KMT2A-r: no difference (p = 0.42 and 0.40).
- **NEK10 / FTO / USP44 / WDR86 within NPM1-mutated:**
  - NEK10, FTO and USP44 rise and fall together (Spearman 0.79 to 0.83). WDR86 barely follows them (0.28 to 0.32). In wild-type samples the four are hardly correlated at all (-0.30 to 0.27), so the co-regulation is NPM1-mutated specific.
  - The pattern looks like an on/off switch: about 40 samples high, about 60 low (k-means split 39/61; bimodality coefficient 0.70, where above 0.555 hints at two groups).
  - **WDR86 is the FLT3-ITD gene**: median VST 8.6 with FLT3-ITD vs 4.8 without (p = 1.6e-08). **The NEK10 / FTO / USP44 core is not explained by FLT3-ITD** (core score p = 0.08; FTO p = 0.15, USP44 p = 0.14, NEK10 p = 0.03).
  - Nothing else in `cohort.csv` explains the split: sex p = 0.90, specimen type 0.18, centre 0.80, age 0.21. Wave (p = 0.04) and ELN2017 (p = 0.05) are borderline. That's from seven tests, and ELN2017 "Intermediate" in NPM1-mutated cases mostly means FLT3-ITD with a high allelic ratio, so it's the WDR86/FLT3 link showing through again.
  - Bottom line: there does seem to be a NEK10/FTO/USP44-high subgroup of NPM1-mutated AML (around 40%), and no clinical variable we have lines up with it.

**How to read NES and FDR**
- *Enrichment score (ES).* GSEA walks down the ranked list from most-up to most-down. Each time it meets a gene in the set, a running score goes up (more for genes with a bigger Wald statistic); each time it meets a gene not in the set, it goes down a bit. ES is the furthest the walk gets from zero. In the Verhaak UP plot, the green line shoots up within the first ~1,000 genes: most of the set sits near the top of our list.
- *NES (normalized enrichment score).* ES depends on the set's size, so fgsea divides it by the average ES of random gene sets of the same size. That puts all sets on one scale. **Sign = direction**: positive means the set's genes sit towards the "higher in NPM1-mutated" end, negative towards the "lower" end. **Size = how strongly**: around 1 is what random sets do; above about 1.5 (or below -1.5) is a clear shift; Verhaak's 3.3 and -3.8 are extreme.
- *p and FDR (padj).* The p-value asks how often a random set of that size would score at least this far out. FDR is the p-value adjusted for testing many sets (Benjamini-Hochberg), done separately within Hallmark and within GO BP. FDR < 0.05 means that among all sets we call significant, we expect under 5% to be false.
- *What GSEA does not tell you.* A significant set doesn't mean every gene in it changes. Look at the **leading edge** (the genes before the peak of the walk; the `leadingEdge` column in the tables). That's how we saw the "skeletal morphogenesis" hit is really just HOX genes. GO terms also overlap heavily, so 468 hits are maybe a few dozen real themes.

**What I should understand**
- *The positive controls pass with huge margins.* Verhaak et al. built their sets from an independent cohort on microarrays 20 years ago, and our RNA-seq ranking reproduces them. That's the strongest sign so far that the pipeline is working end to end.
- *Why Hallmark is all "down".* Partly biology: NPM1-mutated AML tends to be CD34-negative and HLA-DR-low, and both stem/progenitor and MHC class II genes fall here. But it's also a property of the gene sets. Hallmark genes as a group lean down in our ranking (median Wald statistic -0.55 vs about 0 for all genes), so the random-set baseline is centred near zero while almost every Hallmark set sits below it. Hallmark has no HOX set, so the main "up" story doesn't have a home there. GO BP and the Verhaak sets carry the up side.
- *Lower E2F / G2M (cell cycle) in NPM1-mutated* means a smaller share of cycling cells in the sample, on average. It doesn't mean NPM1-mutated AML is less aggressive. Bulk RNA-seq mixes in non-leukaemic cells, and CD34+ progenitors cycle a lot.
- *The three-group plot is the menin story in one picture.* NPM1-mutated and KMT2A-rearranged AML are different mutations, but both keep menin and KMT2A sitting on HOXA9 and MEIS1, and the two groups end up at the same high level. That shared dependency is why menin inhibitors (revumenib, ziftomenib) work in both. Other AML is spread out: some cases are also HOXA9-high without either lesion, which is worth remembering.
- *The two triangles* in the KMT2A-r box are the two cases with both a KMT2A fusion and an NPM1 mutation; both sit in the high range.

**Open questions**
1. **What is the NEK10/FTO/USP44-high subgroup?** Things we haven't checked: other mutations from the WES file (DNMT3A, IDH1/2, TET2, cohesin genes), NPM1 variant allele frequency (how much of the sample is leukaemia), and drug response in the Beat AML drug AUC data, including menin inhibitors if any were tested. Do you want this as a Session 5 step?
2. **GO BP is redundant.** Should we collapse overlapping terms (fgsea's `collapsePathways`, or clusterProfiler's `simplify`) for a cleaner portfolio figure?
3. **Cilium terms up** is unexpected for blood cells. Possibly genes that share HOX-linked regulation, or IFT/BBS genes with roles outside cilia. Worth a short literature look before calling it biology.
4. Next for menin biology: test published menin-inhibitor response signatures (genes that drop after revumenib or VTP50469 treatment) against our ranking. They aren't in MSigDB, so the gene lists would have to come from papers.

**Deviations**
- *"chrY genes" = male-specific region only.* The 25 pseudoautosomal genes stay, because they exist on both X and Y and aren't sex-specific. If we'd removed them as well, 50 genes would go instead of 26. CRLF2 and IL9R (PAR genes, both significant) are the ones that would matter.
- *chrY list from the Ensembl GRCh37 REST server*, saved to `results/chrY_genes_grch37.csv`. CLAUDE.md doesn't say where to get chromosome positions; `org.Hs.eg.db` only mapped 15,524 of our 19,398 IDs.
- *Gene sets matched by Ensembl ID*, not symbol (83% of Hallmark genes matched vs 81% by symbol, and no duplicate symbols to resolve).
- *Dot plots are not pre-filtered on FDR.* Hallmark has no set with NES > 0 at all, so an FDR filter would have left the "up" half empty without saying why. Filled dots are FDR < 0.05, open dots are not, and the Hallmark plot says no set has NES > 0. Every dot shown is in fact FDR < 0.05.
- *GSEA FDR corrected within each collection* (Hallmark, GO BP, Verhaak) rather than across all of them together.
- *Three-group VST* is a fresh blind VST on the 300 samples (276 main + 24 KMT2A-r), same low-count rule as before, not the Session 3 VST (which had only the 276).
- *Extra outputs not asked for:* `results/gsea_summary.csv`, `results/three_group_summary.csv`, `results/three_group_tests.csv`, `results/block_nek10_fto_*.csv` (scores, associations, per-gene FLT3-ITD test), and a per-gene FLT3-ITD test plus a three-gene core score, added after the plot showed WDR86 behaving differently.
- *`data/` was re-downloaded* with `scripts/01_download.R` (new container); nothing in it is committed.

## Session 5 (2026-10-26): step 1, what is the NEK10/FTO/USP44-high group? (`scripts/06_subgroup.R`)

Report only. Nothing filtered, DESeq2 model untouched. The high/low split is the one from Session 4 (39 high, 61 low), read from `results/block_nek10_fto_scores.csv`.

**What we did, step by step**
1. **Co-mutations.** Pulled DNMT3A, TET2, IDH1, IDH2, FLT3-TKD (D835/I836), NRAS, KRAS, PTPN11 and cohesin genes (SMC1A, SMC3, RAD21, STAG2) from the Beat AML exome calls; FLT3-ITD comes from the clinical table, since exomes can't call ITDs. 97 of the 100 NPM1-mutated samples have exome data; the other 3 are NA, not "wild-type". Fisher's test high vs low, BH-corrected across the 10 features.
2. **The triple combination** from Arza-Apalategi et al.: counted samples with NPM1 + FLT3-ITD + (TET2 or IDH2).
3. **Primitive vs committed** (Mer et al. 2021). Primitive score = mean z-score of CDH2, GPR12, MDFI, ZNF521, PLXNB1, HHIP; committed score = mean z-score of CD163, C1QA, CD14, MARCO, MSR1; both within the 100 NPM1-mutated samples. Same blind VST as Session 4 (all 11 markers pass the low-count filter anyway).
4. **What sits inside FTO in our annotation.** Asked the Ensembl GRCh37 server which genes overlap FTO, saved to `results/fto_locus_genes_grch37.csv`.

**Key numbers**
- **Co-mutations (high vs low, % of samples with exome data):**

| | Low (n=60) | High (n=37) | Fisher p | BH padj |
|---|---|---|---|---|
| FLT3-ITD (n=61 / 39) | 34% | 51% | 0.10 | 0.15 |
| TET2 | 12% | 32% | 0.018 | 0.044 |
| IDH2 | 15% | 35% | 0.027 | 0.053 |
| IDH1 | 12% | 14% | 0.76 | 0.85 |
| DNMT3A | 57% | 27% | 0.006 | 0.021 |
| PTPN11 | 25% | 0% | 0.0004 | 0.004 |
| NRAS | 20% | 0% | 0.003 | 0.015 |
| FLT3-TKD | 12% | 0% | 0.04 | 0.07 |
| cohesin | 17% | 5% | 0.12 | 0.15 |

- **NPM1 + FLT3-ITD + (TET2 or IDH2): 15 of 97** samples with exome data. **10 of 37 high (27%) vs 5 of 60 low (8%)**, Fisher p = 0.02. Of the 15: 5 with TET2, 10 with IDH2. NPM1 + (TET2 or IDH2) alone: 25 of 37 high vs 16 of 60 low (p = 1e-4).
- **Primitive vs committed lines up almost perfectly.** All 6 primitive markers are higher in the high group (by 3 to 9 VST units, every BH padj < 1e-7) and all 5 committed markers lower (by 3 to 4.6 units, padj < 1e-4). Primitive score vs the NEK10/FTO/USP44 core score: Spearman 0.91. A two-cluster split of primitive-minus-committed gives 35 of 39 high samples "primitive-like" and 55 of 61 low "committed-like" (Fisher p = 2e-16).
- **FTO locus:** in our annotation (Ensembl 75) the genes inside FTO are FTO itself, three antisense RNAs (RP11-357N13.1/2/3), FTO-IT1 and a pseudogene. None is called IFEX9. Only FTO-IT1 has enough reads to test, and it barely tracks FTO (Spearman 0.31).
- NPM1 variant allele frequency (exome): median 0.31 high vs 0.28 low (p = 0.025). Small difference; the high group isn't explained by lower leukaemia content.

**What I should understand**
- **This group isn't new. It matches two published NPM1 subgroups.**
  - *Arza-Apalategi et al., Leukemia 2023* found that "high FTO" in about a third of NPM1-mutated AML is really a long non-coding RNA called IFEX9 that sits inside the FTO gene. They linked it to FLT3-ITD, TET2, IDH2 and an immature profile. Our group is 39% of NPM1-mutated cases, is enriched for TET2 and IDH2, leans towards FLT3-ITD (51% vs 34%, not significant on its own), and holds two-thirds of the NPM1 + FLT3-ITD + TET2/IDH2 cases. That's the same picture.
  - *Mer et al., Nature Communications 2021* split NPM1-mutated AML into "primitive" (stem cell signature) and "committed" subtypes. Our high group is their primitive subtype, almost one to one.
  - Read together: the immature profile the Leukemia paper describes and the primitive subtype of the Nature Communications paper look like the same biology, and our NEK10/FTO/USP44 genes are markers of it in Beat AML.
- **Our "FTO up" may really be IFEX9.** Gene-level counts add up every read that lands in a gene's exons. IFEX9 doesn't have its own gene ID in our annotation (Ensembl 75), so any of its reads that overlap FTO exons get counted as FTO. With gene-level counts we can't tell FTO from IFEX9. Telling them apart would need transcript-level quantification (e.g. salmon against an annotation that includes IFEX9) or the raw reads, and Beat AML only shares counts openly. So "FTO is up in NPM1-mutated AML" in our DESeq2 table should be read as "the FTO locus is up", most likely driven by this subgroup.
- **The mutation pattern makes sense next to the primitive/committed idea.** The committed (low) group carries all the RAS-pathway mutations (NRAS, PTPN11) and the FLT3-TKD cases and more DNMT3A; the primitive (high) group carries TET2 and IDH2. These are associations from small numbers (37 vs 60), so they're a hint, not a finding.
- **Why the overlap with Mer et al. is so strong:** both scores come from the same RNA-seq, so some of the agreement is just "immature samples express immature genes". What makes it convincing is that the marker genes were picked by a different group in a different cohort, and they split our samples the same way.

**Open questions**
1. Drug response by subgroup (sorafenib, sunitinib, quizartinib, any menin inhibitor in the Beat AML drug AUC file). Mer et al. found the subtypes respond differently to kinase inhibitors. *Decision: planned for a later session, not now.*

### Session 5, sensitivity DESeq2 with the two NPM1 subgroups (`scripts/06b_deseq2_subgroups.R`)

**What we did.** An extra model next to the main one (which doesn't change). NPM1-mutated is split into the Session 4 groups, so `group` has three levels: wild-type (reference, n = 176), NPM1-high (primitive-like, n = 39) and NPM1-low (committed-like, n = 61). Design `~ wave + specimen_type + sex + group`, same low-count filter, so the 19,398 genes match the main model one to one. Each subgroup is compared with wild-type, with apeglm-shrunken fold changes.

**Key numbers**
- **(a) The positive controls hold in both subgroups.** All are padj < 1e-4 in the expected direction:

| Gene | NPM1-high vs wt | NPM1-low vs wt | Main model |
|---|---|---|---|
| HOXA9 | +1.79 | +1.37 | +1.60 |
| HOXA10 | +1.59 | +1.38 | +1.51 |
| MEIS1 | +1.98 | +1.23 | +1.60 |
| PBX3 | +2.06 | +1.80 | +1.91 |
| CD34 | -5.45 | -3.55 | -4.00 |

- **(b) The scatter** (`figures/06_subgroup_shared_vs_specific.png`): the HOXA and HOXB genes sit near the diagonal, so they go up about as much in both subgroups. NEK10, USP44 and FTO sit straight up the y-axis: up only in the high group, close to zero in the low group.
- **(c) Of the 1,019 main-model genes:**
  - *By fold change* (shared if neither subgroup's change is more than 2x the other's): **513 shared, 388 mostly high, 118 mostly low**, 0 going the wrong way in both.
  - *By significance* (padj < 0.05 in the main-model direction): 800 in both, 142 only in high, 70 only in low, 7 in neither.
  - The 142 "high only" genes are mostly up genes (116 of 142), even though the high group is smaller and has less power. That's the NEK10/FTO/USP44 module.

**What I should understand**
- *The core NPM1 signature is shared.* HOX/MEIS1/PBX3 up and CD34 down hold in both subgroups, so the menin-dependent HOX program is a feature of NPM1-mutated AML as a whole, not of one subgroup. That's what you'd expect if menin inhibitors work across NPM1-mutated AML.
- *About half the main-model list is shared and over a third leans to the primitive-like group.* Some of the "NPM1 genes" in our main table are really "primitive-subgroup genes" diluted across all 100 NPM1-mutated samples. NEK10 and FTO, our top two up genes, are the clearest examples: they're not NPM1-wide at all.
- *Two views of "shared" give different counts* because significance depends on group size (61 vs 39) and fold change doesn't. The fold-change view is fairer when the groups are different sizes; the significance view is shown so you can see the cut doesn't drive the story.
- *CD34 is lower in the primitive-like group than in the committed-like one* (-5.5 vs -3.6). Odd at first sight: "primitive" sounds like it should be CD34-high. But NPM1-mutated AML is typically CD34-negative, and Mer et al.'s primitive signature is about other stem-like genes (CDH2, ZNF521, HHIP...), not CD34. Worth checking against their paper before we write anything about it.

**Deviations**
- *Two rules for "shared vs driven by one"*, a fold-change ratio (2x) and a significance rule. You asked for the count without fixing a rule; both are in `results/deseq2_subgroups_shared_counts.csv`, and the figure uses the fold-change rule.
- *Extra outputs:* `results/deseq2_subgroups_controls.csv`, `results/deseq2_subgroups_shared_counts.csv`, `results/sessionInfo_06b_deseq2_subgroups.txt`.
- *Script numbered 06b* (first saved as 07, renamed later in the session because the next session uses 07), with the figure named `06_subgroup_shared_vs_specific.png` as you asked.
- *`scripts/run_all.R` added* (runs 01 to 06b in order, each in its own R process). Not test-run from a clean checkout, as agreed; a later session does that.

### Session 5, step 1 deviations
- *Extra mutations checked* beyond TET2/IDH2/FLT3-ITD: DNMT3A, IDH1, FLT3-TKD, NRAS, KRAS, PTPN11, cohesin, plus NPM1 VAF. These were on the Session 4 open-question list.
- *Mutation calls from the exome file only*, not the clinical `variantSummary` text. The exome sees NPM1 in only 81 of 97 samples (the clinical call is better for NPM1), so some TET2/IDH2 carriers may be missed too. The denominator for all mutation counts is the 97 with exome data.
- *Primitive/committed call* uses two-cluster k-means on primitive-minus-committed (seed 2026). Mer et al. used their own clustering on many more genes, so this is an approximation; the continuous scores and per-gene tests don't depend on it.
- *Marker genes forced through the low-count filter* in the VST; in practice all 11 pass anyway, so this changed nothing.
- *FTO-locus gene list* from the Ensembl GRCh37 REST server, saved to `results/fto_locus_genes_grch37.csv`.
- *`data/` re-downloaded* with `scripts/01_download.R` (new container).

### Session 5, rest of the session: rename, collapsed GO terms, README write-up

**What we did**
1. **Renamed** `scripts/07_deseq2_subgroups.R` to `scripts/06b_deseq2_subgroups.R` and its session info file to `results/sessionInfo_06b_deseq2_subgroups.txt`, because the next session uses 07. Updated every reference (run_all.R, CLAUDE.md, README.md, this file).
2. **Collapsed redundant GO BP terms** (new step 4b in `scripts/05_enrichment.R`). `fgsea::collapsePathways` takes the significant terms from most to least significant and asks, for each one, whether it's still enriched once you account for a more significant term it overlaps with. If not, it's folded into that "parent" term. New outputs: `results/gsea_gobp_collapsed.csv` (every FDR < 0.05 term, whether it's a main term, its parent and how many terms fold into it) and `figures/05_gsea_dotplot_gobp_collapsed.png`.
3. **Rewrote README.md as a short paper-style write-up.** Data, Methods, Results (eight figures, each with a one-paragraph caption) and How to reproduce are filled in. Summary, Background, Question and hypothesis, Interpretation, Limitations, Next steps and AI use are headings with a one-line note for you to write.
4. **Collected candidate limitations and next steps** from all sessions (list below).

**Key numbers**
- GO BP terms at FDR < 0.05: **468, down to 154 after collapsing** (18 up, 136 down).
- The collapsed "up" list still leads with the HOX terms (embryonic skeletal system morphogenesis, NES +2.57; anterior/posterior pattern specification) and the cilium group (intraciliary transport, protein localization to cilium, cilium organization). The "down" side is antigen presentation (MHC class II), antigen receptor signalling, cell adhesion and cell-cycle terms.
- Re-running `05_enrichment.R` gave identical GSEA tables (no CSV in `results/` changed), so the collapse step didn't disturb earlier results.

**What I should understand**
- *Collapsing doesn't change any result, only how many terms you have to read.* The 314 dropped terms are still significant; they just don't add anything beyond a parent term. The `parent` column in `results/gsea_gobp_collapsed.csv` shows where each one went.
- *154 terms is still a lot*, mostly because the "down" side covers many separate themes (immune, adhesion, cell cycle, ion transport). The dot plot shows the top 15 each way.
- *The cilium terms survive collapsing*, so they aren't just an echo of the HOX terms. Still an open question (Session 4, question 3).

**Candidate limitations (all sessions)**

*(Superseded by the updated list near the top of this file, Session 12. Kept here as it was in Session 5.)*

- Bulk RNA-seq mixes leukaemic and non-leukaemic cells; blast percentage and purity aren't in the model, so some "down" pathways (cell cycle, MHC class II, immune) may reflect cell mix, not gene regulation.
- One cohort only; apart from the Verhaak gene sets, nothing is validated in an independent dataset.
- Observational data: associations, not cause and effect.
- Cohort limited to de novo AML at diagnosis; results may not carry over to secondary, therapy-related or relapsed AML.
- NPM1 status is the clinical consensus call; the exome detects NPM1 in only 81 of 97 NPM1-mutated samples, so the exome can't fully cross-check it.
- KMT2A-PTD isn't tested consistently in Beat AML; 8 wild-type samples with PTD in their notes stay in the main cohort.
- Sex is unbalanced (64% female in NPM1-mutated vs 41% in wild-type); chrY genes and XIST had to be removed before enrichment, and one female sample (BA3206R) has partial Y expression.
- One sample dropped as a possible swap (BA2294R); others could exist that the sex check can't catch.
- Batch: the wave "Both" level has only 5 samples.
- Old gene annotation (Ensembl 75, GRCh37, 2014 symbols); only gene-level counts are openly available, so transcripts (FTO vs IFEX9) can't be separated.
- GSEA: gene sets overlap; Hallmark sets lean "down" as a group in our ranking; FDR is corrected within each collection, not across all of them.
- The NEK10/FTO/USP44 subgroup was found in the same data it's tested in; the k-means split and the bimodality (coefficient 0.70) are modest evidence of two clean groups.
- The primitive/committed call uses 11 marker genes, an approximation of Mer et al.'s method.
- Co-mutation tests rest on small numbers (37 vs 60 with exome data) and several features; the exome may miss subclonal mutations; FLT3-ITD comes from a clinical assay, not the exome.
- Thresholds are choices: padj < 0.05 with |log2FC| > 1, the low-count filter (10 reads in 100 samples), the 2x rule for "shared vs mostly one subgroup".
- Age, ELN risk and blast percentage aren't in the DESeq2 model.
- The menin link is inferred from HOXA9/MEIS1 expression; no menin inhibitor response data have been analysed yet.
- No survival or drug response analysis yet.
- `scripts/run_all.R` hasn't been run from a clean checkout.

**Candidate next steps (all sessions)**
- Drug response by subgroup: sorafenib, sunitinib, quizartinib and any menin inhibitor in the Beat AML drug AUC file (planned for a later session).
- Test published menin-inhibitor response signatures (genes that fall after revumenib or VTP50469) against our ranking; the gene lists have to come from papers.
- Clean run of `scripts/run_all.R` from a fresh checkout.
- Replicate the NEK10/FTO/USP44 and primitive/committed split in an independent cohort (for example TCGA LAML or Leucegene).
- Separate IFEX9 from FTO with transcript-level data (needs raw reads, or a dataset that has IFEX9 in its annotation).
- Survival by subgroup (Mer et al. reported a survival difference).
- Check why CD34 is lower in the primitive-like group than in the committed-like group, against Mer et al.
- Look into the cilium terms: leading-edge genes and a short literature search.
- Cell-type deconvolution to separate cell mix from gene regulation in the "down" pathways.
- Adjust for blast percentage or NPM1 VAF as a purity proxy.
- Identify the HOXA9-high "other AML" cases (KMT2A-PTD, NUP98 fusions, other lesions?).
- Polish figures for the portfolio.

**Deviations**
- *`05_enrichment.R` was re-run* to add the collapse step. All CSV tables came out identical. Two committed files changed as a side effect: `figures/05_three_group_hoxa9_meis1.png` (the jitter positions moved, because the new step uses the random number generator before the plot; the data points are the same) and `results/sessionInfo_05_enrichment.txt` (one extra package loaded, curl).
- *Collapse settings:* `collapsePathways` on the 468 FDR < 0.05 terms, default threshold (p < 0.05), seed 2026. The uncollapsed dot plot (`figures/05_gsea_dotplot_gobp.png`) is kept.
- *README extras not asked for:* a table of the data files used, a cohort paragraph in Data, a References section, and a line in the CC-BY-4.0 attribution saying the data are used unchanged apart from our filtering and that the Beat AML team doesn't endorse this project. The Verhaak UP caption also gives the DN result.
- *Fixed a wrong citation in a code comment:* `05_enrichment.R` said Verhaak et al. 2005 was in *Haematologica*; it's *Blood* 2005;106:3747-3754. All five references in README.md were checked against PubMed.
- *`data/` re-downloaded* with `scripts/01_download.R` at the start of this session (new container); nothing in it is committed.

## Session 6 (2026-10-27): how much of the NPM1 signal is cell maturity? (`scripts/07_cell_composition.R`)

**Headline (sensitivity model, + HSC-like + Monocyte-like):** all five core positive controls survive at 97 to 117% of their size (MEIS1 is partly circular, see below), 49 of the top 50 genes stay significant (32 stay in the top 50), and fold changes correlate at 0.89 with the main model. Cell maturity explains only a small part of the NPM1 signal. The all-six model is an upper bound, not a result.

**What we did, step by step**
1. **Added `beataml2_manuscript_vg_cts.xlsx` to `scripts/01_download.R`.** This file is a normal git file in the Beat AML repo, not a Git LFS file, so the LFS media URL gives a 404. Added `raw.githubusercontent.com` as a third fallback URL. All 7 files download and none is an LFS pointer.
2. **Read how the scores were made** (Bottomly et al. 2022, STAR Methods, "Cell-type Scores") and fetched the gene lists (van Galen et al. 2019, Table S3), saved as `results/van_galen_top30_genes.csv`.
3. **Compared the six scores** between NPM1-mutated and wild-type, and between NEK10/FTO/USP44-high and -low NPM1-mutated samples. Figure `figures/07_celltype_scores.png`.
4. **Sensitivity DESeq2 with cell-type scores** (approved scores: HSC-like + Monocyte-like; plus all six as an upper bound), all on the same 270 samples, with the main design refit on those 270 for a fair comparison. Figure `figures/07_celltype_adjusted_lfc.png`.

**What the scores are**
- van Galen et al. sequenced single cells from AML bone marrow and trained a classifier that labels each malignant cell as one of six types along the normal blood hierarchy: **HSC-like** (stem cell), **Progenitor-like**, **GMP-like** (granulocyte-monocyte progenitor), **Promono-like** (promonocyte), **Monocyte-like** and **cDC-like** (conventional dendritic cell). For each type they listed the top 30 marker genes.
- Bottomly et al. turned each 30-gene list into one number per bulk sample: centre and scale each gene, separately for bone marrow and for blood samples, then take the first principal component of the 30 genes (like a WGCNA eigengene), flipped so that higher = higher average expression of the markers. Waves 1+2 were scored first and Waves 3+4 were projected onto the same PCs.
- So a score means "how much does this sample look like cell type X, compared with other Beat AML samples of the same specimen type". It is **not** a percentage of cells, and scores sit around 0 (roughly -10 to +9).
- Signature genes worth knowing: **MEIS1 is one of the 30 HSC-like genes** (and so is KMT2A). The cDC-like list is mostly HLA class II genes (HLA-DRA, HLA-DRB1, HLA-DQ/DP). The GMP-like list contains **TRH (our rank 2 gene) and POU4F1 (rank 29)**. HOXA9, HOXA10, PBX3 and CD34 are not in any list.

**Key numbers**
- File: 560 samples x 6 scores, exactly the samples with `manuscript_rnaseq = "yes"` in the clinical file.
- **270 of 276 main-cohort samples have scores: 97 of 100 NPM1-mutated, 173 of 176 wild-type** (38 of 39 high, 59 of 61 low). The 6 without: 5 are the wave "Both" samples (Bottomly scored none of those) and BA2644R (patient 2280; Bottomly used that patient's blood sample BA2011R, we kept the bone marrow one).
- **NPM1-mutated vs wild-type** (Glass's delta = mean difference in wild-type SDs; BH across six):

| Score | Median wt | Median mut | Glass d | padj |
|---|---|---|---|---|
| HSC-like | 0.36 | -0.69 | -0.75 | 4e-07 |
| Progenitor-like | 0.35 | 1.42 | +0.06 | 0.13 |
| GMP-like | 0.19 | -0.53 | -0.24 | 0.017 |
| Promono-like | -0.23 | 1.33 | +0.54 | 7e-05 |
| Monocyte-like | 1.17 | 0.45 | -0.02 | 0.70 |
| cDC-like | 0.88 | -1.60 | -0.87 | 1e-05 |

- **NPM1-high vs NPM1-low:** high has more Progenitor-like (d +0.66, padj 0.004) and much less Monocyte-like (d -1.22, padj 8e-07) and cDC-like (d -1.84, padj 2e-10); Promono-like lower (padj 0.015). HSC-like and GMP-like don't differ.
- The six scores are correlated (Progenitor vs Monocyte -0.80; GMP vs Promono +0.62); one PC explains 52% of their variance.
- **The six scores together predict NPM1 status with AUC 0.93** (logistic regression, in-sample). One at a time: 0.51 to 0.70. HSC-like + Monocyte-like: 0.75. GMP-like + Promono-like: 0.80.

**The sensitivity DESeq2 (steps 3 and 4)**

Three fits, all on the same 270 samples and the same 19,398 genes. Wave has two levels here because no wave "Both" sample has scores. Scores scaled to SD 1.
- `main_270`: the main design, `~ wave + specimen_type + sex + NPM1_status`. Shows what changes just from losing 6 samples (almost nothing: fold changes correlate 0.999 with the main model, 1,017 vs 1,019 significant genes).
- **`two_score`, the sensitivity model:** `~ wave + specimen_type + sex + HSC_like + Monocyte_like + NPM1_status`.
- `all_six`: all six scores. **This is an upper bound, not a result.** The six scores predict NPM1 status with AUC 0.93, so this model regresses out a lot of NPM1 biology along with cell maturity. It tells us the most that "cell type" could possibly explain, nothing more.

**Key numbers, sensitivity model (HSC-like + Monocyte-like)**
- **All five core positive controls survive** (padj < 0.05, expected direction), with almost no change in size. % = adjusted log2FC as a share of the log2FC from the main design on the same 270.

| Gene | Main (276) | Main design, 270 | **Two-score model** | % kept | Partly circular? |
|---|---|---|---|---|---|
| HOXA9 | +1.60 | +1.57 | **+1.66** (padj 3e-07) | 105% | no |
| HOXA10 | +1.51 | +1.47 | **+1.46** (5e-07) | 99% | no |
| MEIS1 | +1.60 | +1.62 | **+1.89** (6e-14) | 117% | **yes, MEIS1 is an HSC-like signature gene** |
| PBX3 | +1.91 | +1.90 | **+1.84** (2e-32) | 97% | no |
| CD34 | -4.00 | -4.02 | **-3.91** (2e-45) | 97% | no |

  All 8 HOXB genes that pass the low-count filter also survive. Of all the positive controls (HOXA9, HOXA10, HOXB cluster, MEIS1, PBX3, CD34), **MEIS1 is the only one inside a van Galen signature**, so it's the only one flagged as partly circular.
- **Top 50:** 49 of the main-model top 50 are still significant (padj < 0.05 and |log2FC| > 1), and all 50 go the same direction. The one that isn't, PHKA2, wasn't significant in the main model either (it just misses the fold-change cut). **32 of 50 stay in the top 50**; the rest move down the ranking but stay significant. Biggest movers: CLIP3 (rank 35 to 1,644), FGD5, CLEC9A, LRP6.
- **Fold changes correlate at 0.89** with the main model (Pearson; Spearman 0.82), and across the 1,019 main-model genes the adjusted fold change is on average **0.85x** the main-design one (slope through zero).
- 952 genes significant (285 up, 667 down), 703 shared with the main model's 1,019. Of the 316 that drop out, 252 still have padj < 0.05 but fall just below the 2-fold cut, so most aren't lost, just a bit smaller.
- NEK10 shrinks from +5.1 to +3.8 and FTO from +2.5 to +1.9; USP44 doesn't change (+3.9 to +3.8). All stay highly significant.

**Upper bound only (all six scores), not a result**
- The five core controls still all survive, but shrink: HOXA9 to 58% of its main-design size, HOXA10 52%, PBX3 82%, **CD34 70%** (-4.02 to -2.80). MEIS1 stays at 100% (partly circular: it's in the HSC-like score). TRH and POU4F1 are partly circular here too (both GMP-like genes).
- 44 of 50 top genes still significant (lost: FTO, MAN1A1, CLIP3, PHKA2, SCG2, CD1C); 21 of 50 stay in the top 50. Fold-change correlation 0.71, average fold change 0.54x. 677 significant genes.
- Read this as: even if we let cell type take everything it possibly could, including real NPM1 biology, the HOX/MEIS1/PBX3-up and CD34-down core is still there.

**What I should understand**
- *Bottom line: cell maturity explains only a small part of the NPM1 signal.* Adjusting for where a sample sits on the stem-to-monocyte axis keeps every positive control at roughly full size and keeps 49 of the top 50 genes significant. Fold changes shrink by about 15% on average. Cell maturity is a real influence, but not what drives the result.
- *NPM1-mutated AML looks less stem-like and more promonocyte-like*, with low cDC-like (HLA class II) signal. That matches what's known: NPM1-mutated AML is often CD34-negative and HLA-DR-low with monocytic features, and Bottomly et al. themselves report NPM1 enriched for Promono-like. Good sanity check.
- *The primitive-like (high) group isn't "more HSC-like".* It is Progenitor-like and lacks the mature monocyte/cDC signal. Committed-like (low) samples are the monocytic ones. So "primitive vs committed" in Mer et al. is mostly a progenitor-vs-monocytic split inside NPM1-mutated AML.
- *Why adjusting for cell type can also remove real NPM1 biology (CD34 is the clearest case).* Adjusting for a variable only makes sense if it's a confounder: something that affects both NPM1 status and gene expression from outside. Cell maturity isn't like that. The NPM1 mutation itself pushes the leukaemia towards a CD34-negative, more mature-looking state while keeping the HOX program on. So maturity is partly a **consequence** of NPM1 (a *mediator*). If you adjust for a mediator, you subtract the part of the NPM1 effect that works through it, and call what's left "the NPM1 effect". For CD34, low expression *is* the NPM1 phenotype: in the upper-bound model it shrinks from -4.0 to -2.8, and some of that 30% loss is very likely real NPM1 biology, not a correction. On top of that, the scores are built from the same RNA-seq, so they're themselves expression outcomes; a score that contains a gene adjusts that gene for itself (MEIS1 here, TRH and POU4F1 in the all-six model).
- *Why MEIS1 went up (+1.62 to +1.89) after adjusting.* MEIS1 is one of the 30 genes behind the HSC-like score, and NPM1-mutated samples have lower HSC-like scores. The model "corrects" for that lower score and so makes the NPM1 effect on MEIS1 look bigger. Because MEIS1 helps build the score, this number is partly circular and shouldn't be read as evidence either way. HOXA9 and PBX3, which aren't in any signature, are the cleaner evidence.
- *Why the all-six model is only an upper bound.* With AUC 0.93, the six scores are almost a stand-in for NPM1 status, so most of what NPM1 does to expression can be soaked up by them. Whatever survives that model is very robust; whatever doesn't could still be real NPM1 biology.
- *Why AUC matters.* If the scores together almost tell you who is NPM1-mutated, putting them all in the model leaves little NPM1 variation for DESeq2 to work with. That's why we picked two scores (AUC 0.75) for the actual sensitivity model.

**Open questions**
1. The two-score model is a sensitivity check; the main model stays as is. Should the README's Limitations section now say that cell maturity was checked (and how), rather than listing it as untested?
2. CLIP3 drops from rank 35 to 1,644 with only two scores added, and FGD5 and CLEC9A also fall. Worth a look at what they are (CLEC9A is a dendritic-cell gene, so it probably tracks the cDC/monocyte axis rather than NPM1).
3. A proper deconvolution (CIBERSORTx-style cell proportions, including non-leukaemic cells like T cells) would be a different and complementary way to ask the same question. The scores only describe the malignant hierarchy.
4. The 6 samples without scores (5 wave "Both", BA2644R) could be scored by projecting them onto Bottomly's PCs, but that needs the PC rotations, which aren't in the public files.

**Deviations**
- *Extra download in `07_cell_composition.R`*: van Galen et al. 2019 Table S3 (from the Cell supplementary file URL) is downloaded once to `data/` (not committed); the 180 genes are saved to `results/van_galen_top30_genes.csv`. You asked only for the Bottomly file; the gene lists were needed to check which positive controls sit inside a score. GMP-like uses the "tumor-derived, combined" column because Table S3 says "see combined signature" for the per-cell-type GMP-like column. 162 of the 180 symbols match our 2014 gene symbols; none of the 18 non-matching ones is a positive control.
- *`01_download.R` got a third fallback URL* (raw.githubusercontent.com), because the cell-type file isn't stored in Git LFS and the LFS media URL gives a 404 for it.
- *Sensitivity models use 270 samples, not 276*, and wave has two levels instead of three (no wave "Both" sample has scores). That's why there is an extra `main_270` fit, as agreed.
- *Same 19,398 genes as the main model* (the gene list is taken from `results/deseq2_npm1.csv`) rather than re-running the low-count filter on 270 samples, so every gene compares one to one.
- *"Survives"* = padj < 0.05 in the expected direction (the Session 3 rule). *"Still significant"* for the top 50 = padj < 0.05 and |log2FC| > 1.
- *Extra checks not asked for*: Glass's delta effect sizes (the measure Bottomly et al. used), score-vs-score correlations, score-vs-gene correlations and R squared (`results/celltype_score_gene_*.csv`), the AUC table (`results/celltype_score_predict_npm1.csv`), a fold-change slope, and the HOXB cluster in the controls table.
- *Extra outputs*: `results/celltype_score_coverage.csv`, `celltype_score_tests.csv`, `celltype_score_correlations.csv`, `celltype_signature_overlap.csv`, `deseq2_celltype_adjusted.csv`, `deseq2_celltype_controls.csv`, `deseq2_celltype_summary.csv`, `sessionInfo_07_cell_composition.txt`, and a second figure, `figures/07_celltype_adjusted_lfc.png`.
- *`scripts/run_all.R`* now includes 07. Still not test-run from a clean checkout.

## Session 7 (2026-10-27): replication in TCGA-LAML (`scripts/08_tcga_replication.R`)

(Session 6, the cell-type session, ran in parallel; this is Session 7.)

**What we did, step by step**
1. **Downloaded TCGA-LAML from the NCI Genomic Data Commons (GDC)** with plain calls to the GDC API (no TCGAbiolinks): 151 STAR gene-count files (GENCODE v36, GRCh38), the clinical patient table and 153 open "masked" mutation files (MAFs). Every file is checked against GDC's md5 checksum, the same idea as the Git LFS pointer check in `01_download.R`. Cached in `data/tcga/` (about 650 MB, gitignored).
2. **Added two open tables from the TCGA paper (NEJM 2013) via cBioPortal**, because GDC alone wasn't enough: the curated cytogenetics and rearrangements (for KMT2A and APL), and the hand-reviewed mutation calls (for NPM1 and FLT3-ITD).
3. **Built the cohort** with the Beat AML filters in the same order, then applied your decisions (table below).
4. **Matched genes to Beat AML by Ensembl ID** with the version suffix removed.
5. **PCA coloured by sequencing plate**, then **DESeq2** with `~ sex + NPM1_status`, apeglm shrinkage, and a FLT3-ITD sensitivity model. Compared with Beat AML, checked the positive controls and ran the two Verhaak gene sets.
6. **Scored every TCGA sample** on the Beat AML top 50 up and top 50 down genes and measured the ROC AUC.
7. **Three-group HOXA9 / MEIS1 plot.**
8. **NEK10 / FTO / USP44 / WDR86 inside the NPM1-mutated samples**, with the same statistics as Session 4, plus the Mer et al. primitive / committed markers from Session 5.

**Cohort**

| Step | Filter | Patients | NPM1 mut / wt | % mutated |
|---|---|---|---|---|
| 0 | All TCGA-LAML patients | 200 | 53 / 147 | 26.5 |
| 1 | RNA-seq counts on GDC | 151 | 37 / 114 | 24.5 |
| 2, 3 | AML at sampling, initial diagnosis | 151 | 37 / 114 | 24.5 |
| 4 | NPM1 known and confirmed | 148 | 35 / 113 | 23.6 |
| 5 | One sample per patient | 148 | 35 / 113 | 23.6 |
| 6 | De novo AML only | 134 | 32 / 102 | 23.9 |
| 7 | Drop APL | 121 | 32 / 89 | 26.4 |
| 8 | Drop KMT2A-rearranged | 112 | 32 / 80 | 28.6 |
| 9 | QC: conflicting APL evidence (TCGA-AB-2869) | **111** | **31 / 80** | **27.9** |

- Steps 2, 3 and 5 remove nobody: TCGA-LAML only has diagnostic AML samples, one RNA-seq sample per patient.
- Step 4 (your rule): NPM1 comes from the paper's calls. Where they disagree with the clinical NPMc test, the patient stays only if GDC's MAF confirms the paper. Dropped: TCGA-AB-2812 and 2853 (paper only, not confirmed) and 2971 (clinical test only). Kept: 2871 (confirmed). 2869 and 2931 were also confirmed but leave later (2931 isn't de novo; 2869 is step 9). The patient with no clinical result stays.
- **9 KMT2A-rearranged cases** kept for the three-group plot (`group = "KMT2A_r"` in `results/tcga_cohort.csv`); none carries an NPM1 mutation. Every excluded patient has a reason in the `exclusion_reason` column.
- Recorded sex agrees with expression (XIST vs RPS4Y1) in all 151 patients.
- 52% female in NPM1-mutated vs 44% in wild-type (Beat AML: 64% vs 41%). FLT3-ITD in 29% vs 14%.

**Key numbers**
- **Gene matching:** 18,693 of the 19,398 genes tested in Beat AML (96.4%) have a TCGA match; 98.2% of protein-coding ones; 992 of the 1,019 significant genes; all 20 key genes. Of the matched genes, 3,896 carry a different symbol in GENCODE v36 (renamed since 2014, e.g. DUSP27 is now STYXL2), which is why we match by ID.
- **Plate check:** plate explains at most 6% of PC1 to PC4. NPM1 status explains 41% of PC1. Plates are mixed together in the plot, so plate stays out of the model.
- **DESeq2 in TCGA:** 26,069 genes tested (>= 10 reads in >= 31 samples). 6,098 at padj < 0.05; **1,511 with padj < 0.05 and |log2FC| > 1 (379 up, 1,132 down)**. Top 10: BAALC-AS1, BAALC, TRH, TSPAN7 (down), ONECUT3 (up), LINC02174, CD200, SDK2, LRP6, BAALC-AS2 (down).
- **Beat AML vs TCGA** (17,498 genes tested in both):

| Measure | Value |
|---|---|
| Pearson r of shrunken log2FC, all shared genes | 0.74 |
| Spearman rho of log2FC / of Wald statistic | 0.55 / 0.55 |
| Pearson r of log2FC, Beat AML significant genes only | 0.84 |
| Beat AML significant genes going the same way in TCGA | 95.4% (of 967) |
| ... and padj < 0.05 in TCGA, same direction | 732 of 967 |
| Significant in both (padj < 0.05 and abs(log2FC) > 1) | 562 same direction, 1 opposite (BEGAIN) |
| Overlap odds ratio (Fisher) | 61, p < 1e-300 |
| Beat AML top 50 (49 testable in TCGA): padj < 0.05 in TCGA, same direction | **48 of 49** |

- **Positive controls all pass in TCGA**, with fold changes close to Beat AML's:

| Gene | TCGA log2FC | TCGA padj | Beat AML log2FC |
|---|---|---|---|
| HOXA9 | +2.09 | 1.6e-05 | +1.60 |
| HOXA10 | +1.90 | 3.1e-05 | +1.51 |
| HOXB2 to HOXB9 | +1.75 to +5.22 | 4.3e-10 to 3.5e-07 | +1.35 to +3.10 |
| MEIS1 | +1.46 | 8.7e-04 | +1.60 |
| PBX3 | +2.25 | 3.2e-20 | +1.91 |
| CD34 | -4.06 | 4.4e-24 | -4.00 |

- **Verhaak gene sets in TCGA:** UP NES +3.79 (FDR 9e-57), DN NES -3.80 (FDR 2e-91). Beat AML was +3.31 and -3.76.
- **FLT3-ITD sensitivity in TCGA:** 46 of the top 50 stay in the top 50, 49 of 50 stay significant, log2FC correlation 0.99 (Beat AML: 42 of 50, 0.98).
- **Signature score:** 47 of the 50 up genes and 49 of the 50 down genes exist in TCGA. **ROC AUC 0.992 (95% CI 0.981 to 1.000)**; up genes alone 0.990, down genes alone 0.986. At the best cut-off (optimistic, chosen on the same data) 2 of 80 wild-type samples score high (TCGA-AB-2851, 2873, both FAB M5 with a normal karyotype) and 2 of 31 mutated samples score low.
- **Three-group plot** (median VST):

| | NPM1-mutated (n=31) | KMT2A-r (n=9) | Other AML (n=80) |
|---|---|---|---|
| HOXA9 | 11.3 | 11.3 | 8.6 |
| MEIS1 | 12.2 | 11.8 | 9.9 |

  NPM1-mutated and KMT2A-r are both about 2 to 2.8 units above other AML (Wilcoxon p from 4e-12 to 0.008), and don't differ from each other (p = 0.66 and 0.75). Same picture as Beat AML.

- **NEK10 / FTO / USP44 inside NPM1-mutated (n = 31), next to Beat AML (n = 100):**

| | TCGA | Beat AML (Sessions 4, 5) |
|---|---|---|
| Spearman, NEK10 / FTO / USP44 pairs | 0.72 to 0.76 (each p < 1e-5) | 0.79 to 0.83 |
| Spearman, WDR86 with the other three | -0.12 to 0.10 | 0.28 to 0.32 |
| Same pairs in wild-type | 0.15 to 0.52 | -0.30 to 0.27 |
| k-means split, four-gene score (Session 4 method) | 9 high / 22 low (29%) | 39 / 61 (39%) |
| k-means split, NEK10/FTO/USP44 only | 6 high / 25 low (19%) | not run |
| Bimodality coefficient, four-gene / three-gene | 0.60 / 0.71 | 0.70 (four-gene) |
| WDR86 vs FLT3-ITD | 7.7 vs 5.9, p = 0.08 (only 9 ITD+) | 8.6 vs 4.8, p = 1.6e-08 |
| Core score vs FLT3-ITD | p = 0.88 | p = 0.08 |
| Score vs sex, plate, cyto risk, age | all p > 0.08 | nothing clear |
| Primitive score vs core score (Spearman) | 0.79 | 0.91 |
| Primitive markers higher in high group | 6 of 6 (BH padj 1e-6 to 0.008) | 6 of 6 |
| Committed markers lower in high group | 5 of 5 lower, 3 of 5 padj < 0.05 | 5 of 5 |
| Block group vs primitive/committed call | 7 of 9 high are primitive-like, 16 of 22 low committed-like (Fisher p = 0.017) | 35 of 39 and 55 of 61 (p = 2e-16) |

- **Co-mutations** (extra, the paper's calls; descriptive, tiny numbers): in the four-gene split, PTPN11 4 of 22 low vs 0 of 9 high and DNMT3A 55% vs 33%, the same lean as Beat AML. TET2 or IDH2 doesn't replicate on its own (2 of 9 vs 2 of 22). IDH1 does stand out (5 of 9 high vs 1 of 22 low, p = 0.004). **Post hoc**, TET2, IDH1 or IDH2 together: 7 of 9 high vs 3 of 22 low (p = 0.001), and **all 6 of the three-gene high group** vs 4 of 25 (p = 0.0003).

**What I should understand**
- **The main NPM1 signature replicates very well.** A different hospital, sequencing centre, genome build and gene annotation, roughly 40% as many samples, and still: every positive control passes, 95% of our significant genes go the same way, 48 of the top 49 testable genes are significant again, and a 96-gene score built only from Beat AML separates NPM1-mutated from wild-type with an AUC of 0.99. That's about as strong as replication gets for an expression signature.
- *Why the correlation is 0.74 and not higher.* Most genes barely change in either cohort, so their fold changes are mostly noise, and noise doesn't correlate. Among the genes that really change (the Beat AML significant ones) it's 0.84. Spearman (0.55) is lower than Pearson because it gives the many near-zero genes the same weight as the big ones.
- *Why TCGA finds more significant genes (1,511) with fewer samples.* The low-count rule is tied to the size of the smaller group (31 here vs 100), so TCGA tests more lowly expressed genes, and TCGA's single-centre, all-bone-marrow design is less noisy. Of the genes tested in both cohorts, 931 are significant in TCGA vs 967 in Beat AML.
- *Why the ROC result needs one caveat.* The score genes were picked in Beat AML and tested in TCGA, so this is a fair out-of-cohort test; nothing about TCGA was used to choose them. NPM1 status itself is a strong, well-known expression signal, though, so AUC 0.99 says "our signature is the real NPM1 signature", not "we found something new".
- **KMT2A-r sits in the middle on the signature score** (median about 0.8, vs 1.5 for NPM1-mutated and -0.6 for other AML). That fits Session 4: the HOX "up" half is shared by both menin-dependent groups, but the "down" half (CD34, BAALC, stem genes) is more specific to NPM1.
- **The menin story replicates.** HOXA9 and MEIS1 are equally high in NPM1-mutated and KMT2A-r AML and lower in other AML, in both cohorts.
- **The NEK10/FTO/USP44 module replicates, the exact split doesn't quite.** The three genes rise and fall together inside NPM1-mutated AML again (0.72 to 0.76), and the high samples are again primitive-like by the Mer et al. markers. Two differences:
  1. **WDR86 doesn't belong in the score.** In TCGA it doesn't follow the other three at all, which pulls 3 samples with ordinary FTO into the four-gene "high" group. With only NEK10/FTO/USP44, the high group is 6 of 31 (19%) and the FTO jump in those 6 is very clean (VST about 13 to 14.5 vs 10 to 11.5). In Beat AML WDR86 was weakly linked (0.3) and turned out to be an FLT3-ITD gene, so dropping it from the definition is the cleaner choice going forward.
  2. **The high group is smaller in TCGA** (19 to 29% vs 39%). Partly small numbers (31 samples, so one sample is 3 percentage points). It could also be cohort differences: TCGA's NPM1-mutated patients are younger (median age 53 vs 60 in Beat AML) and come from a single centre.
- **The IDH/TET2 link is interesting but needs care.** In Beat AML, TET2 and IDH2 were higher in the high group and IDH1 wasn't; in TCGA it's mainly IDH1. Grouping all three as "the 2-HG / TET2 pathway" makes biological sense (mutant IDH1 and IDH2 make 2-hydroxyglutarate, which blocks TET2), and it fits the Arza-Apalategi paper's TET2/IDH2 link and DNA-methylation-driven IFEX9. But I picked that grouping after seeing the TCGA data, so it's a hypothesis to test properly (for example in Beat AML with all three genes), not a result.
- **In TCGA wild-type samples, NEK10 and FTO are somewhat linked too** (0.52, vs about 0.2 in Beat AML). Possibly the same programme at a lower level in some non-NPM1 AML (for example IDH-mutant cases). Worth a look before saying the module is NPM1-specific.

**Open questions**
1. Should the NEK10/FTO/USP44 definition drop WDR86 everywhere (Beat AML too)? In Beat AML that would mean re-running the Session 4 k-means on the three-gene core score; it may move a few samples between groups and changes `06b_deseq2_subgroups.R`.
2. Test "TET2, IDH1 or IDH2" in Beat AML with the same definition, now that it's a pre-stated hypothesis.
3. The two wild-type samples with an NPM1-like score (TCGA-AB-2851, 2873; both FAB M5, normal karyotype): a missed NPM1 mutation, or NPM1-like AML without NPM1? TCGA-AB-2851 also had an MLL FISH reading of 2.5% of cells, which is background, so it isn't KMT2A-rearranged.
4. Survival by subgroup is possible in TCGA (the paper's table has overall survival), but with 6 to 9 high cases it would be very underpowered.

**Deviations**
- *Session number:* the first commit of this session (steps 1 to 3) said "Session 6" in its message; that commit is already pushed and was left as is. The script and this entry say Session 7.
- *GDC API instead of TCGAbiolinks.* Plain `httr` / `jsonlite` calls with md5 checks. Fewer packages, and every request is visible in the script.
- *Data from cBioPortal as well as GDC.* GDC's own fusion calls are controlled access, its clinical table records KMT2A only partly, and its masked MAFs find only 10 of the ~37 NPM1 insertions among RNA-seq patients (the same problem as the Beat AML exome). The paper's curated tables on cBioPortal (study `laml_tcga_pub`) are the TCGA data, curated by the TCGA authors, and are open.
- *FLT3-ITD definition:* from the paper's calls, an in-frame insertion or duplication starting at codons 570 to 615. FLT3 point mutations (D835 etc.) count as negative.
- *De novo* = no earlier cancer (`history_other_malignancy`) and no earlier blood disorder (`history_hematologic_disorder`). Chemical exposures and hydroxyurea before sampling weren't used.
- *KMT2A FISH cut-off of 20% of cells:* chosen by looking at the data (negatives 0 to 19%, positives 74 to 98%); no sample falls in between, so any cut-off from 20 to 70 gives the same result.
- *Low-count rule:* >= 10 reads in >= 31 samples (the smaller group, like Beat AML's 100). The VST for steps 5 to 7 forces the score genes, block genes and Mer markers through even if they fail it (none of these genes actually needed it).
- *Signature genes:* "top 50 up / down" = the 50 most significant genes (by |Wald statistic|) with a positive / negative statistic in Beat AML, kept if the Ensembl ID exists in TCGA (47 up, 49 down). I didn't swap in the next-ranked genes. Each gene is z-scored across the 111 main-cohort samples; the score is mean z (up) minus mean z (down).
- *Positive controls* also include the two Verhaak gene sets (fgsea on the TCGA Wald statistic, after removing male-specific chrY genes and XIST, as decided in Session 3).
- *Block split:* the main split repeats Session 4 exactly (k-means on the four-gene score). Because WDR86 doesn't follow the others in TCGA, I added the three-gene split as a check (`results/tcga_block_core_split_checks.csv`).
- *Extra outputs not asked for:* co-mutation tables (`results/tcga_block_comutations.csv`, including the post hoc TET2/IDH1/IDH2 row), the per-sample signature scores, `results/tcga_pca_r2.csv`, `results/tcga_block_summary.csv`.
- *Packages:* pROC (ROC curves and DeLong confidence intervals) installed from r2u; pROC, patchwork and httr added to `setup/cloud_setup.sh`. `scripts/run_all.R` now runs 08 after 06b (07 is left for the Session 6 script).
- *`data/` re-downloaded* with `scripts/01_download.R` (new container); nothing in it is committed.

## Session 8 (2026-10-27): the pharma angle, ex vivo drug response (`scripts/09_drug_response.R`)

**Headline.** NPM1 status on its own barely moves ex vivo drug response: no drug passes FDR 0.05. Cell maturity matters far more, and inside NPM1-mutated AML the primitive-like (NEK10/FTO/USP44-high) and committed-like groups respond very differently: venetoclax works much better in the primitive-like group, MEK inhibitors and panobinostat in the committed-like group. The Mer et al. kinase-inhibitor result (sorafenib, sunitinib, quizartinib) doesn't come back clearly. No menin inhibitor is in the Beat AML panel.

### Step 0a: NEK10/FTO/USP44 group, three genes only

**What we did.** In `scripts/05_enrichment.R` step 8, the group is now defined by NEK10, FTO and USP44 only: core score = mean z-score of the three genes (VST) across the 100 NPM1-mutated samples, then two-cluster k-means (seed 2026). WDR86 is dropped because it follows FLT3-ITD, not the other three. The old four-gene score and split are kept as `score_4gene` / `group_4gene` in `results/block_nek10_fto_scores.csv` so the change is visible. Reran `05`, `06_subgroup.R`, `06b_deseq2_subgroups.R` and (extra) `07_cell_composition.R`. New definition recorded in CLAUDE.md.

**Key numbers**
- New split: **37 high, 63 low** (was 39 / 61). **4 of 100 samples change group** (`results/block_split_changes.csv`): BA2479R, BA3454R and BA3306R go high to low (two are FLT3-ITD positive, pulled up by WDR86), BA2024R goes low to high. Bimodality coefficient 0.73 (four-gene: 0.70).
- The 4 movers all sit near the cut-off, which is why so few move.
- With WDR86 gone, the link to FLT3-ITD weakens: core score vs FLT3-ITD p = 0.08 (four-gene score p = 0.001). The borderline wave (p = 0.04) and ELN2017 (p = 0.05) associations from Session 4 disappear (p = 0.20 and 0.62). That fits Session 4's guess that ELN2017 was the WDR86 / FLT3 link showing through.
- Session 5 results with the new split (old values in brackets):

| | Low (n = 63) | High (n = 37) | BH padj |
|---|---|---|---|
| TET2 | 11% (12%) | 33% (32%) | 0.031 |
| IDH2 | 13% (15%) | 39% (35%) | 0.013 |
| DNMT3A | 57% (57%) | 25% (27%) | 0.011 |
| PTPN11 | 25% | 0% | 0.008 |
| NRAS | 20% | 0% | 0.011 |
| FLT3-ITD | 35% (34%) | 51% (51%) | 0.20 |

  NPM1 + FLT3-ITD + (TET2 or IDH2): 11 of 36 high vs 4 of 61 low (p = 0.003; was 10 vs 5). Primitive call: 32 of 37 high are primitive-like and 54 of 63 low are committed-like (Fisher p = 5e-13; was 35/39 and 55/61). Primitive score vs core score: Spearman 0.91 (unchanged).
- Subgroup DESeq2 (`06b`): every positive control still passes in both subgroups (padj < 1e-4). Of the 1,019 main-model genes: **521 shared, 381 mostly high, 117 mostly low** (was 513 / 388 / 118). By significance: 815 both, 119 high only, 77 low only, 8 neither (was 800 / 142 / 70 / 7).
- Cell-type scores (`07`), high vs low: still much less Monocyte-like (Glass d -1.12, padj 9e-6) and cDC-like (d -1.75, padj 7e-10), more Progenitor-like (d +0.56, padj 0.02). Promono-like is no longer significant (padj 0.11, was 0.015). The cell-type DESeq2 tables didn't change (they don't use the split).

### Step 0b: TET2, IDH1 or IDH2

- **30 of 36 high (83%) vs 23 of 61 low (38%)**, odds ratio 8.1 (95% CI 2.8 to 27), Fisher p = 2e-5 (`results/subgroup_tet2_idh1_idh2.csv`).
- **This is a consistency check, not an independent test.** The "TET2, IDH1 or IDH2" grouping was formed after looking at TCGA in Session 7, and the idea came partly from Beat AML itself (TET2 and IDH2 were already higher in the high group in Session 5). So Beat AML can't confirm it; it can only say "the data we partly learned this from are consistent with it". Most of the signal is TET2 and IDH2, which we already knew about; IDH1 is about equal in the two groups here (11% vs 13%). A proper test needs a third cohort.

### Steps 1 to 7: drug response

**What the drug data are.** Beat AML put each patient's fresh leukaemia cells into plates with 7 doses of each drug and measured how many cells were alive after 3 days. A curve was fitted to viability vs dose and the area under it (AUC) summarises it: **lower AUC = fewer cells survive = more sensitive**. AUC runs from 0 to about 300 here.

**Step 1, matching.** The AUC file carries the RNA-seq ID of the specimen each drug was tested on, so joining on that ID guarantees the drug and RNA results come from the same tube of cells.

| | n | NPM1 mut | NPM1 wt |
|---|---|---|---|
| Main cohort | 276 | 100 | 176 |
| Drug data on the same specimen as RNA-seq | **211** | 83 | 128 |
| No drug data on that specimen | 65 | 17 | 48 |
| ...drug data only on another specimen of the same patient (not used) | 5 | 0 | 5 |
| Same specimen and a monocyte-like score (**analysis set**) | **206** | 80 | 126 |

- No duplicate drug-sample pairs. 2 non-converged curve fits dropped. 166 drugs in the file, 165 tested on our samples. All are single drugs (no combinations in this file).
- `beataml_drug_families.xlsx` added to `scripts/01_download.R`. It maps 117 of the 166 drugs to 86 target families; 49 drugs (cytarabine, azacytidine, gilteritinib, JQ1, ...) aren't in it.

**Step 2, NPM1-mutated vs wild-type, every drug.** For each drug, `auc ~ NPM1_status + Monocyte_like`; the NPM1 coefficient is the difference in mean AUC at the same monocyte-like score.
- **123 drugs tested, 42 skipped** (fewer than 20 tested samples in a group; many drugs were only added to the panel later or dropped early).
- **No drug at FDR < 0.05.** Two at FDR < 0.1: SNS-032 (a CDK inhibitor, -21, FDR 0.076) and JNJ-7706621 (CDK/Aurora, -15, FDR 0.089). 22 at nominal p < 0.05, 20 of them lower in NPM1-mutated.
- **A general lean:** 90 of 123 drugs have lower AUC in NPM1-mutated cells. When nearly every drug looks a bit better in one group, part of it may be how well those cells survive in the dish rather than anything drug-specific. Worth keeping in mind before calling any single drug "NPM1-selective".
- Sorafenib -14 (FDR 0.23), quizartinib -12 (0.40), sunitinib -8 (0.49), gilteritinib -15 (0.50), cytarabine -7 (0.74), azacytidine -8 (0.72), midostaurin -1 (0.96).

**Step 3, drug volcano** (`figures/09_drug_volcano.png`). x = adjusted AUC difference, y = -log10 FDR, colour = broad drug class from the family table. Nothing crosses the FDR line. Venetoclax and the six drugs with the smallest p are labelled.

**Step 4, venetoclax** (`figures/09_venetoclax.png`).
- NPM1-mutated vs wild-type: **-16 adjusted (p = 0.07, FDR 0.35)**, -8 unadjusted (p = 0.51). n = 92 wt, 63 mut (venetoclax was tested on fewer samples).
- **Monocyte-like score vs venetoclax AUC: +13 AUC per score unit (p = 7e-26)**; Spearman 0.64 in wild-type and 0.79 in mutated. No sign the slope differs by NPM1 status (interaction p = 0.58).
- Within NPM1-mutated: primitive-like (high) median AUC **65** vs committed-like (low) **204**, difference -100 (FDR 8e-6, step 6). Adjusting for the monocyte-like score shrinks it to -45 (p = 0.002), so maturity explains about half of it.

**Why cell maturity matters for venetoclax.** Venetoclax blocks BCL-2, a protein that stops cells from switching on their self-destruct programme (apoptosis). Immature AML cells, the stem- and progenitor-like ones, lean heavily on BCL-2 to stay alive, so blocking it kills them. As AML cells mature towards monocytes they make less BCL-2 and lean on a different survival protein, MCL-1, instead. Venetoclax doesn't touch MCL-1, so monocytic cells shrug it off. Pei et al. (Cancer Discov 2020) showed this in patients: primitive AML responded to venetoclax + azacitidine, monocytic AML resisted, and monocytic clones grew back at relapse. Zhang et al. (Nat Cancer 2020) found the same in Beat AML's own drug data. So:
- the monocyte-like score is the main thing that predicts venetoclax response here, far more than NPM1 status;
- NPM1-mutated AML is a mix: the primitive-like subgroup is very venetoclax-sensitive, the committed-like (monocytic) subgroup isn't, and averaged together they look ordinary;
- that's why adjusting for the score turns the NPM1 difference from -8 into -16: at the same maturity, NPM1-mutated cells lean slightly more sensitive. Clinically NPM1-mutated AML does respond well to venetoclax + azacitidine; ex vivo single-drug AUC is a much cruder readout than a patient's response.

**Step 5, menin inhibitors.** **No menin inhibitor is in the Beat AML panel.** I searched all 166 drug names for revumenib (SNDX-5613), ziftomenib (KO-539), bleximenib, enzomenib, the MI- compounds, VTP-50469 and others: zero hits. No DOT1L inhibitor either (the other drug class aimed at the KMT2A / HOXA9 machinery). The Beat AML drug panel was put together before menin inhibitors were available for this kind of screening. So the menin link in this project stays at the level of expression (the HOX program), not drug response. Testing it would need data like the menin-inhibitor screens in cell lines or newer patient cohorts.

**Step 6, NEK10/FTO/USP44-high vs -low inside NPM1-mutated** (report only; 80 samples: 32 high, 48 low; 113 drugs tested, 42 skipped by the 20-per-group rule). `auc ~ block_group`, BH across drugs.
- **15 drugs at FDR < 0.05.** Lower AUC in the primitive-like (high) group: **venetoclax** (-100), GSK-1838705A (IGF1R/ALK, -60), lenalidomide (-78), PHA-665752 (MET, -46), NVP-TAE684 (ALK, -55), KU-55933 (ATM, -48), MLN8054 (Aurora A), erlotinib. Lower AUC in the committed-like (low) group: **panobinostat** (HDAC, +116 in high, median AUC 37 vs 192), **selumetinib and trametinib (MEK)**, nilotinib, motesanib, 17-AAG (HSP90), JQ1 (BET).
- The MEK result fits Session 5: all the NRAS and PTPN11 mutations are in the committed-like group, and cells driven by the RAS pathway depend on MEK.
- All 15 stay significant after adjusting for FLT3-ITD. After adjusting for the monocyte-like score most shrink (venetoclax by more than half, panobinostat by about a third) and 6 of the 15 rise above p = 0.05 (trametinib, erlotinib, motesanib, MLN8054, 17-AAG, JQ1), so the subgroup difference is partly but not only maturity.
- **Sorafenib, sunitinib, quizartinib (Mer et al. 2021):**

| Drug | n low / high | Median AUC low / high | Difference (high - low) | FDR | Wilcoxon p | FLT3-ITD-adjusted p |
|---|---|---|---|---|---|---|
| Sunitinib | 44 / 29 | 196 / 173 | -15 | 0.32 | 0.25 | 0.16 |
| Sorafenib | 46 / 28 | 184 / 178 | -12 | 0.41 | 0.35 | 0.25 |
| Quizartinib | 41 / 27 | 136 / 136 | 0 | 0.99 | 0.95 | 0.95 |
| Ruxolitinib | 42 / 22 | 223 / 231 | +4 | 0.75 | 0.40 | 0.59 |

  Sunitinib and sorafenib lean the way Mer et al. reported (primitive more sensitive), but weakly and nowhere near significant; quizartinib shows nothing. Mer et al. reported Wilcoxon p = 0.0004, 0.002 and 0.001 for these three in Beat AML. Possible reasons: they used the 2018 Beat AML release (77 NPM1-mutated samples in their analysis, chosen with their own filters), their own subtype calls from a classifier trained in another cohort (UHN), and their own AUC refit from the raw dose-response data. Our samples overlap theirs, so this isn't an independent replication either; it's a second look at largely the same patients with different choices, and the result doesn't hold up under ours.

**Step 7, HOX program score** (mean VST of HOXA9, HOXA10, MEIS1, PBX3; blind VST of the 276 main-cohort samples). Median 12.0 in NPM1-mutated vs 9.5 in wild-type (correlation with NPM1 status 0.62).
- `auc ~ NPM1_status + HOX_score` per drug, 123 drugs: **no drug at FDR < 0.05** (smallest FDR 0.15). Same with the monocyte-like score added, and with FLT3-ITD added.
- The top of the list is all FLT3 / multi-kinase inhibitors: ponatinib, quizartinib, KW-2449, vandetanib, sorafenib, cabozantinib, dovitinib, sunitinib, each about 4 to 7 AUC lower per HOX unit. Biologically tempting, because FLT3 is a HOXA9/MEIS1 target gene. But it roughly halves once FLT3-ITD is in the model, and in wild-type samples FLT3-ITD cases have higher HOX scores (median 10.9 vs 9.1). So it's mostly FLT3-ITD showing through, not an independent HOX effect.

**What I should understand**
- *Lower AUC = more sensitive.* An AUC difference of -15 on a 0 to 300 scale is small; the venetoclax subgroup gap of -100 is large.
- *Why the monocyte-like score is in the model.* Drug response depends a lot on how mature the cells are (venetoclax is the extreme example). NPM1-mutated and wild-type AML don't differ much on this score on average (Session 6), but individual samples vary a lot, so adjusting removes noise and makes comparisons fairer. Same caution as Session 6: maturity is partly a consequence of the biology, so adjusting for it can also remove real signal (the subgroup venetoclax gap is the clear case).
- *FDR across drugs.* With 123 drugs, about 6 would pass p < 0.05 by chance alone. 22 did in step 2, but after correcting for testing 123 drugs none survives, so the step 2 evidence is "a general lean", not "a specific drug".
- *Ex vivo is not the clinic.* Cells in a dish for 3 days lose the bone marrow environment, and single-drug AUC doesn't capture combinations (venetoclax is given with azacitidine). These data generate hypotheses about drug biology; they don't predict a patient's response.
- *The subgroup story is the main result.* Within NPM1-mutated AML, the primitive-like group looks like a venetoclax-sensitive, BCL-2-dependent state, while the committed-like group looks monocytic, RAS-pathway driven, and sensitive to MEK and HDAC inhibitors. That's consistent with the mutation pattern (Session 5) and the cell-type scores (Session 6), and with what's known about venetoclax and monocytic AML. It's still one cohort and the split was found in these data.

**Open questions**
1. The 5 wild-type patients with drug data only on another specimen (4 at diagnosis within a day, 1 at remission) were left out. Worth adding the 4 diagnosis ones?
2. Should the general "NPM1-mutated cells have lower AUC for most drugs" lean be handled, for example by comparing each drug against the sample's average AUC across all drugs?
3. Replicate the venetoclax and MEK / panobinostat subgroup differences somewhere independent (for example the FIMM / Helsinki ex vivo data, or the Kuusanmäki et al. venetoclax screen).
4. Does the venetoclax difference between the subgroups hold within FLT3-ITD-negative cases only, and within bone marrow vs blood?
5. Menin: since no menin inhibitor is in the panel, use public menin-inhibitor response signatures (genes that fall after revumenib / VTP-50469) against our NPM1 and subgroup rankings, as listed in Session 4.

**Deviations**
- *Same-specimen matches only* (211), not "where possible" with a fallback to another specimen. The 5 patients with drug data only on another specimen are counted in `results/drug_specimen_matching.csv` but not used.
- *One analysis set for steps 2 to 7*: the 206 samples with same-specimen drug data and a monocyte-like score, so models with and without the score use the same samples. Step 6 therefore has 80 NPM1-mutated samples (32 high, 48 low), not 83, and step 7 uses 206, not 211.
- *Step 6 uses the same >= 20 per group rule* as step 2 (you only set it for step 2). It keeps 113 of 155 drugs, including all four of interest (sorafenib, sunitinib, quizartinib, ruxolitinib). Primary model is AUC on group only; FLT3-ITD-adjusted, monocyte-adjusted and Wilcoxon columns are extras, not used for the FDR. Ruxolitinib added to the close look because Mer et al. tested it.
- *Step 7 extras*: HOX coefficients adjusted for the monocyte-like score and for FLT3-ITD (the second added after FLT3 inhibitors topped the list). The primary model is the one you asked for, `auc ~ NPM1_status + HOX_score`.
- *Drug colours*: the family file lists several families for most drugs, so each drug gets one broad class by a fixed priority order (BCL-2, type III RTK, other RTKs, non-receptor tyrosine kinases, PI3K/AKT/mTOR, other kinases, non-kinase targets). Drugs not in the family file (49, including gilteritinib, cytarabine and azacytidine) are grey; I didn't classify them by hand. Full family lists per drug in `results/drug_family_classes.csv`.
- *Venetoclax figure has a third panel* (venetoclax by NEK10/FTO/USP44 group within NPM1-mutated), because it's the largest effect in step 6.
- *2 non-converged curve fits dropped.*
- *`07_cell_composition.R` was rerun* (not asked) so its high-vs-low comparison uses the new split; only `results/celltype_score_tests.csv`, `celltype_score_coverage.csv` and `figures/07_celltype_scores.png` changed. `08_tcga_replication.R` wasn't rerun; it already reports the TCGA three-gene split as a check.
- *`05_enrichment.R` rerun*: every GSEA table and the three-group figure came out identical; only the block outputs changed. `results/block_split_changes.csv` is new. The block figure keeps its file name (`05_block_nek10_fto_usp44_wdr86.png`) and still shows WDR86, now ordered by the three-gene score with the split marked.
- *Extra outputs*: `results/drug_analysis_samples.csv`, `drug_venetoclax_by_npm1.csv`, `drug_menin_check.csv`, `figures/09_subgroup_kinase_inhibitors.png`. README gets a drug-response section, updated subgroup numbers, rows for scripts 07 to 09, and two references (Pei et al. 2020, Zhang et al. 2020). `scripts/run_all.R` now runs 09.
- *The first draft of `09_drug_response.R` went into the step 0 commit by accident* (it was already in the folder when I committed step 0). The final version is in the session's last commit.
- *`data/` re-downloaded* with `scripts/01_download.R` (new container); nothing in it is committed.

## Session 9 (2026-10-27): an exploratory look at survival (`scripts/10_survival.R`)

Treatment varied a lot across Beat AML patients, so everything in this entry is exploratory: a direction and a rough size, not a verdict.

**What we did, step by step**
1. **Found the survival columns** in the Beat AML clinical summary and worked out what they mean (below). Described treatment per group, but kept it out of every model.
2. **NPM1-mutated vs wild-type** in the main cohort: Kaplan-Meier curves, log-rank test, Cox model adjusted for age. Then the **four NPM1 x FLT3-ITD groups**, and the ELN 2022 favorable group (NPM1-mutated without FLT3-ITD) against everyone else, with and without the other favorable-risk AML in the comparison group.
3. **Inside NPM1-mutated AML: NEK10/FTO/USP44-high vs -low** (the Session 8 three-gene split, 37 / 63), Cox adjusted for age and FLT3-ITD, plus a power calculation.
4. **The same in TCGA-LAML**, with overall survival from the TCGA paper's clinical table on cBioPortal (the Session 7 source) and the TCGA three-gene split from Session 7 (6 high / 25 low).

**The survival columns**
- `overallSurvival` is the time in **days**; `vitalStatus` is Alive, Dead or Unknown; `causeOfDeath` splits the deaths into Disease, Treatment, Other and Unknown (main cohort: 101, 20, 6 and 6 of 133). We use all deaths, whatever the cause: that's what overall survival means.
- **Time zero is study inclusion.** The data dictionary wasn't reachable from the container, and Bottomly et al. 2022 only say "post-diagnosis survival, measured in days", so I checked the data: `overallSurvival` is the same for every sample of a patient (107 of 108 patients with several samples), and it's almost never shorter than the gap between inclusion and a sample (9 of 942 samples, by a few days or weeks). So it's a patient-level clock that starts at inclusion. In our main cohort 272 of 276 RNA-seq samples were taken on the inclusion day and the other 4 within 3 days, so **in practice time zero = diagnosis = the day of our sample**.
- **Censoring.** "Dead": `overallSurvival` is days to death, an event. "Alive": it's days to last contact. We know the patient lived at least that long, but not what happened next. That patient counts in the "at risk" group up to that day and then drops out without counting as a death. That's what censoring means, and it's why we use Kaplan-Meier and Cox instead of just comparing the share who died. "Unknown": no follow-up at all (`overallSurvival` = 0), so that patient can't be used.
- 1 main-cohort patient has Unknown status (BA2082R, wild-type), so the survival set is **275 patients, 133 deaths**. 1 more wild-type patient has no age, so the age-adjusted models use 274.
- **Median follow-up 35 months** (reverse Kaplan-Meier: treat "alive at last contact" as the event; it measures how long survivors were followed, without being pulled down by early deaths). TCGA NPM1-mutated: 53 months.
- TCGA's `OS_MONTHS` is "months since initial diagnosis", and `OS_STATUS` "1:DECEASED" is the event. Both cohorts are plotted in months (Beat AML days / 30.44).

**Key numbers, step 2 (Beat AML main cohort)**

| Comparison (Cox, adjusted for age) | HR | 95% CI | p |
|---|---|---|---|
| NPM1-mutated vs wild-type (unadjusted) | 0.82 | 0.57 to 1.18 | 0.29 |
| NPM1-mutated vs wild-type | 0.70 | 0.49 to 1.01 | 0.06 |
| NPM1-mut / ITD-neg vs NPM1-wt / ITD-neg | **0.42** | 0.25 to 0.69 | 0.0008 |
| NPM1-mut / ITD-pos vs NPM1-wt / ITD-neg | 1.26 | 0.80 to 1.98 | 0.32 |
| NPM1-wt / ITD-pos vs NPM1-wt / ITD-neg | 0.82 | 0.47 to 1.42 | 0.47 |
| NPM1-mut / ITD-neg vs everyone else | **0.41** | 0.25 to 0.67 | 0.0004 |
| ... with CBF and CEBPA AML removed from "everyone else" | 0.38 | 0.23 to 0.62 | 0.0001 |
| NPM1-mut / ITD-neg vs CBF / CEBPA only (unreliable, see below) | 0.34 | 0.15 to 0.79 | 0.01 |
| Age, per 10 years (in the NPM1 model) | 1.50 | 1.34 to 1.69 | 6e-12 |

| Group | n | Deaths | Median OS (months) | 1 yr | 3 yr |
|---|---|---|---|---|---|
| NPM1-wt / ITD-neg | 142 | 74 | 19 | 63% | 40% |
| NPM1-wt / ITD-pos | 33 | 15 | 21 | 58% | 45% |
| NPM1-mut / ITD-neg | 59 | 19 | not reached | 82% | 63% |
| NPM1-mut / ITD-pos | 41 | 25 | 11 | 48% | 30% |

- **Yes, the ELN 2022 favorable group does better**: about 60% lower death rate than everyone else at any given time, after adjusting for age. NPM1 status on its own is only borderline (HR 0.70), because the NPM1-mutated group mixes the favorable ITD-negative patients with the ITD-positive ones, who did no better (and maybe worse) than the wild-type baseline.
- **The other favorable-risk AML in the wild-type group** is 48 patients (28 CBFB-MYH11, 10 RUNX1-RUNX1T1, 10 CEBPA). They're in "everyone else", which should make the wild-type group look better and shrink the NPM1 benefit. Taking them out moves the HR only from 0.41 to 0.38, so they don't drive the result.
- The direct comparison with CBF / CEBPA (HR 0.34) shouldn't be trusted: those patients are 25 years younger (median age 36.5 vs 61), and with almost no overlap in age the model has to extrapolate the age effect. Unadjusted, 13 of 48 CBF / CEBPA patients died vs 19 of 59 NPM1-mut / ITD-neg, about the same.

**Key numbers, step 3 (NEK10/FTO/USP44-high vs -low, Beat AML NPM1-mutated, n = 100)**

| | Low (n = 63) | High (n = 37) |
|---|---|---|
| Deaths | 26 (41%) | 18 (49%) |
| Deaths within 60 days | 5 | 9 (6 of them FLT3-ITD+) |
| FLT3-ITD positive | 22 (35%) | 19 (51%) |
| Median age | 59 | 61 |
| Intensive chemotherapy ever / transplant ever | 48 / 24 | 29 / 12 |
| Median OS (months) | 45 | 19 |

| Model | HR (high vs low) | 95% CI | p |
|---|---|---|---|
| Unadjusted (log-rank p = 0.14) | 1.58 | 0.86 to 2.88 | 0.14 |
| **Adjusted for age and FLT3-ITD (main)** | **1.19** | **0.64 to 2.21** | **0.57** |
| Report only: continuous core score, per unit of mean z | 1.01 | 0.75 to 1.36 | 0.97 |
| Report only: Mer et al. primitive vs committed call | 0.94 | 0.51 to 1.72 | 0.84 |
| Report only: intensive chemotherapy patients only (n = 77, 29 deaths) | 1.60 | 0.74 to 3.44 | 0.23 |

FLT3-ITD in the same model: HR 2.79 (1.52 to 5.11). Age per 10 years: 1.71.

**Power, in plain numbers** (Schoenfeld's formula for a two-group Cox / log-rank test, alpha 0.05)

| | Deaths | Share in high group | Power for HR 1.5 | HR 2 | HR 3 | Smallest HR with 80% power | Deaths needed for HR 1.5 / HR 2 |
|---|---|---|---|---|---|---|---|
| Beat AML | 44 | 37% | 25% | 60% | 94% | 2.4 | 205 / 71 |
| TCGA | 22 | 19% | 11% | 25% | 53% | 4.5 | 306 / 105 |

**Key numbers, step 4 (TCGA NPM1-mutated, n = 31)**
- 22 deaths: **20 of 25 low, 2 of 6 high**. None of the 6 high cases has FLT3-ITD (Beat AML: half of them do).
- HR high vs low, adjusted for age and FLT3-ITD: **0.29 (0.06 to 1.30), p = 0.11**; unadjusted 0.26 (0.06 to 1.13), log-rank p = 0.055. That's the opposite direction to Beat AML.
- TCGA patients were all treated on intensive protocols (mostly 7+3), so treatment is more uniform than in Beat AML. Doesn't rescue the power, though.

**What I should understand**
- **Kaplan-Meier** gives the share still alive over time, recalculated at each death among those still being followed. **Log-rank** asks whether the curves differ. **Cox** gives a hazard ratio: the death rate in one group relative to the other at any moment. HR 0.5 = half the death rate; HR 1 = no difference. The 95% CI is the range of HRs compatible with the data.
- **Why age is in every model.** Age is the strongest known predictor of AML survival (here 50% higher death rate per 10 years). If one group is older, it will look worse for that reason alone.
- **The NPM1 result matches the clinic.** NPM1-mutated AML without FLT3-ITD is the favorable group in ELN 2022, and that's exactly where the benefit sits. With FLT3-ITD, ELN 2022 calls NPM1-mutated AML intermediate risk regardless of the allelic ratio, and our NPM1-mut / ITD-pos group indeed did no better than the baseline. This is a good sign that the survival data and our group labels make sense.
- **The NEK10/FTO/USP44 result is inconclusive.** Before adjustment the high group looks worse, in line with Mer et al.'s finding that the primitive subtype has worse survival. But that gap comes mostly from early deaths (within 60 days) and from the high group carrying more FLT3-ITD. Once FLT3-ITD and age are in the model, the HR is 1.19 with a CI from 0.64 (36% fewer deaths) to 2.21 (more than double). So: **same direction as Mer et al., but our data can't tell a real effect from no effect.** The continuous score and the Mer primitive call itself both give HR about 1, which argues against a strong effect.
- **What 44 deaths buys.** Power depends on the number of deaths, not patients. With 44 deaths split 37 / 63, we'd catch a true HR of 2 only 60% of the time, and an HR of 1.5 (a realistic size for a subgroup effect) only 25% of the time. A "not significant" result here mostly means "not enough deaths", not "no effect". To have 80% power for HR 1.5 we'd need about 205 deaths, roughly five times what we have.
- **TCGA can't help.** 22 deaths, only 2 of them in the high group, and 11% power for HR 1.5. Its HR of 0.29 points the other way, but a CI from 0.06 to 1.30 covers everything from "much better" to "somewhat worse". One or two deaths more or less in the 6 high patients would change the picture completely. It's not evidence against Mer et al.; it's no evidence at all.
- **Why treatment isn't in the models.** Beat AML patients got anything from 7+3 to azacitidine to trial drugs. Treatment choice depends on age and fitness, so it's tangled up with the outcome. Transplant is worse: it happens months after diagnosis, so a yes/no transplant variable gives transplanted patients credit for the months they had to survive to get there (immortal time bias). The proper tools (time-dependent covariates, landmark analysis) are beyond an exploratory look, so treatment is only described.
- **Proportional hazards check.** Cox assumes the HR is constant over time. The age term fails this mildly in the main models (p = 0.03 to 0.04), and the high vs low term is borderline (p = 0.07), which fits the picture of a gap that opens early and then narrows. Another reason to read one HR as a rough summary only.

**Open questions**
1. Do the early deaths in the high group (9 of 37 within 60 days) reflect disease biology, or older / sicker patients who got low-intensity treatment? A landmark analysis from day 60 would separate early deaths from long-term survival.
2. Should survival be limited to intensively treated patients for any future model? It cuts the cohort to 77 NPM1-mutated patients and 29 deaths, so power drops further.
3. A pooled analysis (Beat AML + TCGA, stratified by cohort) would give 66 deaths, still underpowered. Mer et al. used larger combined cohorts; their published data might be the better test.
4. ELN 2022 risk for every main-cohort patient (we only have ELN 2017) would let us adjust the NPM1 comparison for the full risk group, not just FLT3-ITD.

**Deviations**
- *Time zero is inferred from the data*, not from the Beat AML data dictionary, which I couldn't open from the container (GitHub blocked the README). The checks are in `results/survival_definitions.csv`.
- *1 patient dropped* (BA2082R, vital status Unknown, no follow-up) and *1 more dropped from age-adjusted models* (no age). You didn't approve these filters explicitly; there was no way to use them.
- *Age as a straight line per 10 years* in every Cox model. I picked this; age categories or a spline are alternatives.
- *Reference group for the four NPM1 x FLT3-ITD groups is NPM1-wt / ITD-neg* (the biggest group). The "ELN favorable" question is answered with an extra model, NPM1-mut / ITD-neg vs everyone else.
- *"Other favorable-risk AML" = NPM1-wt with ELN2017 Favorable* (CBF and CEBPA). ELN 2022 changed the CEBPA rule (in-frame bZIP mutations rather than biallelic), which we can't apply with the data we have.
- *Extra models, report only*: continuous core score, the Mer et al. primitive/committed call, intensive-chemotherapy-only subset. "Intensive" = any recorded anthracycline / cytarabine-based intensive regimen (7+3 and variants, HiDAC/MiDAC, FLAG, CLAG, MEC, CPX-351, ...), matched by text in `cumulativeTreatmentRegimens`; the regex is in the script.
- *Extra descriptive tables*: treatment and induction response by group (`results/survival_treatment_summary.csv`), group characteristics including deaths within 60 days (`results/survival_block_characteristics.csv`), proportional hazards checks (`results/survival_ph_checks.csv`).
- *TCGA uses the cBioPortal survival (OS_MONTHS, OS_STATUS)*, not GDC's clinical table, and only the three-gene `core_group` split from Session 7 (not the four-gene `block_group`), to match the Session 8 definition.
- *The cBioPortal clinical table is fetched by `10_survival.R` if missing*, into the same cache file `08_tcga_replication.R` uses, so script 10 doesn't need the 650 MB TCGA download.
- *survival package* (3.8.12) installed from r2u; added to `setup/cloud_setup.sh`. `scripts/run_all.R` now runs 10. README has a survival section, a script row and three new references (TCGA 2013, ELN 2022, Schoenfeld 1983).
- *`data/` re-downloaded* with `scripts/01_download.R` (new container); nothing in it is committed.

## Session 10 (2026-10-27): FTO itself, or a transcript inside FTO? (`scripts/11_fto_locus.R`)

**Headline.** It's a transcript inside FTO. In TCGA-LAML, the NEK10/FTO/USP44-high samples don't make more of the normal FTO message. FTO exons 1 to 8 are the same in high and low samples (if anything slightly lower in high). What's extra is a transcript that starts deep inside FTO intron 8, at IFEX9 exon 1, and splices onto FTO's last exon (exon 9). All 6 high samples show it clearly and none of the 25 low samples does. This is the IFEX9 transcript from Arza-Apalategi et al. (Leukemia 2023). Their coordinates check out against the genome, and GENCODE and Ensembl already list it as one of FTO's own transcripts (FTO-007), which is why gene-level counts call it "FTO".

**Four words first**
- *Exons and introns.* A gene's DNA is written in pieces. The exons are the pieces kept in the finished RNA message; the introns are the long stretches between them, copied at first and then cut out. FTO is 457 kb long, but its 9 exons add up to only 11.4 kb, and exon 9 alone (mostly 3' UTR, the untranslated tail of the message) is 10.2 kb of that.
- *Coverage.* For every letter of the genome, the number of sequencing reads lying on it. Plotted along a gene it looks like a skyline: tall towers on exons (finished messages pile up there) and a low, flat floor over introns (only freshly made, not-yet-spliced RNA covers them).
- *Splice junction.* A read that starts at the end of one exon and continues at the start of the next, skipping the intron in between. It is direct evidence of which two pieces the cell joined together.
- *Why junctions can reveal a hidden transcript.* A transcript that starts in an unusual place has to join its first exon to the next one somewhere, and that join leaves junction reads that the normal transcript never makes.

**What we did, step by step**
1. **recount3 check** (reported before going further). TCGA-LAML is in recount3 (178 samples). All 111 Session 7 main-cohort samples match exactly on the RNA-seq barcode, every bigWig is there (140 to 517 MB each, 43 GB total), and the junction tables are there too. recount3 aligned with STAR to **GRCh38 (hg38)** and annotates with **GENCODE v26 (Ensembl 88)**; we used both everywhere in this session. Median 61 M mapped reads.
2. **Groups.** Session 7 cohort and NPM1 calls, read from `results/tcga_cohort.csv` and `results/tcga_block_scores.csv`: **6 FTO-high, 25 FTO-low, 80 NPM1 wild-type** (all wild-type kept, as approved).
3. **Coverage.** For each sample we read only the FTO slice of its bigWig: FTO ± 20 kb, chr16:53,681,692-54,178,512, about 500 kb. A bigWig has an index, so the server sends just the part we ask for, not the whole 140 to 517 MB file. Each sample was scaled to 40 million 100-base reads with recount3's total-coverage number (AUC), as approved. Figures: `figures/11_fto_coverage.png` (group medians, each high sample, exons underneath, zoom on intron 8 to exon 9) and `figures/11_fto_coverage_per_sample.png` (all 31 NPM1-mutated samples on their own).
4. **Exons and windows.** Features: the 9 exons of the canonical FTO transcript (ENST00000471389, the one the paper used), 24 other FTO exon pieces from alternative transcripts, the introns cut into windows of up to 1 kb (448), the flanks (40) and IFEX9 exon 1. For each feature: mean coverage, then Wilcoxon FTO-high vs FTO-low on (a) log2 coverage and (b) your ratio, log2(feature / the sample's own FTO exon coverage). BH across the 522 features. Because exon 9 is 89% of FTO's exon length and is shared with IFEX9, I ran the ratio twice: against all 9 exons, as you asked, and against exons 1 to 8 only, the part IFEX9 doesn't share.
5. **Junctions** from recount3's project tables. We kept junctions in the locus and labelled each one: annotated in GENCODE v26, a new pairing of known exon ends, one end new, or both ends new. Counts were scaled per 10 M mapped reads. Junctions with at least 10 reads in total were tested high vs low (Wilcoxon, BH).
6. **IFEX9 coordinates** from the paper's open supplement, checked against the GRCh38 sequence with their qPCR primers.
7. **Beat AML:** the annotated genes inside FTO in our counts file against the Beat AML 37 / 63 split.

**Key numbers**

*Coverage, one number per sample (mean depth-adjusted coverage; `results/fto_locus_per_sample.csv`):*

| | FTO-high (n = 6) | FTO-low (n = 25) | Wild-type (n = 80) | p, high vs low |
|---|---|---|---|---|
| FTO exons 1-8, median | 12.9 | 18.2 | 20.1 | 0.06 (lower in high) |
| FTO exon 9, median | 87 | 6.2 | 5.9 | 3e-6 |
| IFEX9 exon 1, median | 256 | 1.1 | 0.9 | 3e-6 |
| Rest of FTO introns (not intron 8), median | 0.81 | 0.74 | 0.78 | 0.29 |
| Exon 9 / exons 1-8 (log2), median | +2.5 | -1.6 | -1.8 | 3e-6 |
| IFEX9 exon 1 -> exon 9 junction reads | 61 to 434 (all 6) | 0 to 18 (4 of 25 with >= 2) | 0 to 54 (5 of 80 with >= 2) | 3e-6 |

- The six high samples, one by one: IFEX9 exon 1 coverage 71 to 421 and IFEX9 junction reads 61 to 434. The highest low sample has 29 and 18 (TCGA-AB-2992, which also has the highest score among the low samples).
- With 6 vs 25, the smallest p a Wilcoxon test can give is 2.7e-6. Many features hit that floor, which means "the two groups don't overlap at all".

*Windows (`results/fto_window_tests.csv`, `figures/11_fto_window_tests.png`):*

| Version | Features with padj < 0.05 | Where |
|---|---|---|
| (a) log2 coverage | 78 of 522, all higher in high | 75 from IFEX9 exon 1 onwards (50 between IFEX9 exon 1 and the end of exon 9, 25 in the stretch after exon 9 that other FTO transcripts use), 1 window ending right where IFEX9 exon 1 begins, 2 windows in intron 1 (about 2-fold). **None of exons 1-8.** |
| (b) ratio to FTO exons 1-8 | 102, all higher in high | 82 from IFEX9 exon 1 onwards, up 3 to 5 log2 units; 20 elsewhere, up only about 0.6, a uniform shift because exons 1-8 are slightly lower in high |
| (b) ratio to all 9 exons | 470: 460 lower in high, 10 higher | The 10 higher are all in the IFEX9 stretch. The 460 lower are everything else, because the denominator (mostly exon 9) itself rises 12-fold in high |

- Exons 1-8 one by one: high minus low is -0.25 to -0.80 log2 on coverage (no padj < 0.05) and -0.32 to +0.29 on the ratio to exons 1-8 (no padj < 0.05). If FTO itself were up, all nine exons would rise together; only exon 9 does (+3.8 log2, padj 1e-4).
- Two other GENCODE v26 FTO transcripts start in intron 8: FTO-007 (exon 1 at 54,063,637-54,063,942, essentially IFEX9 exon 1), up 7.2 log2, and FTO-021 (exon 1 at 54,069,896-54,072,540), up 4.7 log2.

*Junctions (`results/fto_junctions.csv`, `figures/11_fto_junctions.png`):*
- 536 junctions in the locus, 384 with reads in our samples, 44 inside FTO with at least 10 reads (19 annotated, 3 new pairings, 18 with one new end, 4 with both ends new). Our GENCODE v26 labels agree with recount3's own flag for every junction we call annotated (34 of 34), which checks that the coordinates line up.
- **The 8 canonical FTO junctions (exon 1 to 2, ..., 8 to 9) are not higher in the high group.** High/low ratio 0.59 to 1.17, p 0.03 to 0.78, and they lean lower.
- 17 junctions pass my "mostly in FTO-high" rule (at least 2 reads in at least 3 of the 6 high samples and in at most 5 of the 25 low). Every one sits in the IFEX9 stretch, from intron 8 to the end of exon 9:
  - **IFEX9 exon 1 -> FTO exon 9** (annotated, as FTO-007): 1,256 reads in the 6 high, 58 in the 25 low, 99 in the 80 wild-type.
  - **IFEX9 exon 1 -> five new acceptors in intron 8** (at 54,068,882, 54,070,603, 54,072,299, 54,093,967 and 54,108,775). These aren't in GENCODE v26: 4 to 5 of 6 high, 0 of 25 low.
  - **New donors in intron 8 -> FTO exon 9** (54,063,120, 54,066,919, 54,094,141 and 54,109,806), plus FTO-021's annotated one.
  - All use GT-AG splice motifs on the + strand, so they read in the same direction as FTO.
  - So the hidden transcript does leave new junctions. They are alternative splicings of the IFEX9 transcript within intron 8, and they appear only when IFEX9 is on.

*IFEX9 coordinates (`results/fto_ifex9_coordinates.csv`, `results/fto_ifex9_primer_check.csv`).* The main text of the paper is paywalled, but the supplement is open. It gives IFEX9 exon 1 as chr16:54,063,753-54,063,943 (GRCh38) and 54,097,665-54,097,855 (GRCh37), and says IFEX9 exon 2 = FTO exon 9. Checked against the GRCh38 sequence: their forward qPCR primer sits inside exon 1 (at 54,063,907), and their reverse qPCR primer and 5' RACE primer sit at the start of exon 9 (54,111,796 and 54,111,859). So the coordinates are marked on the plots as given, not guessed. One detail: the reads and GENCODE put the splice donor at 54,063,942, 1 base before the paper's exon end, most likely a coordinate-convention difference.

*Beat AML (`results/fto_locus_beataml_tests.csv`, `results/fto_ifex9_in_grch37_annotation.csv`):*

| Gene (Ensembl 75) | Type | Median raw count, high / low | log2 difference | padj | Spearman with core score |
|---|---|---|---|---|---|
| FTO | protein coding | 13,223 / 929 | +3.59 | 1e-15 | 0.91 |
| FTO-IT1 | sense intronic (intron 8, 23 kb before IFEX9 exon 1) | 34 / 19 | +0.55 | 7e-4 | 0.39 |
| RP11-357N13.1 | antisense (intron 8) | 1 / 0 | +0.92 | 9e-9 | 0.59 |
| RP11-357N13.2, .3 | antisense | 0 / 0 | 0 | 0.36 to 0.72 | < 0.1 |
| AC007347.1 | pseudogene (inside exon 9) | 0 / 0 | not testable | | |

- **None of these genes overlaps IFEX9 exon 1.** But Ensembl 75, the annotation behind the Beat AML counts, does list IFEX9: FTO-007 (ENST00000472835), exon 1 at GRCh37 54,097,549-54,097,854, joined to the start of exon 9. So IFEX9's reads are counted inside Beat AML's "FTO" gene, which explains the 14-fold raw difference.
- FTO-IT1 and RP11-357N13.1 rise a little with the high group, but at tiny counts (RP11-357N13.1 has a median of 1 read). They are small neighbours of the IFEX9 transcription in intron 8, not separate evidence for or against it. We can't do better in Beat AML without the reads.

**Conclusion: "a transcript inside FTO".** The evidence:
1. FTO's own exons 1-8, and its own exon-to-exon junctions, are not higher in FTO-high samples. If anything they are a bit lower.
2. Exon 9, the one exon FTO shares with IFEX9, rises 12-fold. Exon 9 makes up 89% of FTO's exon length, so gene-level counts read this as "FTO up".
3. Coverage jumps at IFEX9 exon 1 (about 250 vs 1) and stays high along the rest of intron 8. The rest of FTO's introns don't change, so FTO's own transcription isn't up.
4. Reads splice from IFEX9 exon 1 onto exon 9 in all 6 high samples (61 to 434 reads) and barely at all in low samples. There are also new junctions inside intron 8, seen only in high samples.
5. Per sample, the six high samples are each clearly IFEX9-on, and the low samples are off or at most weakly on.

This is the Arza-Apalategi et al. finding, reproduced from raw coverage in the same cohort they used for a check (TCGA). It is not a new discovery.

**What I should understand**
- *Why the ratio needed two denominators.* Your test (intron window ÷ the sample's exon coverage) assumes the exons are a fair "how much FTO" yardstick. Here the yardstick itself is contaminated: exon 9 is most of the exon length, and IFEX9 shares it. Against all 9 exons, every ordinary intron window looks "lower" in high, because the denominator went up. Against exons 1-8, the IFEX9-only part of FTO, the ratio is flat everywhere except the IFEX9 stretch, which is exactly the pattern you predicted for a hidden intronic transcript. Lesson: a ratio is only as clean as its denominator.
- *Intron coverage isn't zero.* Introns get some reads from RNA that hasn't been spliced yet. That's why the rest of FTO's introns sit at about 0.8 in every group. If FTO itself were transcribed more, that floor would rise too; it doesn't.
- *Unstranded coverage.* The coverage track adds up both DNA strands, so it can't say on its own which direction the extra RNA runs. The junctions can: all the IFEX9 junctions use the GT...AG splice signal read on the + strand, the same direction as FTO.
- *Small n, still convincing.* Six samples is a small group, but here each one tells the same story and the size of the effect is enormous. That's why the per-sample plots carry the argument, and the p values only confirm what the plots show.
- *What this changes and what it doesn't.* The "FTO up" gene in our Beat AML DESeq2 table (Session 3) is mostly IFEX9, so it shouldn't be read as "the FTO oncogene (the m6A demethylase) is higher". The NEK10/FTO/USP44 group is still real: NEK10 (chr3) and USP44 (chr12) are on other chromosomes, so the module is a whole cell state (primitive-like), and IFEX9 is one marker of it.

**Open questions**
1. **Cause or marker?** Arza-Apalategi et al. link IFEX9 to DNA methylation. TCGA-LAML has 450k methylation arrays, so we could test whether the IFEX9 exon 1 region is less methylated in the high samples.
2. **All 6 TCGA high samples are FLT3-ITD negative** (vs 9 of 25 low; Session 7 p = 0.14), while the Beat AML high group leans FLT3-ITD positive (51% vs 35%) and the paper reports 53% FLT3-ITD in IFEX9-positive AML. Small numbers, but worth keeping in mind.
3. **Two NPM1 wild-type samples express IFEX9** (TCGA-AB-2849 and 3009: exon 1 coverage 45 and 61, junction reads 36 and 54). Is IFEX9 a marker of a primitive state that occasionally turns up without NPM1?
4. **Is IFEX9 on/off, or a dial?** A few low samples (TCGA-AB-2992, 2836, 2896) have modest IFEX9 (17 to 29 coverage, 16 to 18 junction reads). The paper used TPM > 10 as "positive" and found 8 of 38 TCGA NPM1-mutated cases; our k-means split found 6 of 31.
5. **Redefine the subgroup by IFEX9 directly?** In TCGA that's now easy (IFEX9 exon 1 coverage or junction reads). In Beat AML it would need the controlled-access reads (dbGaP).

**Deviations**
- *Script number 11, as you asked.* There is no script 10 yet on any branch. `scripts/run_all.R` now runs 11 after 09.
- *Didn't rerun `08_tcga_replication.R`.* The cohort and split it produces are committed in `results/`, so only `scripts/01_download.R` was rerun (new container; needed for step 7). Nothing in `data/` is committed.
- *Only the FTO slice of each bigWig was read*, with indexed range requests, not the whole 43 GB. Cached per sample in `data/recount3/fto_cov/` (about 4 MB in total). Five of the eight parallel readers died silently on the first try, so the script now checks the files themselves and retries missing samples one at a time.
- *A download trap, the same idea as the Git LFS pointers.* recount3's `http://` links answer with a 301 redirect, and a plain download saves a 167-byte HTML page with a ".gz" name. All recount3 files are fetched over `https://` and checked for the gzip signature.
- *Annotation file:* GENCODE v26 exons from recount3's own `human.exon_sums.G026.gtf.gz`, so they match recount3 exactly. Exon numbers follow ENST00000471389.
- *My choices, not set by you:* pseudocount 0.05 on coverage before log2 (about one 100-base read per 2 kb at this depth); windows made with `tile()`, so an intron piece is split into equal windows of at most 1,000 bp, and FTO exon bases from any transcript are left out of intron windows; alternative FTO exon pieces as their own features; the junction filter of at least 10 reads in total; scaling junctions per 10 M mapped reads; and the "mostly in FTO-high" rule (at least 2 reads in at least 3 of 6 high and at most 5 of 25 low), set before looking at which junctions passed.
- *Second ratio denominator (exons 1-8)*, added next to the one you asked for (all exons), for the reason under "What I should understand". Both are in the table and figure data; the window figure shows the all-exons version next to plain coverage.
- *IFEX9 exon 1 coordinates from the paper*, with a 2-base tolerance when matching junctions to it (the 1-base offset above).
- *Sequence check through the Ensembl REST API, not UCSC.* UCSC's API fails the TLS check through this environment's proxy, and I didn't turn verification off.
- *Extra outputs:* `results/fto_key_feature_tests.csv`, `results/fto_ifex9_in_grch37_annotation.csv` (Ensembl 75 lookup), `figures/11_fto_key_features.png`, `figures/11_fto_junctions.png`, a README section, and recount3 and rtracklayer added to `setup/cloud_setup.sh`.
- *Beat AML step 7* uses DESeq2 size factors over the 100 NPM1-mutated samples and a Wilcoxon test per gene, with FTO kept in the table as the reference row.

## Session 11 (2026-10-27): a project web page (`docs/`, `scripts/12_build_site.R`)

**What we did, step by step**
1. **Built a static site in `docs/`**: plain HTML, CSS and JavaScript, no server, no build step. Three pages:
   - `index.html`, the overview: the question, four key numbers, the HOXA9 / MEIS1 three-group figure, how it was done, data credit. The summary paragraph is a **yellow dashed box marked "Placeholder: summary to write"** for you.
   - `results.html`: eight sections with ten figures (volcano, Verhaak UP, TCGA replication, cell-maturity sensitivity, the NEK10/FTO/USP44 block and shared-vs-specific plots, FTO coverage, venetoclax, survival by NPM1 x FLT3-ITD), each with a caption. Every number in the captions was checked against this log.
   - `lookup.html`: type any gene symbol or Ensembl ID (with suggestions as you type) and see a box plot in NPM1-mutated, KMT2A-rearranged and other AML, plus the main DESeq2 result (shrunken log2FC with SE, fold change, padj, rank, call). Links are shareable (`lookup.html#gene=MEIS1`). Genes discussed in this log get a short note (positive controls, FTO locus / IFEX9, NEK10, USP44, WDR86, chrY genes, XIST).
2. **`scripts/12_build_site.R` regenerates the data files.**
   - Step 1 makes `results/site_gene_group_quartiles.csv`: for every gene and group, n, min, lower whisker, q1, median, q3, upper whisker, max. Same 300 samples, low-count filter and blind VST as the Session 4 three-group plot. This is the only step that needs `data/` (the counts file); once the CSV exists it's reused, unless `REBUILD_QUARTILES=1`.
   - Step 2 writes `docs/data/genes.json` from that CSV, `results/deseq2_npm1.csv` and `results/enrichment_removed_sex_genes.csv`.
   - Step 3 copies the ten figures from `figures/` into `docs/figures/`. Step 4 stops with an error if `docs/` is over 20 MB.
3. **Tested in Chromium** (Playwright) at iPhone 13 size and at 1280 px: no horizontal scrolling on any page, no console errors, search by symbol, prefix, Ensembl ID and URL all work, and an unknown gene gives a clear message.

**Key numbers**
- Quartile check: HOXA9 and MEIS1 n, median, q25 and q75 match `results/three_group_summary.csv` to 1e-6 (the script stops if they don't).
- 19,654 genes in the lookup (the low-count filter on 300 samples). All 19,398 DESeq2 genes are among them; 256 have expression but no DESeq2 result, because they pass the filter on 300 samples but not on the 276 in the model.
- `docs/data/genes.json` is 3.0 MB (about 1 MB gzipped, which is how GitHub Pages sends it). The quartile CSV is 5.0 MB. **All of `docs/` is 7.8 MB**, well under 20 MB.
- 27 symbols map to more than one Ensembl ID (mostly small RNAs like Y_RNA and U3); the page shows the first and says how to find the others.

**What I should understand**
- *Why quartiles and not every sample.* A box plot only needs five numbers per group, so 19,654 genes x 3 groups x 5 numbers is a small file that loads fast on a phone. It also means no per-patient values are published on the page, which is the kinder choice even though Beat AML's counts are open.
- *Whiskers* are Tukey's: they reach the most extreme sample within 1.5 box-lengths of the box. Samples beyond that aren't drawn, because the page doesn't have them. For HOXA9 the "other AML" whisker reaches almost down to the floor, because that group really is spread from about 2 to 13.6.
- *The KMT2A-rearranged group is for comparison only.* It's in the box plot but not in the DESeq2 model, which compares NPM1-mutated with NPM1-wild-type in the 276 main-cohort samples.
- *Why the page needs a web server to test locally.* Browsers block `fetch()` of a local JSON file opened with `file://`. `python3 -m http.server --directory docs` gives you the same behaviour as GitHub Pages.

**How to switch on GitHub Pages (once the repo is public)**
1. Merge this session's pull request into `main` (Pages will serve the `docs/` folder of `main`).
2. Make the repo public, if it isn't yet: on GitHub, **Settings > General**, scroll to **Danger Zone > Change repository visibility > Change to public**, and confirm. Free GitHub accounts can only use Pages on public repos.
3. Go to **Settings > Pages** (left sidebar, under "Code and automation").
4. Under **Build and deployment**, set **Source** to **Deploy from a branch**. Then set **Branch** to `main` and the folder to `/docs`, and click **Save**.
5. Wait 1 to 2 minutes. The **Actions** tab shows a run called "pages build and deployment"; when it's green, the Settings > Pages screen shows the address: **https://nutthapat-sumanont.github.io/npm1-aml-transcriptomics/**.
6. Every later push to `main` that changes `docs/` redeploys the site on its own.

**Open questions**
1. The summary paragraph on the overview is yours to write (the box in `docs/index.html`, marked with an HTML comment too). The README's Summary placeholder could use the same text.
2. Should the page say who you are (name, HKU, contact)? I left that out; the footer only says it's a learning and portfolio project.
3. Worth adding a TCGA column to the lookup (log2FC and padj in TCGA-LAML)? `results/tcga_deseq2_npm1.csv` has it; it would show replication gene by gene.

**Deviations**
- *Figures are copied as they are (300 dpi PNGs), not shrunk for the web.* All ten together are 4.8 MB, so `docs/` stays under 20 MB without resizing, and they stay sharp when zoomed on a phone. Pages load them lazily.
- *`.gitignore` had `docs/` in it* (the R template's pkgdown entry). I removed that line so the site can be committed, and changed the raw-data rule from `data/` to `/data/`, because `data/` also matched `docs/data/` and kept `genes.json` out of the first commit. Added an empty `docs/.nojekyll` so GitHub Pages serves the files exactly as they are.
- *Extra committed output:* `results/site_gene_group_quartiles.csv` (5 MB), so `12_build_site.R` can rebuild the site from `results/` alone, as you asked; values rounded to 3 decimals to keep it small. `results/sessionInfo_12_build_site.txt` as usual.
- *Only the counts file was downloaded* into `data/` (new container), by the same media.githubusercontent.com fallback URL that `01_download.R` uses (github.com was blocked here), not the full `01_download.R` run. Nothing in `data/` is committed.
- *Plotly's "cartesian" bundle* (plotly-cartesian-2.35.2.min.js, 1.3 MB) from cdn.plot.ly instead of the full 4.6 MB build; it includes box plots, which is all the lookup draws. Only the lookup page loads it.
- *Short notes on gene pages* (positive controls, FTO / IFEX9, NEK10, USP44, WDR86, chrY genes, XIST) weren't asked for. Their wording is taken from this log.
- *Overview text beyond the figure caption* (the question, the "How it was done" cards, key-number tiles) restates CLAUDE.md and this log; no new claims. I took out one sentence I'd drafted ("NPM1 is the most commonly mutated gene in adult AML") because the log doesn't say it.
- *`scripts/run_all.R` runs 12 last.* README gets a line about the web page and a script row.

**Review fix (after the session, before merge)**
- *Lookup chart width.* The chart was drawn while its section was still hidden, so Plotly measured the box as 0 px wide and fell back to a fixed 700 px chart. On a 390 px phone screen that made the whole page scroll sideways; on desktop the chart was narrower than the table under it. `docs/assets/lookup.js` now unhides the section before drawing. If Plotly can't load, the chart box also shrinks to fit the message, so there's no empty gap above the numbers. Checked in a headless browser at 1280 px and 390 px, with and without Plotly.

## Session 12 (2026-10-27): final session, README results, clean run, renv, TCGA in the gene lookup

**What we did, step by step**
1. **README Results now covers Phase 2.** Two sections were missing and are added, each figure with a caption:
   - *How much of the NPM1 signal is cell maturity?* (Session 6): `figures/07_celltype_adjusted_lfc.png`, leading with the two-score model; the all-six model is described only as an upper bound.
   - *Replication in TCGA-LAML* (Session 7): signature score ROC (`08_tcga_signature_score_roc.png`), fold-change agreement (`08_tcga_lfc_vs_beataml.png`) and the three-group plot (`08_tcga_three_group_hoxa9_meis1.png`).
   - Methods got short paragraphs for cell maturity, TCGA, drugs, survival and the FTO locus, and the software list now matches `renv.lock`.
   - Every number in the README was checked against `results/` and this log. All matched, apart from one wording slip: the subgroup section said "About 40% (37 of 100)", left over from the old 39 / 61 split; it now says "more than a third".
2. **`scripts/run_all.R` updated, then the whole pipeline was run from scratch** (details below). It times each script into `results/run_all_timings.csv`, stops if a numbered script in `scripts/` isn't in its list, and can resume after a failure with `Rscript scripts/run_all.R --from 08`.
3. **Package versions locked with renv.** `renv.lock` lists 127 packages (R 4.6.1, Bioconductor 3.23). `setup/renv_snapshot.R` rewrites it; `setup/renv_snapshot.R --check` compares what's installed with it. README "How to reproduce" now gives both routes (renv for exact versions, `cloud_setup.sh` for fast binaries on Ubuntu 24.04).
4. **"Results at a glance"** table and an **updated limitations and next-steps list** at the top of this file.
5. **Web page.** Author line in the footer of all three pages ("Nutthapat Sumanont, BSc student, The University of Hong Kong", linked to github.com/Beckyzaza, since renamed to nutthapat-sumanont; no email). The gene lookup now shows the TCGA-LAML result next to the Beat AML one (call, log2FC with SE, fold change, padj, rank), matched on Ensembl `gene_id`, with one merged "Not tested in TCGA" cell when a gene has no TCGA row. Rebuilt with `scripts/12_build_site.R`.

**The clean run**

Done in a fresh clone of this branch with no `data/`, and with every generated file deleted too (all of `results/`, `figures/`, `docs/data/`, `docs/figures/`), so each output had to be made again. Then every regenerated file was compared byte for byte with the committed one.

*First pass* (the code as it was at the start of the session):
- **01 to 07 ran without errors** (14.5 min). 05 had to fetch the chrY gene list from Ensembl again, because its cached copy was deleted too; that worked.
- **08 failed** after 4.4 min: GDC answered one TCGA count file (TCGA-AB-2955) with empty replies four times in a row. The same file downloaded fine a few minutes later, with the right md5. The download function only retried for about 30 seconds in total. **Fix:** six tries over about 2 minutes. Resumed with `--from 08`.
- **08 to 12 then ran without errors**: 08 15.8 min, 09 0.5, 10 0.1, 11 12.9 (reads the FTO slice of 111 bigWigs from recount3; the known "parallel calls did not deliver" warning appeared and the script's one-at-a-time retry filled the gaps), 12 1.4.
- **Reproducibility:** 92 of the 97 committed CSV tables, 29 of the 38 figures and 9 of the 11 per-script session info files came back byte for byte identical. The differences:
  - **The Session 2 QC outputs (5 tables, 8 figures).** `03_qc.R` read only `main_cohort` samples. That was 277 in Session 2, but after BA2294R was dropped in Session 3 a rerun used 276, so the sex check no longer showed the mismatch that was the reason for dropping it. Session 3 noted that the QC files hadn't been rerun, but not that a rerun would change them. **Fix:** `03_qc.R` now checks the cohort as it was before QC exclusions (main cohort plus the one `QC_excluded` sample). With that, all 13 QC files come back identical. No analysis uses anything from 03, so nothing else changes.
  - `figures/11_fto_window_tests.png`: the two legend groups came out in the other order. Same data, same table; the committed figure was kept.
  - Session info for 08 and 12: same package versions, only the load order and extra packages loaded because this run had to download (08) or rebuild the quartiles from the counts (12).
  - `results/sessionInfo.txt` isn't written by any script: it's the Session 1 setup snapshot, kept as history.

*Final pass* (all fixes in, a second fresh clone with every output deleted, one uninterrupted run):
- **All 13 scripts ran without errors in 37.5 minutes** on a 4-core cloud machine (`results/run_all_timings.csv`): 01 0.5, 02 0.0, 03 0.6, 04 3.3, 05 2.8, 06 0.4, 06b 1.8, 07 4.1, 08 9.6, 09 0.5, 10 0.1, 11 12.6, 12 1.3 min. The two scripts that download TCGA data (08 from GDC, 11 from recount3) take about 60% of the time, and their speed depends on those servers: 08 took 15.8 min in the first pass.
- **All 97 committed CSV tables came back byte for byte identical**, the QC tables included. 37 of 38 figures were identical; the one exception is the legend order in `11_fto_window_tests.png` again. The site data (`docs/data/genes.json`, the 10 site figures) were identical too. Session info files differ only in whether `curl` was loaded (same package versions).
- **Nothing failed.**

**Key numbers**
- Gene lookup: 19,654 genes; 17,681 have a TCGA result and 1,973 show "not tested in TCGA" (no matching ID in GENCODE v36, or too few reads for TCGA's filter). 3,265 genes with a TCGA result carry a different symbol there (DUSP27 is STYXL2); the page says so under the table. `docs/` is 8.4 MB.
- Phone check (Chromium, 390 px wide) on HOXA9, DUSP27, SPON1 (not in TCGA), IGF1 (in neither model), TSPAN6 and FTO: page width 390 = screen width (no sideways scrolling), the chart is 358 px, exactly the column width, and the table fits in the same 358 px. Same at 1280 px. No console errors.
- `renv.lock`: 127 packages. A test restore of three packages into an empty library (two CRAN, one Bioconductor) installed the locked versions.

**What I should understand**
- *Why a clean run matters.* Committed results only prove the code worked once, on one machine, in whatever order things happened. Deleting every output and rebuilding from the scripts alone is the only way to know that the scripts, not leftover files, produce the results. It found one real gap (the QC files) that eleven sessions of normal work didn't.
- *Byte-for-byte identical* is a strong result: the same seed, the same package versions and the same data give exactly the same numbers, down to the last digit and the last pixel of most figures.
- *What renv does.* `renv.lock` is a list of every package with its exact version and where it came from. `renv::restore()` reads it and installs those versions into a library for this project only, so a future R or package update can't silently change the results. The lockfile doesn't contain the packages themselves; restore downloads them again, which is why it needs the internet and can be slow when packages compile from source.
- *Why the TCGA column says "not tested" rather than "not significant".* A gene missing from TCGA has no result at all, which is different from being tested and not changed. Most missing genes are lowly expressed ones that didn't pass TCGA's low-count filter.

**Open questions**
1. The README placeholders (Summary, Background, Question and hypothesis, Interpretation, Limitations, Next steps, AI use) and the overview summary box on the web page are yours to write. The updated candidate list at the top of this file is meant as raw material for Limitations and Next steps.
2. GitHub Pages: once this pull request is merged and the repo is public, the steps in Session 11 switch it on.
3. A full `renv::restore()` on a fresh machine hasn't been done (it compiles about 127 packages). Worth doing once if anyone else will rerun this.

**Deviations**
- *Extra fixes found by the clean run, not asked for:* `03_qc.R` now QCs the pre-QC cohort (277), and `08_tcga_replication.R` retries GDC downloads for longer. Both only change how the scripts run; no analysis result changed (checked byte for byte).
- *The clean run was stricter than "a fresh checkout":* it also deleted every committed output, so cached lookups (Ensembl chrY list, van Galen genes, FTO-locus genes, the site quartiles) were rebuilt from their sources.
- *Packages installed:* `cloud_setup.sh` hadn't fully run in this container (pROC, survival, recount3 and rtracklayer were missing), so it was run first; it now also installs jsonlite, tidyr and renv. BiocManager and BiocVersion were installed from r2u too, because renv needs them to record Bioconductor packages.
- *`renv.lock` from an explicit package list* (`setup/renv_snapshot.R`) rather than renv's code scan, which misses apeglm. The project isn't switched to an renv library: scripts keep using the normal R library, so `cloud_setup.sh` still works as before. clusterProfiler and org.Hs.eg.db are installed by `cloud_setup.sh` but no script uses them, so they aren't in the lockfile.
- *README edits beyond Results:* the Data section's "Please cite the Beat AML papers" list had picked up three papers that aren't Beat AML papers (TCGA 2013, Pei 2020, Schoenfeld 1983); they're still in References, but the citation list now has only Bottomly 2022 and Tyner 2018. Added a TCGA-LAML data paragraph, three Beat AML files missing from the file table (cell-type scores, drug AUC, drug families), van Galen et al. 2019 to References, and put Wilks et al. in alphabetical order. The sections you're writing weren't touched.
- *Lookup wording:* the call badges are shortened to "Higher", "Lower" and "Not changed" so two cohorts fit side by side on a phone; a line above the table says what they mean. The lookup footer now credits TCGA-LAML as well.
- *Author line* is plain text without "By" in front, exactly as you wrote it.
- *Limitations and next steps* are a new list near the top of this file, rather than edits to the Session 5 list, which is kept as it was with a pointer to the new one.

**Review fix (after the session, before merge)**
- *"Every TCGA sample is bone marrow" wasn't supported.* The README, the lookup page and a comment in `08_tcga_replication.R` said it, but the same script keeps samples whose GDC type is "Primary Blood Derived Cancer - Peripheral Blood" (the one label GDC gives every TCGA-LAML tumour sample), and GDC's AML case form accepts either bone marrow or blood. So the real source of each TCGA sample isn't recorded per sample. The wording now says what we know: GDC gives every sample the same specimen type, so there's nothing to adjust for. No result changes. If some TCGA samples were blood and others marrow, that would add unexplained noise, which makes replication harder, not easier; worth one line in Limitations.

**GitHub username change (2026-10-27, after Session 12)**
- The GitHub account was renamed from Beckyzaza to nutthapat-sumanont, so the name matches the author line. GitHub redirects the old repository URLs (web and git), but not the old profile page or Pages sites, so every link in `docs/` and `CLAUDE.md` now uses the new name. The project site will be at https://nutthapat-sumanont.github.io/npm1-aml-transcriptomics/ once the repo is public and Pages is on.

## Session 13 (2026-10-28, optional): can a small gene panel predict NPM1 status? (`scripts/13_classifier.R`)

**Headline.** Yes, and it holds up in a second cohort. A LASSO logistic regression on Beat AML expression keeps 33 genes and has a nested cross-validated ROC AUC of 0.985. Locked and tested once in TCGA-LAML, it scores AUC 0.996 (95% CI 0.989 to 1.000) and calls 108 of 111 patients correctly. HOXA9 + CD34 alone get most of the way (CV AUC 0.950, TCGA 0.966) but are clearly worse (TCGA paired DeLong p = 0.046; 8 wrong calls vs 3). Five genes already reach a CV AUC of 0.976, and the curve flattens at about 10.

**What we did, step by step**
1. **Expression.** The 276 main-cohort samples, the same low-count rule as `04_deseq2.R` (>= 10 reads in >= 100 samples, 19,398 genes). Kept only genes with an Ensembl match in TCGA (18,693), so the locked model could be applied there, and removed the 25 male-specific chrY genes and XIST, for the same reason as before enrichment (sex is unbalanced, 64% vs 41% female). **18,668 candidate genes.** One blind VST (it never sees NPM1 labels), done step by step so its two learned parts, the size-factor reference and the dispersion trend, could be saved and reused on TCGA.
2. **Nested cross-validation.** Outer loop: 5 folds, stratified by NPM1, repeated 10 times with different splits (50 outer fits). Inner loop: inside each outer training set, `cv.glmnet` with 10 stratified folds picks the penalty, lambda.1se (the sparsest model within one standard error of the best cross-validated deviance). The model then predicts the outer test fold it has never seen. glmnet standardizes each gene within the training set, so the test fold doesn't affect the scaling either. Also recorded: lambda.min, models capped at 1, 2, 3, 5, 10 or 20 genes, and how often each gene was picked.
3. **Final model and lock.** The same recipe on all 276 samples (seed 2026), plus a plain logistic regression on HOXA9 + CD34. Both written to `results/classifier_locked_model.csv` (coefficients plus each gene's Beat AML mean and SD), the VST parts to `data/classifier_vst_reference.rds`, then **committed and pushed (`35d98a2`) before any TCGA expression was read**.
4. **One test in TCGA-LAML** (111 main-cohort patients, 31 NPM1-mutated; cohort from Session 7), with the scaling set out below.
5. **Figure:** `figures/13_classifier_roc.png`, cross-validated ROC curves in Beat AML (one thin line per repeat) and the locked-model ROC in TCGA, both models, with a zoom on the top-left corner.

**How TCGA was put on Beat AML's scale (fixed before looking at TCGA)**
- *Step (a), Beat AML's own VST.* TCGA size factors are median-of-ratios against Beat AML's per-gene geometric means (median 1.03, range 0.59 to 1.58), and the VST uses Beat AML's dispersion trend. A given normalized count therefore becomes exactly the VST value it would have in Beat AML. (Checked on toy data: with the trend and size factors fixed, each sample's VST depends only on that sample.) Refitting a VST on TCGA would give a slightly different ruler.
- *Step (b), per-gene rescaling.* Beat AML and TCGA were counted with different pipelines and annotations (Ensembl 75 on GRCh37 vs STAR with GENCODE v36 on GRCh38), so a gene can sit at a different level for purely technical reasons. For each model gene, TCGA's values were shifted and stretched so their mean and SD across the 111 TCGA samples match Beat AML's. No labels are used.
- *Why it matters.* A logistic model adds up weight x expression and compares the total with a cut-off. If a gene runs 1 unit higher in TCGA for technical reasons, every TCGA sample gets pushed the same way. The ranking of samples (and so the AUC) barely changes, but the calls at the cut-off do. Before rescaling, the model genes were shifted by 0.03 to 2.75 VST units (median 0.23) and their SDs were 0.59x to 1.28x Beat AML's.

| Model in TCGA | Scaling | AUC (95% CI) | Sensitivity | Specificity | Correct |
|---|---|---|---|---|---|
| LASSO, 33 genes | rescaled (main) | **0.996 (0.989 to 1.000)** | 30 of 31 | 78 of 80 | **108 of 111 (97.3%)** |
| LASSO, 33 genes | VST only | 0.994 (0.986 to 1.000) | 30 of 31 | 78 of 80 | 108 of 111 |
| HOXA9 + CD34 | rescaled (main) | **0.966 (0.934 to 0.997)** | 29 of 31 | 74 of 80 | **103 of 111 (92.8%)** |
| HOXA9 + CD34 | VST only | 0.966 (0.934 to 0.997) | 23 of 31 | 76 of 80 | 99 of 111 |

  For the LASSO model the per-gene shifts happen to cancel out (together they move the log-odds by -0.07), so rescaling changes nothing. For HOXA9 + CD34 they don't: CD34 runs 0.96 units higher in TCGA (mostly technical; TCGA's smaller share of NPM1-mutated patients explains only a little of it), which pushes NPM1-mutated samples towards "wild-type", and sensitivity drops from 29 to 23 of 31. Same AUC, very different calls. That's the case rescaling is for. Calls use a probability of 0.5, not tuned.

**Key numbers**

*Nested CV in Beat AML* (AUC from each repeat's out-of-fold predictions; mean, with the range over 10 repeats; calls at 0.5, averaged over repeats):

| Model | CV AUC | Genes per fit | Sensitivity | Specificity | Accuracy | AUC on its own training data |
|---|---|---|---|---|---|---|
| LASSO, lambda.1se (main) | **0.985** (0.984 to 0.987) | median 29 (20 to 42) | 95.9% | 98.5% | 97.6% | 0.9998 |
| LASSO, lambda.min | 0.987 (0.983 to 0.989) | median 47 (36 to 59) | 96.3% | 98.5% | 97.7% | not computed |
| HOXA9 + CD34 | **0.950** (0.948 to 0.952) | 2 | 82.7% | 92.5% | 88.9% | 0.954 |

*How many genes does it need?* (LASSO path capped at k genes, nested CV)

| At most | 1 | 2 | 3 | 5 | 10 | 20 |
|---|---|---|---|---|---|---|
| CV AUC | 0.922 | 0.966 | 0.971 | 0.976 | 0.983 | 0.984 |

  A LASSO-chosen pair (0.966) already beats the hand-picked HOXA9 + CD34 (0.950). Most of the gain is in the first 5 genes; after 10 it's flat.

*The final model* (`results/classifier_final_model.csv`): **33 genes**, 14 higher and 19 lower in NPM1-mutated AML; 24 protein-coding, 9 lncRNA, antisense or pseudogene. Largest weights (log-odds per Beat AML SD): HOXB-AS3 +0.63, NPTX1 +0.57, WNT7B +0.57, MIR503HG -0.53, HIPK2 +0.32, BAALC -0.30, AC004540.4 +0.19, PBX3 +0.16, CCDC74A +0.15, RP11-578F21.12 -0.14, CD34 -0.12, MLLT3 -0.12. The first genes to enter as the penalty is relaxed: WNT7B, CD34, HOXB-AS3, PBX3, MIR503HG.
- 21 of the 33 are significant in the Session 3 DESeq2 model and 8 are in its top 50, but 7 rank below 1,000 (HIPK2 1,246; FNBP1L 7,026). LASSO picks genes that add information the others don't carry, not simply the most significant ones.
- HOXA9 and MEIS1 aren't in the model. They're strongly correlated with HOXB-AS3, PBX3 and each other, and LASSO tends to keep one gene from a correlated group.
- *Stability:* 142 different genes were picked at least once across the 50 outer fits. HIPK2, MIR503HG and WNT7B were picked every time, and 21 genes in at least half (`results/classifier_cv_selection_frequency.csv`).
- *Sex genes:* with the 25 chrY genes and XIST offered too (a check only), the final model picks none of them.

*TCGA errors:* LASSO calls TCGA-AB-2851 and TCGA-AB-2873 NPM1-mutated, the same two wild-type patients that scored NPM1-like on the Session 7 signature score, and misses one mutated patient (TCGA-AB-2992). HOXA9 + CD34 also calls those two mutated, plus four more wild-type patients, and misses two mutated ones (TCGA-AB-2839, 2871).

**What I should understand**
- **Overfitting.** With 18,668 genes and 276 patients there are far more knobs than examples, so a flexible model can learn the noise in this particular set of patients along with the real signal. It then looks better on the data it was fitted on than on new data. Here that shows directly: the 33-gene model scores AUC 0.9998 on its own training data but 0.985 on patients it hasn't seen. The two-gene model has almost no room to overfit (0.954 vs 0.950). The LASSO penalty fights overfitting by forcing most weights to exactly zero; cross-validation measures how much is left.
- **Why nested.** Choosing lambda is also fitting: we try many values and keep the best one. If the same folds both choose lambda and report the AUC, the winner's score is flattered by luck. Nested CV keeps a separate outer test fold that plays no part in either the weights or the lambda, so the outer AUC is an honest estimate of what the whole recipe (gene filter, penalty choice, fit) does on new patients from the same source. Repeating the split 10 times shows the estimate barely depends on which patients land in which fold (0.984 to 0.987).
- **Why the TCGA number is the one that counts.** Cross-validation is honest only about new patients *from Beat AML*: same hospitals, same lab, same pipeline, same annotation. A real test asks whether the model works somewhere else, where none of that is shared. Choices made while looking at Beat AML (the filters, the lambda rule, rerunning the script) can also leak a little optimism into the CV number, however careful we are. TCGA was never touched until the model was locked and pushed, and it was tested once. So 0.996 is the result to quote, with its confidence interval.
- **Why TCGA scoring higher than CV isn't a warning sign.** With 31 NPM1-mutated patients, one or two samples move the AUC a lot (95% CI 0.989 to 1.000), so 0.985 and 0.996 aren't really different. TCGA is a single centre, and Session 7 already suggested its data are less noisy than Beat AML's multi-centre data. What matters is that performance didn't drop.
- **Why expression predicts NPM1 so well.** The NPM1 expression signature is one of the strongest in AML (Session 3, 1,019 genes; Session 7, AUC 0.99 for a 96-gene score). So a high AUC is expected. The panel confirms that the signal is easy to read and travels between cohorts. It isn't new biology, and it isn't a substitute for the DNA test, which is cheap and definitive.
- **What "the panel" means.** There are many near-equivalent panels, because many genes carry the same information. The 33 genes are one good choice. Reading meaning into a single gene's weight (why NPTX1 and not MEIS1?) is risky; the stable core (WNT7B, MIR503HG, HIPK2, PBX3, HOXB-AS3, BAALC, CD34, MLLT3) is the safer thing to describe.

**Open questions**
1. The scientific choices below were made without stopping to ask (see Deviations). Do you approve them, or should any change? Rerunning takes about 4 minutes, but any change would mean the TCGA test is no longer a first look.
2. TCGA-AB-2851 and 2873 again look NPM1-mutated, now from a second, independent method. A missed NPM1 mutation, or NPM1-like AML without it? And TCGA-AB-2992 (NPM1-mutated, called wild-type): an unusual mutation type, low VAF, or a subclone?
3. A single-sample version that doesn't need a whole cohort for rescaling (for example gene pairs or rank-based scores).
4. A third cohort (for example Leucegene), and samples outside de novo AML at diagnosis (secondary AML, relapse).

**Deviations**
- *Scientific choices made without asking first* (CLAUDE.md asks me to stop before thresholds). The prompt set the method (LASSO, nested CV, test once on TCGA), so I went ahead and list the rest here for approval: main cohort only (276); candidate genes = the `04_deseq2.R` low-count rule, an Ensembl match in TCGA, no male-specific chrY genes or XIST; lambda.1se rather than lambda.min (the aim was a small panel; lambda.min is reported too); 10 x 5-fold outer and 10-fold inner CV; binomial deviance for choosing lambda; probability 0.5 for calls; per-gene mean and SD rescaling for TCGA.
- *The VST and the gene filter were fitted once on all 276 samples*, not inside each outer fold. Neither uses NPM1 labels, so no answer leaks into the CV; it is a small departure from refitting everything inside each fold.
- *The TCGA test.* The model was locked and pushed (`35d98a2`) before TCGA expression was read; TCGA was then scored once. The script was rerun three times afterwards (figure layout and a zoom panel, CV calls and gene entry order, the training AUC). Each rerun reproduced `results/classifier_locked_model.csv` byte for byte, so the TCGA numbers never changed. The "VST only" comparison was written into the script before the first TCGA run.
- *Extra outputs not asked for:* lambda.min, the capped-size models, selection frequency, the sex-gene check, the training AUC, the per-gene scale shifts (`results/classifier_tcga_scale_shift.csv`), per-patient predictions for CV and TCGA.
- *Figure:* two panels (full curves and a zoom on the top-left corner) because all four curves sit in the corner; still one figure. Brackets are the range over CV repeats for Beat AML and the DeLong 95% CI for TCGA.
- *`run_all.R` runs 13 before 12*, out of number order, because `12_build_site.R` copies its figure into `docs/figures/`. Rebuilding the site changed only the build date in `docs/data/genes.json`.
- *`data/` rebuilt:* `01_download.R`, then `08_tcga_replication.R`, which needed five runs because GDC dropped single files (two count files, one mutation file) on four of them; each run kept the files already checked. Every table and figure 08 rewrote was byte for byte identical to the committed ones; its sessionInfo file differed only in load order and was left as committed.
- *Packages:* glmnet 5.1 from r2u, added to `setup/cloud_setup.sh` and `setup/renv_snapshot.R`; `renv.lock` now lists 131 packages (glmnet plus foreach, iterators and shape; nothing else changed). BiocManager and BiocVersion were installed from r2u so renv could write the lockfile, as in Session 12.

**Review (after the session, before merge): choices approved**
- All five choices listed in Deviations are approved as they stand: the candidate-gene filter (low-count rule, an Ensembl match in TCGA, no male-specific chrY genes or XIST), lambda.1se, 10 x 5-fold outer with 10-fold inner CV, a 0.5 cut-off, and the per-gene TCGA rescaling. None of them used NPM1 labels outside the training folds, the locked model file is byte for byte the one committed in `35d98a2` before TCGA was read (a later commit only added an `entry_order` column to `classifier_final_model.csv`; every coefficient is unchanged), and the main result doesn't depend on the rescaling (VST only: AUC 0.994, the same 108 of 111 calls). Rescaling matches TCGA's mean and SD to Beat AML's, so it also absorbs part of the real difference in NPM1 share (28% vs 36%); that's why the VST-only row stays in the table. No rerun needed.

**Number check (2026-10-28, found by Session 14)**
- Three numbers in the write-ups didn't match the committed tables, all rounding-level: the primitive score vs NEK10/FTO/USP44 score Spearman is 0.905 (`results/subgroup_primitive_committed_scores.csv`), so 0.90, not 0.91 (the Session 8 entry above says "0.91 (unchanged)"; left as written, as a log); the median FTO exon 1-8 coverage in the 6 FTO-high TCGA samples is 12.8 (`results/fto_locus_per_sample.csv`), not 12.9 (Session 10 table); and `docs/results.html` still said "About 40% (37 of 100)" from the old 39 / 61 split. README, `docs/results.html` and the Results at a glance table now use 0.90, 12.8 and "more than a third". No analysis changed.

## Session 14 (2026-10-28, optional): figures and tables for a short paper (`scripts/14_paper_figures.R`)

**Headline.** Four multi-panel figures (PDF and 300 dpi PNG in `figures/paper/`), one supplementary workbook (`results/paper/supplementary_tables.xlsx`) and draft figure legends (`results/paper/figure_legends.md`), all built from tables already in `results/`. No new analysis, and no file in `results/` or `figures/` outside the two new `paper/` folders changed.

**What we did, step by step**
1. **Proposed a layout** (`results/paper/figure_plan.md`, committed and pushed before building) and stopped for approval. Your answers: subgroups in dark and light orange (light points get a thin darker outline); Figure 2D solid thin lines for Beat AML CV (one per repeat), thick dashed for TCGA, black = LASSO, grey = HOXA9 + CD34, AUC in the legend and a zoom inset; the PCA shows all 277 samples with BA2294R marked; keep the volcano; add the full TCGA DESeq2 table as a sheet; reword the Figure 4 point (below).
2. **Wrote `scripts/14_paper_figures.R`.** One style everywhere: Liberation Sans (Arial metrics), 7 to 8 pt text, bold panel letters A, B, C..., 180 mm wide, the project colours (NPM1-mutated `#D55E00`, KMT2A-rearranged `#0072B2`, other AML / wild-type grey, up / down genes orange / blue). It reads only `results/` (no `data/` download) and runs in about 0.4 minutes.
3. **Built in checks.** Every number printed on a figure is compared with LEARNING.md, and the script stops if one doesn't match. Curves redrawn from saved values (ROC curves from the saved CV and TCGA predictions, Kaplan-Meier curves and Cox HRs from `results/survival_beataml.csv`, the correlations in Figure 2) are recomputed and must equal the saved tables to within 1e-8. They all did. The checks found four places where LEARNING.md had rounded a number differently from the committed table (see Deviations).
4. **Wrote the workbook.** A README sheet (what each sheet is, its source file, session, size; then what every column means, 270 descriptions) and 29 sheets, one per source table, numbered S1 to S12 in the groups of the plan. The script stops if a column has no description. Cells are only *displayed* rounded (0.000, or 0.00E+00 for p-values); the stored values are the CSV values. Read back, 5 sheets (including the two largest, the Beat AML and TCGA DESeq2 tables) are identical to their CSVs.
5. **Drafted the legends** with numbers from this log only.
6. **Reproducibility.** `scripts/run_all.R` now runs 14 last; openxlsx added to `setup/cloud_setup.sh` and `setup/renv_snapshot.R`; `renv.lock` now lists 133 packages (openxlsx 4.2.9 and its dependency zip added; no other version changed).

**The four figures (final points)**

| Figure | Panels | Point |
|---|---|---|
| 1 | PCA (277), volcano, gene-set NES bars, HOXA9 / MEIS1 in three groups | NPM1 status is the largest structured signal; its HOX-centred signature (HOX/MEIS1/PBX3 up, CD34 down) reproduces the Verhaak signature and is shared with KMT2A-rearranged AML |
| 2 | Cell-maturity sensitivity, Beat AML vs TCGA fold changes, TCGA signature score, classifier ROC | Adjusting for cell maturity barely changes the signal, and both the fold changes and a locked Beat AML classifier carry over to TCGA-LAML |
| 3 | Heat strip with mutation tracks, primitive score vs core score, shared vs subgroup-specific genes, FTO locus per patient in TCGA | A primitive-like subgroup (37 of 100) switches on NEK10, USP44 and IFEX9 on top of the shared HOX programme, with a different co-mutation pattern; it matches the Mer et al. primitive and Arza-Apalategi et al. IFEX9-high groups |
| 4 | Drug volcano, subgroup drug forest plot, survival by NPM1 x FLT3-ITD, survival high vs low | NPM1 status alone barely changes ex vivo drug response; for survival, the benefit sits in NPM1-mutated patients without FLT3-ITD (HR 0.41, 0.25 to 0.67), while NPM1 alone is borderline (HR 0.70, p = 0.06) |

**Key numbers**
- 4 figures, 16 panels; `figures/paper/` 4.2 MB. The workbook is 5.7 MB (29 tables plus README).
- Rerunning the script gives byte-for-byte identical PNGs. The PDFs and the workbook carry a creation time, so they differ on every run while their content stays the same.
- Corrected number: **primitive score vs core score Spearman 0.90** (0.9048 in `results/subgroup_primitive_committed_scores.csv`), not 0.91.

**What I should understand**
- *Why the figures are drawn from `results/`, not `data/`.* Anyone can rebuild them in under a minute without downloading 1 GB of raw data, and the checks tie each figure to the reported numbers. The price: a few plots in earlier sessions were drawn straight from raw data (the FTO coverage track, the per-sample venetoclax scatter, the GSEA running-score curves) and can't be redrawn this way, so those panels show the same result in another form.
- *Rounding once.* 0.9048 rounds to 0.90. Rounding to three places first (0.905) and then to two (0.91) moves it. Always round from the full-precision value, and only once. The automatic checks are what caught it.
- *Labels by name, not by position.* Two bugs during the build came from the same mistake: a legend or table label list matched to groups by position, not by name. The Figure 4C numbers-at-risk rows were labelled in the wrong order, and the Figure 3C legend called the "mostly high" colour "shared". The data were right, only the labels were wrong, which is the dangerous kind of bug because the figure still looks plausible. Both are fixed by naming every label vector.
- *Display format vs value in Excel.* A cell can show 0.000 while holding 0.000123456. The workbook keeps full precision so anyone can recompute from it.
- *Colour as meaning.* Orange always means NPM1-mutated (dark orange = primitive-like, light orange = committed-like), blue KMT2A-rearranged, grey wild-type / other AML. That's why the drug classes (which used orange and blue in Session 8) and the four survival groups (blue for NPM1-mut / ITD-pos in Session 9) were redrawn: in 4C, colour is NPM1 and line type is FLT3-ITD.

**Open questions**
1. The legends are drafts. Word limits depend on the journal; the "What I should understand" parts of the legends (for example why MEIS1 is partly circular) could move to the main text.
2. ~~The 0.91, the 12.9 and "About 40% (37 of 100)" in README.md and `docs/results.html`.~~ Fixed on main in `b959209` (0.90, 12.8, "more than a third", also in the Results at a glance table; see the Number check note under Session 13) and merged into this branch before the pull request was merged. The Session 10 exon 9 median (87, table 87.6) wasn't changed; it isn't used anywhere outside that entry.
3. If a reviewer wants the FTO coverage track or the venetoclax scatter, they'd need `data/` (or 09 changed to save per-sample AUCs, which is a change to analysis code).
4. The summary, background and interpretation paragraphs of the paper itself are still yours to write.

**Deviations**
- *Numbers in this log that don't match the committed tables* (found by the checks; no result changed, earlier entries left as they were):
  - Primitive score vs core score: Sessions 5 and 8 say Spearman 0.91, the table says 0.9048. The figure and legend say 0.90. (README, `docs/results.html` and the Results at a glance table were corrected on main in `b959209`, merged into this branch.)
  - FTO-high medians in Session 10: exons 1-8 are 12.82 (log says 12.9), exon 9 87.6 (log says 87). Neither is printed on Figure 3D, and the legend doesn't quote them.
  - TET2 in the low group is 7 of 61 = 11.5%, written 11% in Session 8; `sprintf` rounds it to 12%. The Figure 3A track labels show counts (12/36 vs 7/61) instead of %, so the figure and the legend (33% vs 11%) can't disagree.
- *Supplementary sheets: one per source table* (S4a, S4b, ...) rather than several tables stacked in one sheet, so each column name has one meaning in the README. The numbering follows the plan's groups.
- *Figure 3B* plots the primitive score against the core score (the plan said primitive vs committed score), so the panel shows the reported Spearman; the Mer et al. call is the point shape.
- *Figure 1A* axis titles give PC1 19.7% and PC2 13.0% from this log, because the % variance was never saved in `results/`.
- *Figure 4A* points aren't coloured by drug class (Session 8's palette used the NPM1 orange and KMT2A blue); the classes are in sheet S10a. *Figure 4C* uses colour for NPM1 and line type for FLT3-ITD. *Figure 4D*'s light orange curve gets a thin darker outline like the points.
- *Figure 1C* shows NES bars (the running-score curves need `data/`), and the GO terms are the top 5 main collapsed terms each way by NES, a rule fixed in the plan before plotting.
- *Plain-text axis titles* ("-log10 FDR") instead of plotmath, because plotmath draws the minus sign from the symbol font, which embedded a second font (Inter) in the PDFs. All four PDFs now use Liberation Sans only.
- *Setup in this container:* `cloud_setup.sh` hadn't run (survival, pROC, renv missing), so it was run first; BiocManager and BiocVersion were installed from r2u so renv could write the lockfile, as in Sessions 12 and 13. The repo was cloned fresh; `data/` wasn't needed.
- *`run_all.R --from 14`* was used to test the new entry; it rewrote `results/run_all_timings.csv`, which was restored from git so the file keeps the Session 12 clean-run record.
- *`results/paper/figure_plan.md`* is kept as the approved plan with a status line; the changes from it are the ones listed here.
- *Extra output:* `results/sessionInfo_14_paper_figures.txt`, and one line in the CLAUDE.md decisions list (not asked; earlier sessions did the same) with the paper colours and the 0.90 correction. This session's own commits don't touch README or `docs/`; the README and `docs/results.html` changes in the branch come from merging main (`b959209`).
- *Merged main into the branch* (`git pull origin main`) before the pull request was merged. The only conflict was at the end of LEARNING.md, where main added the Number check note under Session 13 and this branch added the Session 14 entry; both kept, Number check first.

## Session 15 (2026-12-11, v2): a leukaemic stem cell score and survival (`scripts/15_lsc17_survival.R`)

**Headline.** The published LSC17 score (Ng et al., *Nature* 2016) picks out patients who die sooner, in Beat AML and again in TCGA-LAML, but most of what it knows is already in the genetic risk group. Also new: a short README for a 3-minute read, the old README kept whole as `REPORT.md`, and `INTERVIEW_GUIDE.md`. All on branch `v2-lsc17-survival`, not merged.

**What we did, step by step**
1. **Picked a fair test.** A published score with fixed genes and weights, so nothing is fitted to our data. The 2016 weights were checked against the table in Vasseur et al. (*Blood Advances* 2023). All 17 genes match by Ensembl ID, including the renamed KIAA0125/FAM30A, NGFRAP1/BEX3, GPR56/ADGRG1 and C19orf77/SMIM24.
2. **Scored Beat AML.** Blind VST of the 276 main-cohort samples (genes with at least 10 reads in at least 100 samples, the 17 always kept), score = weighted sum, split at the cohort median as Ng et al. did, and also used per 1 SD.
3. **Sanity checks before survival.** Score higher in adverse risk and lower in NPM1-mutated AML (a CD34-low disease). Both passed in Beat AML.
4. **Survival** with the Session 9 definitions (275 patients, 133 deaths): Kaplan-Meier, then Cox models adding age, then the ELN 2017 risk group (favorable, intermediate, adverse only), then NPM1-mutated patients only.
5. **Repeated it in TCGA-LAML.** GDC STAR counts for the 111 Session 7 main-cohort patients, VST with the same rule scaled to 31 samples, overall survival from cBioPortal `laml_tcga_pub` (75 deaths), and TCGA cytogenetic risk in place of ELN 2017 (TCGA has no ELN 2017 call).
6. **Linked it to the NEK10/FTO/USP44 subgroup** (Beat AML only).
7. **Rewrote the docs.** New short README, `REPORT.md` (the old README plus a Session 15 section), `INTERVIEW_GUIDE.md`.

**Key numbers**

| | Beat AML | TCGA-LAML |
|---|---|---|
| Patients, deaths | 275, 133 | 111, 75 |
| Score vs risk group (Spearman) | 0.65, p = 3e-32 | 0.61, p = 2e-12 |
| NPM1-mutated vs wild-type (median diff, SD units) | -0.63, p = 1e-4 | -0.30, p = 0.41 |
| 3-year OS, high vs low half | 33% vs 55% (log-rank p = 0.0005) | 19% vs 49% (p = 0.0007) |
| Median OS, high vs low | 13.8 months vs not reached | 11.0 vs 30.6 months |
| HR high vs low | 1.84 (1.30 to 2.61) | 2.19 (1.38 to 3.48) |
| HR per SD | 1.38 (1.17 to 1.63) | 1.66 (1.31 to 2.10) |
| + age | 1.34 (1.12 to 1.61) | 1.43 (1.11 to 1.84) |
| + age + risk group | 1.16 (0.92 to 1.48), p = 0.21, n 261 | 1.28 (0.94 to 1.74), p = 0.11, n 109 |
| Harrell's C, age + risk without vs with score | 0.718 vs 0.717 (LRT p = 0.21) | 0.714 vs 0.726 (LRT p = 0.11) |
| NPM1-mutated only, + age | 1.70 (1.21 to 2.39), n 100, 44 deaths | 2.39 (1.20 to 4.74), n 31, 22 deaths |
| NPM1-mutated only, + age + FLT3-ITD | 1.32 (0.88 to 1.97) | 3.45 (1.52 to 7.83) |
| Proportional hazards p (score term) | 0.06 | 0.02 |

- Genes that move the score most in Beat AML: DNMT3B, CD34, NGFRAP1 (BEX3), GPR56 (ADGRG1).
- Not higher in the primitive-like NEK10/FTO/USP44-high group (median 0.79 vs 0.96, Wilcoxon p = 0.02; Spearman with the core score -0.07).

**What I should understand**
- *A fixed score is a fair test.* If I had picked genes that predict survival in Beat AML and then tested them on Beat AML, they would look better than they are (overfitting). A score fixed in 2016 can't be tuned to our data.
- *"Predicts survival" vs "adds to what we know".* The score clearly separates good and bad outcomes. But doctors already have the genetic risk group, and the two overlap a lot (correlation about 0.6). The useful question is whether the score adds anything on top, and here the answer is "a little, not clearly".
- *Replication is the strongest evidence in this session.* Same direction, similar size, different hospital, different machines, different survival source.
- *Small subgroups give wild numbers.* The TCGA NPM1-mutated HR of 3.45 comes from 22 deaths and three terms in the model. Its interval runs from 1.5 to 7.8. Don't quote it as a finding.
- *A failed check is still a result.* In TCGA the score is barely lower in NPM1-mutated AML. That's said in the README rather than hidden.

**Open questions**
1. Does the score add to ELN 2022 (not 2017) in a cohort where everyone got intensive chemotherapy, as in Vasseur et al.?
2. Would a version of the score re-weighted for RNA-seq (rather than microarray and NanoString) do better? This would need a separate training cohort to stay fair.
3. Why is the NPM1 difference much smaller in TCGA? Possibly only 31 NPM1-mutated patients, or a different case mix of risk groups.

**Limitations**
- Treatment isn't modelled in either cohort, so this is exploratory.
- The risk group differs between cohorts (ELN 2017 vs cytogenetic risk), so the adjusted HRs aren't directly comparable.
- Proportional hazards is borderline in Beat AML and fails for the TCGA score term, so a single HR is a rough average over time.

**Deviations**
- *Session number.* The prompt for this session didn't give one, so I used 15, the next free number.
- *No approval stops.* CLAUDE.md asks me to check scientific choices with you before acting. This was a background job with no messages until 22 Dec, so I made the choices myself and kept everything on a branch for your review: the median split (Ng et al.'s rule), per-SD scaling, ELN 2017 limited to three levels (dropping unclassified patients), TCGA cytogenetic risk in place of ELN, and the low-count rule scaled to cohort size.
- *Added after seeing results.* The NPM1-mutated + age + FLT3-ITD model was added after the first run, to match the Session 9 convention. It's reported alongside the age-only model, not instead of it.
- *Software.* The r2u server (eddelbuettel.github.io) wasn't reachable, so this session ran on R 4.3.3 with Ubuntu's own packages (DESeq2 1.42.0, survival 3.5-8) instead of the `renv.lock` versions. `renv.lock` wasn't updated. `results/sessionInfo_15_lsc17.txt` records what ran.
- *TCGA came second.* The GDC and cBioPortal servers were blocked at first, so the TCGA part is wrapped so the script still runs without them. Once access was allowed it ran in full; all numbers above are from that run.
- *README split.* The old README became `REPORT.md` (unchanged apart from the new section, its title and intro, the script table row, a software note, references, and the AI use section moved to the README). The new README is about 1,100 words.
- *Not done:* no pull request opened and nothing merged (waiting for your review), `docs/` (the web page) not updated, `run_all.R` not rerun end to end (only script 15 ran; it's listed in `run_all.R` after 14).

