# NPM1-mutated AML: what the mutation does to gene expression

[Nutthapat Sumanont](https://github.com/nutthapat-sumanont), BSc student, The University of Hong Kong. A learning and portfolio project on open data, done in R.

**Project web page:** https://nutthapat-sumanont.github.io/npm1-aml-transcriptomics/ (key figures and a lookup for any gene).

## The question

NPM1 is the most commonly mutated gene in adult acute myeloid leukaemia (AML), found in about a third of cases. In NPM1-mutated AML the HOX genes and MEIS1 are kept switched on by a protein complex that includes menin, and two menin inhibitors (revumenib, ziftomenib) were approved in the US in 2025 for relapsed NPM1-mutated AML. This project asks: **what does an NPM1 mutation do to gene expression at diagnosis, and does that picture fit the idea that NPM1-mutated AML depends on menin?**

## Main findings

Beat AML 2.0, 276 patients with de novo AML at diagnosis (100 NPM1-mutated, 176 wild-type), checked again in TCGA-LAML (111 patients).

1. **1,019 genes differ.** The HOX program (HOXA9, HOXA10, the HOXB cluster, MEIS1, PBX3) is up and stem-cell genes such as CD34 are down. This is the known NPM1 signature (published Verhaak gene set: NES +3.31, FDR 2e-36), which shows the pipeline works end to end.
2. **It holds up.** It survives adjusting for FLT3-ITD and for cell maturity, and a score built only from Beat AML separates NPM1-mutated from wild-type AML in TCGA-LAML with ROC AUC 0.992.
3. **It fits the menin story.** NPM1-mutated and KMT2A-rearranged AML, the two groups menin inhibitors are aimed at, sit at the same high HOXA9 and MEIS1 level in both cohorts.
4. **NPM1-mutated AML is not one disease.** About a third of cases (37 of 100) form a known primitive-like subgroup (Mer et al. 2021). Its "FTO" signal is really IFEX9, a transcript that starts inside FTO (Arza-Apalategi et al. 2023), and in the lab dish its cells are far more sensitive to venetoclax (median AUC 65 vs 204).
5. **New in v2: a stem-cell score and survival.** Patients with a high LSC17 score die sooner in both cohorts, but the score adds little once the standard genetic risk group is known (details below).

![HOXA9 and MEIS1 in NPM1-mutated, KMT2A-rearranged and other AML](figures/05_three_group_hoxa9_meis1.png)

*HOXA9 and MEIS1 are equally high in NPM1-mutated and KMT2A-rearranged AML (median HOXA9 12.2 vs 12.3, p = 0.42); HOXA9 sits about 2.7 log2 units above other AML.*

## New in v2: does a leukaemic stem cell score predict survival?

The **LSC17 score** (Ng et al., *Nature* 2016) adds up the expression of 17 genes that are active in leukaemic stem cells, the few cells that can regrow the leukaemia after treatment, each with a fixed published weight. Because nothing is fitted to our data, it is a fair test. Script: `scripts/15_lsc17_survival.R`.

![Overall survival by LSC17 score in Beat AML and TCGA-LAML](figures/15_lsc17_km.png)

- **High score, shorter survival, in both cohorts.** Split at each cohort's median, 3-year survival is 33% vs 55% in Beat AML (HR 1.84, 95% CI 1.30 to 2.61; 275 patients, 133 deaths) and 19% vs 49% in TCGA-LAML (HR 2.19, 1.38 to 3.48; 111 patients, 75 deaths).
- **Still there after age.** Each 1 SD higher score raises the risk of death by about a third to a half (HR 1.34 in Beat AML, 1.43 in TCGA).
- **But it mostly overlaps with the genetic risk group.** The score is much higher in adverse-risk AML (Spearman 0.65 and 0.61). After adding the risk group the HR falls to 1.16 (0.92 to 1.48) in Beat AML and 1.28 (0.94 to 1.74) in TCGA, and neither is clearly different from no effect. Harrell's C barely moves (0.718 to 0.717; 0.714 to 0.726).
- **Inside NPM1-mutated AML** the score again leans towards worse survival (HR 1.70 per SD after age in Beat AML; 2.39 in TCGA, but only 31 patients there). In Beat AML much of it goes away after adding FLT3-ITD (1.32); in TCGA it doesn't (3.45, 1.52 to 7.83), but 22 deaths is too few to trust that number.

Other cohorts found that LSC17 adds to genetic risk (for example Vasseur et al., *Blood Advances* 2023, against ELN 2022), and both of my cohorts point the same way without reaching it. Likely reasons: fewer patients, treatment isn't modelled, the risk groups already capture a lot, and the score was built on microarray and NanoString data, not RNA-seq. One sanity check didn't repeat: in TCGA the score is only slightly lower in NPM1-mutated AML (p = 0.41). Exploratory, two public cohorts.

## What I did

| Step | Script |
|---|---|
| Download Beat AML 2.0, build the cohort, quality checks | `01` to `03` |
| Differential expression (DESeq2) and gene-set enrichment (fgsea) | `04`, `05` |
| Subgroup inside NPM1-mutated AML, cell maturity | `06`, `06b`, `07` |
| Replication in TCGA-LAML | `08` |
| Drug response, survival, FTO vs IFEX9 | `09` to `11` |
| Web page, NPM1 classifier (LASSO), paper figures | `12` to `14` |
| **v2:** LSC17 stem-cell score vs survival | `15` |

Every decision (filters, model design, thresholds) and every number is logged in [LEARNING.md](LEARNING.md). The full write-up, with methods, all figures and captions, limitations and references, is in [REPORT.md](REPORT.md).

## Main limitations

- Observational bulk RNA-seq: associations, not cause and effect.
- De novo AML at diagnosis only; menin inhibitors are used today in relapsed disease.
- No menin inhibitor in the Beat AML drug panel, so the menin link rests on expression, not response.
- Survival is exploratory: treatment varied too much to model.

## Reproduce

```bash
bash setup/cloud_setup.sh       # Ubuntu 24.04: R and packages (or renv::restore(), see REPORT.md)
Rscript scripts/run_all.R       # whole pipeline, about 40 minutes
```

Raw data are not stored here; `scripts/01_download.R` fetches them. Beat AML 2.0 data are CC-BY-4.0 (Bottomly et al., *Cancer Cell* 2022; Tyner et al., *Nature* 2018).

## AI use

I did this project with Claude (Anthropic), working in Claude Code cloud sessions, as a way to learn RNA-seq analysis on real data. Claude wrote and ran the R scripts, made the figures, and drafted the captions and the written sections of this README, including this one. I set the question and the plan. The repository's `CLAUDE.md` told Claude to stop and ask before every scientific decision (cohort filters, the DESeq2 design, thresholds, the subgroup definition), and I approved or changed each one; the decisions are listed there. Every session ends with an entry in [LEARNING.md](LEARNING.md) explaining what was done, the key numbers and what to understand, which is how I worked through the methods. The choices, and any errors, are mine to answer for.

## Key references

- Ng SWK, Mitchell A, Kennedy JA, et al. A 17-gene stemness score for rapid determination of risk in acute leukaemia. *Nature* 2016;540(7633):433-437. https://doi.org/10.1038/nature20598
- Vasseur L, Fenwarth L, Lambert J, et al. LSC17 score complements genetics and measurable residual disease in acute myeloid leukemia: an ALFA study. *Blood Advances* 2023;7(15):4024-4034. https://doi.org/10.1182/bloodadvances.2023010155
- Verhaak RGW, et al. *Blood* 2005;106(12):3747-3754. https://doi.org/10.1182/blood-2005-05-2168
- Mer AS, et al. *Nature Communications* 2021;12(1):1054. https://doi.org/10.1038/s41467-021-21233-0
- Arza-Apalategi S, et al. *Leukemia* 2023;37(4):901-904. https://doi.org/10.1038/s41375-023-01844-w

All references are in [REPORT.md](REPORT.md).
