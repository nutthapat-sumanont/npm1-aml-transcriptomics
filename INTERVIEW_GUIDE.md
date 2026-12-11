# Interview guide: explaining this project step by step

A plain-English walk-through I can use when someone asks "tell me about your project". Each step has what I did, an everyday example, and the one number to remember. Details are in [REPORT.md](REPORT.md) and [LEARNING.md](LEARNING.md).

## The 30-second version

> AML is a fast blood cancer. About a third of patients have a mutation in a gene called NPM1. I used open RNA-seq data from 276 patients to see which genes behave differently when NPM1 is mutated. About a thousand genes change, led by the HOX genes, which a new class of drugs, menin inhibitors, is designed to switch off. I checked that the result holds in a second, independent cohort, found that NPM1-mutated AML splits into two known subgroups, and in version 2 I tested whether a published stem-cell score predicts survival. It does, but most of that information is already in the standard genetic risk groups.

## Step by step

### 1. The disease and the question

- **AML** (acute myeloid leukaemia): the bone marrow makes too many immature white blood cells that never grow up properly.
- **NPM1** is the most commonly mutated gene in adult AML. The mutation sends the NPM1 protein to the wrong part of the cell.
- In NPM1-mutated AML, a group of genes called **HOX genes** (and their partner **MEIS1**) stay switched on. They are kept on by a protein called **menin**. New drugs, **menin inhibitors**, block menin and switch these genes off.
- **My question:** what does an NPM1 mutation change in gene expression, and does the picture fit the idea that these leukaemias depend on menin?

### 2. The data

- **Beat AML 2.0**: a free, public dataset from a US research group. I used **276 patients** at diagnosis (100 NPM1-mutated, 176 not).
- **RNA-seq** measures which genes are switched on. It reads short pieces of RNA and counts how many come from each gene.
- *Everyday example:* RNA-seq is like counting how many times each word appears in a big pile of shredded books. A word that appears a lot is a gene that's busy.

### 3. Making samples comparable (normalisation)

- Some samples were sequenced more deeply than others, so raw counts aren't fair to compare.
- I used **VST** (variance-stabilising transform), which puts counts on a log2-like scale: 1 unit up means about twice as much.
- *Everyday example:* comparing two shops by total sales is unfair if one shop is twice as big. You compare the share of each product instead.

### 4. Finding the genes that differ (differential expression)

- Tool: **DESeq2**. For each of about 19,000 genes it asks: is this gene higher or lower in NPM1-mutated patients, after allowing for batch, sample type and sex?
- **Fold change:** how much higher or lower. **Adjusted p-value:** how surprising the difference is, corrected for testing 19,000 genes at once.
- *Why correct?* If you flip 20,000 fair coins ten times each, some will land heads nine times out of ten just by luck. Correcting stops me treating lucky coins as real.
- **Number to remember: 1,019 genes changed** (307 up, 712 down).

### 5. Checking the pipeline works (positive controls)

- Before trusting anything new, I checked genes that should come out a known way: HOXA9, MEIS1 up; CD34 down. All passed.
- *Everyday example:* before weighing something important, you put a known 1 kg weight on the scale to make sure it reads 1 kg.
- I also reproduced a published NPM1 gene list from 2005 (Verhaak et al.). That's the strongest sign the pipeline is right.

### 6. Does it hold somewhere else? (replication)

- I repeated the analysis in **TCGA-LAML**, a different hospital, different machines, different software (111 patients).
- A score built only from Beat AML genes told NPM1-mutated from wild-type patients in TCGA almost perfectly.
- *Everyday example:* a recipe that works in your kitchen and then works in a friend's kitchen with a different oven is a good recipe.
- **Number to remember: AUC 0.992** (1.0 would be perfect, 0.5 is a coin toss).

### 7. NPM1-mutated AML isn't all the same (subgroup)

- About a third of NPM1-mutated patients (37 of 100) form a **primitive-like** subgroup that other researchers had already described (Mer et al. 2021). I'm careful to say I found a known group, not a new one.
- In lab tests on patients' cells, this group was much more sensitive to the drug **venetoclax**.

### 8. Survival analysis: the basics

- **Kaplan-Meier curve:** the share of patients still alive over time. Each step down is a death.
- **Censoring:** some patients are still alive at their last check-up. We know they lived *at least* that long, so they count until then and then drop out without counting as a death.
  - *Everyday example:* measuring how long students stay at a school when some transfer away. A student who transferred after two years still tells you they stayed at least two years.
- **Hazard ratio (HR):** how much faster deaths happen in one group. HR 2 means about twice the risk at any moment; HR 1 means no difference.
- **Adjusting (Cox model):** older patients die sooner whatever their genes. If high-score patients were also older, the score could look bad just because of age. Adjusting means comparing patients of similar age.
  - *Everyday example:* ice cream sales and sunburn rise together, but sunshine causes both. Adjusting for sunshine shows ice cream isn't the cause.

### 9. New in v2: the LSC17 stem-cell score

- **What it is:** a recipe from Ng et al. (*Nature* 2016). Take 17 genes that are active in **leukaemic stem cells**, the few cells that can regrow the cancer after treatment, multiply each by a fixed weight and add them up.
- **Why it's a fair test:** I didn't choose the genes or the weights. They were fixed in 2016, so I couldn't tune them to make my data look good.
  - *Everyday example:* testing someone else's exam marking scheme on new exam papers, rather than writing a marking scheme after seeing the answers.
- **Sanity checks first:** the score is highest in the genetically high-risk group and lower in NPM1-mutated AML, which is what biology predicts.
- **Result 1:** patients above the median score die sooner. **3-year survival 33% vs 55%, HR 1.84.**
- **Result 2:** still true after allowing for age (**HR 1.34** for each step up of one standard deviation).
- **Result 3, the honest part:** once I add the standard genetic risk group (ELN 2017), the effect shrinks to **HR 1.16** and is no longer clearly different from no effect. The score and the risk group mostly flag the same patients.
  - *Everyday example:* two thermometers measuring the same fever. The second one agrees with the first, but it doesn't tell you much new.
- **Result 4, the second cohort:** I ran exactly the same recipe in TCGA-LAML. Same picture: **3-year survival 19% vs 49%, HR 2.19**, still there after age (**HR 1.43**), and it shrinks to **HR 1.28** (not clearly different from no effect) after the genetic risk group.
  - *Everyday example:* a recipe that works in your kitchen and also in a friend's kitchen with a different oven. That's much more convincing than one good bake.
- **One thing that didn't repeat:** in TCGA the score was only slightly lower in NPM1-mutated AML (not significant). I say that openly rather than hide it.
- **Why it may differ from the original paper:** Beat AML patients got many different treatments, the genetic risk system I used already includes mutations, and the score was designed on other technologies (microarray and NanoString, not RNA-seq).

## Questions I might get

**"What did you find that's new?"**
Mostly nothing new, and I think that's fine for a first project. The value is that I checked every step: known results came back, the main results replicated in a second cohort, and I tested a published score fairly instead of fitting my own, in two cohorts.

**"Why didn't you build your own survival score?"**
With 133 deaths, a score fitted on the same data would look better than it really is (overfitting). A published, fixed score avoids that.

**"Why split at the median?"**
That's the rule Ng et al. used, so I followed it rather than picking the cut that gives the best p-value. I also report the score as a continuous number, which doesn't need a cut-off at all.

**"Why does the effect disappear after adjusting for genetic risk?"**
Because the score and the risk group are strongly linked (correlation 0.65). High-risk genetic groups tend to have more stem-like leukaemias, so the two carry overlapping information.

**"Is this cause and effect?"**
No. These are associations in observational data. Treatment varied a lot between patients and isn't in the model.

**"What would you do next?"**
Test the score in a bigger cohort where everyone got the same treatment, so treatment can't blur the result, and test whether the two NPM1 subgroups respond differently to menin inhibitors, which is the question most useful for treatment.

**"What did the AI do and what did you do?"**
Claude wrote and ran the code. I set the question, approved every scientific decision (filters, model design, thresholds), and worked through each step in the learning log. I can explain each choice, and the choices are mine to answer for.

## Numbers cheat sheet

| What | Number |
|---|---|
| Patients (Beat AML main cohort) | 276 (100 NPM1-mutated, 176 wild-type) |
| Genes that changed | 1,019 (307 up, 712 down) |
| Replication in TCGA-LAML | AUC 0.992, 111 patients |
| Primitive-like subgroup | 37 of 100 NPM1-mutated |
| Venetoclax, primitive vs committed | median AUC 65 vs 204 (lower = more sensitive) |
| LSC17, high vs low half | Beat AML: 3-year survival 33% vs 55%, HR 1.84. TCGA: 19% vs 49%, HR 2.19 |
| LSC17 per SD, after age | HR 1.34 (Beat AML), 1.43 (TCGA) |
| LSC17 per SD, after age and risk group | HR 1.16 and 1.28 (neither clearly different from 1) |
