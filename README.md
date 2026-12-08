# Mickey Mouse NeoLifes: Gut microbiome development, probiotic supplementation and necrotizing enterocolitis in 133 preterm infants

Code accompanying:

> *Klerk, D. H., et al. Preprint. Probiotics Influence Preterm Infant Gut Microbiome Composition and Functionality*

---

# Table of Contents

- [Overview](#overview)
- [Cohort](#cohort)
- [Repository structure](#repository-structure)
  - [General scripts](#general-scripts)
  - [Data cleaning](#data-cleaning)
  - [Probiotic supplementation, gut microbiome and bile acid metabolism](#probiotic-supplementation-gut-microbiome-and-bile-acid-metabolism)
  - [Escherichia coli, delivery mode and mother–infant strain sharing](#escherichia-coli-delivery-mode-and-motherinfant-strain-sharing)
  - [Gut microbiome before the onset of necrotizing enterocolitis](#gut-microbiome-before-the-onset-of-necrotizing-enterocolitis)
  - [Mixed-model association screens](#mixed-model-association-screens)
  - [Supplementary figures](#supplementary-figures)
- [Running the code](#running-the-code)
- [Software](#software)
- [Data availability](#data-availability)
- [Contact](#contact)

---

# Overview

Here we characterize gut microbiome development during the first eight weeks of life in preterm infants, and identify the clinical, maternal and treatment-related factors that shape it. We metagenomically sequenced **577 longitudinal faecal samples** from **133 preterm infants** admitted to the neonatal intensive care unit, collected during **postnatal weeks 1–8**, together with **82 maternal faecal samples** and the **probiotic product** administered to the infants. We integrated these data with **clinical, maternal and placental pathology variables**, **targeted faecal bile acid measurements** and **bile salt hydrolase (BSH) gene profiles**. Highlights of this study include:

**Probiotics dominate the preterm gut:** Probiotic exposure was the strongest determinant of preterm gut microbiome composition, explaining ~11% of variation in species-level Aitchison distances.

**Probiotic strains colonize the infant gut:** Strain-level phylogenies show that *Bifidobacterium longum* in exposed infants clusters with the administered *B. longum* subsp. *infantis*, whereas maternal strains cluster as *B. longum* subsp. *longum*.

**Probiotics alter bile acid metabolism:** Probiotic exposure was associated with more deconjugated faecal bile acids and with a higher abundance of the *B. longum* BSH gene, linking the administered strains to host bile acid chemistry.

***Escherichia coli* and mother–infant transmission:** *E. coli* presence and abundance were associated with gut microbiome composition and delivery mode, and mothers shared closer *E. coli* strains with their own infants than with unrelated infants.

**Microbiome before necrotizing enterocolitis (NEC):** In samples collected before NEC onset, specific species differed in abundance between infants who did and did not develop NEC, and *Klebsiella pneumoniae* and *B. longum* contributed to NEC prediction alongside birth weight.

---

# Cohort

This study is based on the **NeoLifes** cohort, a prospective study of preterm infants and their mothers at a level IV NICU, the Netherlands], designed to investigate early-life gut microbiome development and its relation to neonatal outcomes.

### Cohort description

https://onderzoekmetmensen.nl/en/trial/28522

### Ethics

Medical Ethical Board of the UMCG, Groningen, the Netherlands. Registration number: 2019/235

---

# Repository structure

All analyses are R notebooks (`.Rmd`) that share one set-up script (`00_setup.R`). Each figure notebook writes the sample sizes and test results needed for its legend to the console and to a text file (`Figure1_legend_numbers.txt`, `Figure2_legend_numbers.txt`, …), so every number in a legend can be checked against a single readout.

## General scripts

Shared set-up and functions used by every notebook.

- `00_setup.R` — the set-up block sourced by every notebook (`source("00_setup.R")` in the first chunk). It
  - sets `DATA_DIR` (input files and outputs) and points knitr's working directory at it
  - loads the core packages (tidyverse, vegan, lme4, lmerTest)
  - binds the dplyr verbs (`select()`, `filter()`, `count()`, …) in the global environment, so they are not masked by plyr, plotly, reshape2 or MASS regardless of `library()` order
  - sources `mixed_models.R`
  - sets the single metadata file (`METADATA_FILE = "metadata_sept.txt"`) and the reader `read_metadata()` used by every notebook
  - defines the legend-number helpers `start_legend_file()`, `legend_out()` and `n_si()`
  - defines `prepare_infant_data()`, the species-level preparation shared by Figures 1–3, Supplementary Figures 1–2 and the mixed-model screens: infant samples, species tables, alpha diversity, prevalence filter, Aitchison distance, CLR transformation and PCoA, with options to remove the probiotic species and to restrict to pre-NEC samples
- `mixed_models.R` — per-feature linear mixed models of CLR-transformed abundances (or PCoA axes, or alpha diversity) against a list of phenotypes:
  `feature ~ Clean_reads_P1 + DNA_conc + Postnatal_Age + phenotype + (1|MM_ID)`,
  tested with a likelihood-ratio test against the model without the phenotype, with Benjamini–Hochberg correction across all tests

---

## Data cleaning

`01_data_cleaning.Rmd`

Produces no output files; it documents how the cleaned taxa table was derived.

Includes:

- Inspection of sequencing depth and application of the read-depth cut-off (> 3 million clean reads)
- Renaming of the probiotic product samples
- Removal of duplicate samples, meconium samples and samples suspected of a sample mix-up (between mother and infant)

---

## Probiotic supplementation, gut microbiome and bile acid metabolism

`Figure_1.Rmd`

Includes:

- Construction of species-level relative abundance tables, alpha diversity and species-level Aitchison distances
- Principal Coordinates Analysis (PCoA)
- Cohort summary statistics
- PERMANOVA of clinical, maternal and placental variables per postnatal week (marginal sums of squares, corrected for sequencing depth and DNA concentration), with screening on group size and variance
- Joint PERMANOVA of correlated predictors and predictor correlation analyses (supplement)
- Strain-level phylogeny of *B. longum* (SGB17248, StrainPhlAn 4)
- Zero replacement, CLR transformation and mixed-model associations of faecal bile acids with clinical variables, including the unconjugated-to-conjugated log ratio
- Detection and abundance of BSH genes (ShortBRED), modelled with penalised logistic and linear mixed models
- Associations between BSH gene carriage and bile acid profiles
- Associations between clinical variables and CLR-transformed species abundances (mixed models), with variance inflation diagnostics

---

## *Escherichia coli*, delivery mode and mother–infant strain sharing

`Figure_2.Rmd`

Probiotic species (*B. longum*, *B. animalis*, *Streptococcus thermophilus*) are removed before diversity and distance calculations.

Includes:

- PCoA and PERMANOVA by *E. coli* presence
- *E. coli* abundance by delivery mode per postnatal week (Wilcoxon rank-sum tests and mixed model)
- Strain-level phylogeny of *E. coli* (SGB10068) in mothers and infants
- Phylogenetic distances between related and unrelated mother–infant pairs for four species
- Classification of infants by maternal sample availability and *E. coli* strain sharing
- Association between *E. coli* and *K. pneumoniae* abundance (supplement)
---

## Gut microbiome before the onset of necrotizing enterocolitis

`Figure_3.Rmd`

Only samples collected before or on the day of NEC onset are included, and probiotic species are removed.

Includes:

- Shannon diversity by NEC status per postnatal week (Wilcoxon rank-sum tests and mixed model)
- PCoA and PERMANOVA by NEC status
- Species associated with NEC before onset (mixed models)
- NEC prediction from the two most discriminative species, with and without birth weight, using leave-one-out cross-validation at species and subspecies level
- PCoA of pre- versus post-NEC samples, medical versus surgical NEC, and sepsis in NEC infants (supplement)

---

## Mixed-model association screens

`02_mixed_models.Rmd`

Runs `mixed_models()` on CLR-transformed species abundances, PCoA axes and alpha diversity for three datasets, each built with `prepare_infant_data()`:

| Dataset | Probiotic species | Samples | Output files |
|---|---|---|---|
| All | retained | all infant samples | `taxa_sp_mixed_all.txt`, `mypcoa_df_CLR_complete.txt`, `alpha_diversity.txt` |
| No probiotics | removed | all infant samples | `taxa_sp_mixed_all_nopbtx.txt`, `mypcoa_df_CLR_nopbtx.txt`, `alpha_diversity_nopbtx.txt`, `taxa_sp_PC_nopbtx.txt` |
| Pre-NEC | removed | pre-NEC and no-NEC samples | `taxa_sp_mixed_all_nopbtx_prenec.txt`, `mypcoa_df_CLR_nopbtx_prenec.txt`, `alpha_diversity_nopbtx_prenec.txt`, `taxa_sp_PC_prenec.txt` |

The notebook is self-contained and also writes `mixed_models_overview.txt` (samples, infants, tests and hits per screen). Figure 3c and Supplementary Figure 2b read its results.

---

## Supplementary figures

| Notebook | Content |
|---|---|
| `Supplementary_Figure_1.Rmd` | PCoA by postnatal week and delivery mode; Shannon diversity by gestational age, antibiotic exposure and exposure to mother's own milk |
| `Supplementary_Figure_2.Rmd` | Shannon diversity by probiotic exposure; species associated with probiotic exposure; composition of the probiotic product; maternal gut microbiome by delivery mode |
| `Supplementary_Figure_3.Rmd` | Faecal bile acids by probiotic exposure, split by postnatal week |
| `Supplementary_Figure_4.Rmd` | Sequencing depth before cleaning; PCoA of all sample types |

---

# Running the code

1. Clone or download the whole repository and keep its folder structure. Ensure notebooks such as `00_setup.R` and `mixed_models.R` can be opened from any folder. 
2. Set `DATA_DIR` in `00_setup.R` to the folder holding the input files, or set the environment variable `NEOLIFES_DATA_DIR`. All input paths are resolved relative to this folder, and all outputs are written to it. Every notebook reads the same metadata file, `metadata_sept.txt` (`METADATA_FILE` in `00_setup.R`), through `read_metadata()`, so all analyses start from identical sample annotations.
3. Open each notebook from the repository root and run it from the top; the first chunk sources `00_setup.R`. Each notebook runs in a fresh R session. Run them in this order:

| Step | Notebook | Needs |
|---|---|---|
| 1 | `01_data_cleaning.Rmd` | raw MetaPhlAn 4 and sequencing statistics tables |
| 2 | `02_mixed_models.Rmd` | `taxa_cleaned_jan.txt`, `metadata_sept.txt` |
| 3 | `Figure_1.Rmd` | `taxa_cleaned_jan.txt`, `metadata_sept.txt`, bile acid and ShortBRED tables, *B. longum* tree. Within the notebook, run the Figure 1e chunk before 1f and both before the BSH carriage chunk, and the full Figure 1g chunk before the "Plot 1G only" and VIF chunks |
| 4 | `Figure_2.Rmd` | *E. coli* tree, StrainPhlAn distance matrices and strain-sharing tables |
| 5 | `Figure_3.Rmd` | `taxa_sp_mixed_all_nopbtx_prenec.txt` (step 2) |
| 6 | `Supplementary_Figure_1.Rmd` – `Supplementary_Figure_4.Rmd` | Supplementary Figure 2 needs `taxa_sp_mixed_all_nopbtx.txt` (step 2); Supplementary Figure 3 needs `1E_bileacid_full_screen.csv` (step 3) |

Each figure notebook writes the numbers for its legend to `Figure1_legend_numbers.txt`, `Figure2_legend_numbers.txt`, `Figure3_legend_numbers.txt` and `SuppFigure1_legend_numbers.txt` – `SuppFigure4_legend_numbers.txt`. Permutation tests and jitter use fixed seeds (`set.seed(42)`), so results are reproducible.

---

# Software

Analyses were run in R version 4.5.2. Main packages: tidyverse, vegan, lme4, lmerTest, blme, zCompositions, ape, ggtree, pROC, pheatmap, ggExtra, ggpubr, car, readxl, writexl and openxlsx. Exact package versions are printed by `sessionInfo()` at the end of the Figure 1e and 1f chunks. Install the CRAN packages with `install.packages()` and ggtree with `BiocManager::install("ggtree")`.

Upstream processing: as previously described on: https://github.com/GRONINGEN-MICROBIOME-CENTRE/GMH_MGS_pipeline. , MetaPhlAn 4 (database vOct22), StrainPhlAn 4, RAxML and ShortBRED.

---

# Data availability

Quality-trimmed, human-decontaminated shotgun metagenomic sequencing data and acccompanying metadata are available through the European Genome-Phenome Archive, study ID: EGAS50000001819, dataset-ID: EGAD50000002636.


---

# Contact

For questions regarding the analysis workflow or datasets, please contact:

**Daphne H. Klerk, MD, PhD**
Division of Neonatology, Department of Pediatrics, University of Groningen, The Netherlands

d.h.klerk@umcg.nl

**Elisabeth M.W. Kooi, MD, PhD, Principal Investigator**
Division of Neonatology, Department of Pediatrics, University of Groningen, The Netherlands

e.kooi@umcg.nl

