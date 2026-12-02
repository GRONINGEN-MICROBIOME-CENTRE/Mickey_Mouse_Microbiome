# ══════════════════════════════════════════════════════════════════════════════
# 00_setup.R — shared set-up for every notebook in this repository
# ══════════════════════════════════════════════════════════════════════════════
# Each notebook starts with
#
#   ```{r setup, include = FALSE}
#   source("00_setup.R")
#   ```
#
# which
#   1. sets DATA_DIR (input files and all outputs) and CODE_DIR (this folder),
#      and points knitr's working directory at DATA_DIR;
#   2. loads the core packages;
#   3. binds the dplyr verbs in the global environment (pin_dplyr());
#   4. sources mixed_models.R;
#   5. defines the legend-number helpers (start_legend_file(), legend_out(),
#      n_si());
#   6. defines prepare_infant_data(), the species-level preparation shared by
#      Figures 1-3, Supplementary Figures 1-2 and 02_mixed_models.Rmd.
#
# Only DATA_DIR needs changing on a new machine. It can also be set without
# editing this file, through the environment variable NEOLIFES_DATA_DIR.
# ══════════════════════════════════════════════════════════════════════════════

# ── 1. Paths ──────────────────────────────────────────────────────────────────
DATA_DIR <- Sys.getenv("NEOLIFES_DATA_DIR",
                       unset = "/Users/daphneklerk/Desktop/R things")
CODE_DIR <- normalizePath(getwd())   # the notebook's folder = repository root

if (!dir.exists(DATA_DIR))
  stop("DATA_DIR does not exist: ", DATA_DIR,
       "\nEdit DATA_DIR in 00_setup.R or set the NEOLIFES_DATA_DIR environment variable.")
DATA_DIR <- normalizePath(DATA_DIR)

if (requireNamespace("knitr", quietly = TRUE))
  knitr::opts_knit$set(root.dir = DATA_DIR)

# ── 2. Core packages ──────────────────────────────────────────────────────────
# Panel-specific packages are loaded in the notebooks themselves.
suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(lme4)
  library(lmerTest)
})

# ── 3. dplyr verbs ────────────────────────────────────────────────────────────
# plyr, plotly, reshape2 and MASS (attached by zCompositions and blme) all
# export functions named select(), mutate(), count(), summarise() and so on, so
# which one a bare call resolves to depends on library() order. Bindings in the
# global environment are found before any attached package, so these hold for
# the rest of the session regardless of what is attached afterwards.
PINNED_DPLYR_VERBS <- c("select", "filter", "mutate", "summarise", "summarize",
                        "arrange", "rename", "group_by", "ungroup", "count",
                        "distinct", "slice", "transmute", "left_join", "desc",
                        "pull", "across", "n_distinct")

pin_dplyr <- function(verbs = PINNED_DPLYR_VERBS) {
  for (v in verbs) assign(v, getExportedValue("dplyr", v), envir = globalenv())
  invisible(verbs)
}
pin_dplyr()

# ── 4. Shared mixed-model function ────────────────────────────────────────────
source(file.path(CODE_DIR, "mixed_models.R"))
stopifnot(exists("mixed_models", mode = "function"))

# ── 5. Legend-number helpers ──────────────────────────────────────────────────
# Every panel writes the sample sizes and test details its legend needs to the
# console AND to one text file per notebook, so a legend can be checked against
# a single readout. The file is overwritten each time the notebook is run.
start_legend_file <- function(file, title) {
  assign("LEGEND_FILE", file, envir = globalenv())
  cat(title, "\nGenerated: ", format(Sys.time()), "\n", file = file, sep = "")
  invisible(file)
}

legend_out <- function(title, x = NULL) {
  if (!exists("LEGEND_FILE", envir = globalenv()))
    stop("Call start_legend_file() before legend_out().")
  body <- if (is.null(x)) character(0)
          else if (is.character(x)) x
          else utils::capture.output(print(as.data.frame(x), row.names = FALSE))
  txt <- c("", paste0("=== ", title, " ==="), body)
  cat(txt, sep = "\n")
  cat(txt, sep = "\n", file = get("LEGEND_FILE", envir = globalenv()), append = TRUE)
  invisible(NULL)
}

# n samples / n infants for a data frame, optionally by group
n_si <- function(df, ..., id = "MM_ID") {
  df %>% dplyr::group_by(...) %>%
    dplyr::summarise(n_samples = dplyr::n(),
                     n_infants = dplyr::n_distinct(.data[[id]]), .groups = "drop")
}

# ── 6. Species-level data preparation ─────────────────────────────────────────
PROBIOTIC_SPECIES <- c("Bifidobacterium_longum", "Bifidobacterium_animalis",
                       "Streptococcus_thermophilus")

FACTOR_VARS <- c("prolonged_rupt", "surgery", "ab48", "multiple", "delivery_md",
                 "maternal_atb", "mother_st_com", "placenta_ab", "pe_hellp",
                 "maternal_infect", "mother_b_hem", "nec",
                 "sex", "sip", "sepsis_culture", "pda_sign", "mortality",
                 "pda", "probiotics", "SGA", "LGA", "FGR", "ivh", "abtx")

NUMERIC_VARS <- c("mmpercentage", "probiotic_sample", "apgar_1", "apgar_5",
                  "antibiotic_sample", "ga_exact", "bw", "admissiontime", "tpn_days",
                  "TFEF_B", "TFEF", "DNA_conc", "Clean_reads_P1", "week",
                  "Postnatal_Age", "MM_ID")

# One metadata file is used by every notebook, so all analyses start from the
# same sample annotations. Change it here only.
METADATA_FILE <- "metadata_sept.txt"

# read_metadata(): reads the metadata whatever way it was exported.
#   tab-delimited (first line contains a tab)  -> read.delim()
#   write.table() default (space separated, quoted, leading row-name column)
#                                               -> read.table()
# In both cases empty cells become NA, strings are kept as character, and
# quoted values may contain spaces (several placental levels do).
read_metadata <- function(file = METADATA_FILE) {
  if (!file.exists(file)) stop("Metadata file not found: ", normalizePath(file, mustWork = FALSE))
  first <- readLines(file, n = 1, warn = FALSE)
  if (grepl("\t", first)) {
    read.delim(file, quote = "\"", na.strings = c("NA", ""),
               stringsAsFactors = FALSE, comment.char = "")
  } else {
    read.table(file, header = TRUE, quote = "\"", na.strings = c("NA", ""),
               stringsAsFactors = FALSE, comment.char = "")
  }
}

# prepare_infant_data()
#   metadata_file      metadata table to use (default METADATA_FILE)
#   taxa_file          cleaned MetaPhlAn 4 table
#   remove_probiotics  drop the three probiotic species before diversity,
#                      distance and CLR (Figures 2 and 3, Supplementary Fig. 2)
#   pre_nec            keep only samples taken before or on the day of NEC
#                      onset, plus all samples of infants without NEC (Figure 3)
#   compute_distance   build the Aitchison distance, CLR table and PCoA
#
# Returns a named list. A notebook unpacks it into its own environment with
#   list2env(prepare_infant_data(...), envir = environment())
# so the objects keep the names the downstream code uses.
prepare_infant_data <- function(metadata_file     = METADATA_FILE,
                                taxa_file         = "taxa_cleaned_jan.txt",
                                remove_probiotics = FALSE,
                                pre_nec           = FALSE,
                                compute_distance  = TRUE,
                                prevalence_abund  = 0.05,
                                prevalence_n      = 1) {
  out <- list()

  # ── metadata and taxa, infant samples only ("^B" sample IDs) ──
  metadata <- read_metadata(metadata_file)
  row.names(metadata) <- metadata$ID
  taxa_cleaned <- read.delim(taxa_file)
  row.names(taxa_cleaned) <- taxa_cleaned$ID
  taxa_cleaned$ID <- NULL

  metadata_infant <- metadata[grep("^B", rownames(metadata)), ]
  taxa_infant     <- taxa_cleaned[grep("^B", rownames(taxa_cleaned)), ]

  metadata_infant[FACTOR_VARS]  <- lapply(metadata_infant[FACTOR_VARS], as.factor)
  metadata_infant[NUMERIC_VARS] <- lapply(metadata_infant[NUMERIC_VARS], as.numeric)

  # ── optional: restrict to pre-NEC samples ──
  # nec_timing = days from sample to NEC onset. case_when is order-sensitive:
  # nec_timing == 0 (sample on the day of onset) falls into "pre_NEC".
  if (pre_nec) {
    metadata_infant$nec_timing <- as.numeric(as.character(
      metadata_infant$necpostnatal - metadata_infant$Postnatal_Age))
    metadata_infant$nec_stage <- dplyr::case_when(
      metadata_infant$nec_timing >= 0   ~ "pre_NEC",
      metadata_infant$nec_timing <= 0   ~ "post_NEC",
      is.na(metadata_infant$nec_timing) ~ "no_NEC")
    out$metadata_infant_all <- metadata_infant      # before removing post-NEC
    metadata_infant <- metadata_infant[metadata_infant$nec_stage %in% c("pre_NEC", "no_NEC"), ]
  }

  taxa <- taxa_infant[row.names(taxa_infant) %in% rownames(metadata_infant), ]

  # ── species, subspecies and genus tables; simplified names ──
  taxa_sp <- taxa[, grep("s__", colnames(taxa))]
  taxa_sp <- taxa_sp[, -grep("t__", colnames(taxa_sp))]
  taxa_sub_species <- taxa[, grep("t__", colnames(taxa))]
  taxa_genus <- taxa[, grep("g__", colnames(taxa))]
  taxa_genus <- taxa_genus[, -grep("s__", colnames(taxa_genus))]

  colnames(taxa_sp)          <- gsub(".*s__", "", colnames(taxa_sp))
  colnames(taxa_sub_species) <- gsub(".*t__", "", colnames(taxa_sub_species))
  colnames(taxa_genus)       <- gsub(".*g__", "", colnames(taxa_genus))

  out$probiotic_species_present <- data.frame(
    species = PROBIOTIC_SPECIES, present = PROBIOTIC_SPECIES %in% colnames(taxa_sp))
  if (remove_probiotics)
    taxa_sp <- taxa_sp[, !colnames(taxa_sp) %in% PROBIOTIC_SPECIES, drop = FALSE]

  taxa_sp          <- taxa_sp          %>% dplyr::mutate(dplyr::across(dplyr::everything(), ~ as.numeric(.)))
  taxa_sub_species <- taxa_sub_species %>% dplyr::mutate(dplyr::across(dplyr::everything(), ~ as.numeric(.)))

  # ── alpha diversity ──
  # Richness: number of species > 0, excluding the first species column (as in
  # the original analysis).
  richness <- data.frame(RICHNESS = apply(taxa_sp, 1, function(x) sum(x[-1] > 0, na.rm = TRUE)),
                         row.names = rownames(taxa_sp))
  my_alpha_diversity <- data.frame(Shannon = vegan::diversity(taxa_sp, index = "shannon"),
                                   Simpson = vegan::diversity(taxa_sp, index = "simpson"))
  my_alpha_diversity <- merge(my_alpha_diversity, richness, by = "row.names")
  row.names(my_alpha_diversity) <- my_alpha_diversity$Row.names
  my_alpha_diversity$Row.names <- NULL

  phenos_imputed_div <- merge(my_alpha_diversity, metadata_infant, by = "row.names")
  row.names(phenos_imputed_div) <- phenos_imputed_div$Row.names
  phenos_imputed_div$Row.names <- NULL

  out <- c(out, list(metadata = metadata, taxa_cleaned = taxa_cleaned,
                     metadata_infant = metadata_infant,
                     taxa = taxa, taxa_sp = taxa_sp,
                     taxa_sub_species = taxa_sub_species, taxa_genus = taxa_genus,
                     my_alpha_diversity = my_alpha_diversity,
                     phenos_imputed_div = phenos_imputed_div))
  if (!compute_distance) return(out)

  # ── prevalence filter: species above prevalence_abund (%) in >= prevalence_n
  #    infants; the infant is the sample-ID prefix (B001_18_4E08 -> B001) ──
  personal_ID   <- sub("_.*", "", rownames(taxa_sp))
  unique_counts <- vapply(taxa_sp, function(x) length(unique(personal_ID[x > prevalence_abund])),
                          integer(1))
  taxa_sp_filt  <- taxa_sp[, unique_counts >= prevalence_n, drop = FALSE]

  # ── Aitchison distance, CLR and PCoA ──
  # Pseudocount: half the smallest non-zero relative abundance.
  my_pseudocount_normal <- min(taxa_sp_filt[taxa_sp_filt != 0]) / 2

  stopifnot(setequal(row.names(taxa_sp_filt), row.names(phenos_imputed_div)))
  taxa_sp_filt <- taxa_sp_filt[row.names(phenos_imputed_div), , drop = FALSE]

  my_distance_CLR  <- vegan::vegdist(taxa_sp_filt, method = "aitchison",
                                     pseudocount = my_pseudocount_normal)
  taxa_sp_filt_CLR <- vegan::decostand(taxa_sp_filt, "clr", pseudocount = my_pseudocount_normal)

  mypcoa_CLR    <- cmdscale(my_distance_CLR, k = 20, eig = TRUE)
  my_var_CLR    <- round(mypcoa_CLR$eig * 100 / sum(mypcoa_CLR$eig), 2)[1:20]
  mypcoa_df_CLR <- as.data.frame(mypcoa_CLR$points)
  names(mypcoa_df_CLR) <- paste0("PC", 1:20)

  phenos_imputed_div_pc_CLR <- merge(mypcoa_df_CLR, phenos_imputed_div, by = "row.names")
  row.names(phenos_imputed_div_pc_CLR) <- phenos_imputed_div_pc_CLR$Row.names

  c(out, list(taxa_sp_filt = taxa_sp_filt,
              my_pseudocount_normal = my_pseudocount_normal,
              my_distance_CLR = my_distance_CLR, taxa_sp_filt_CLR = taxa_sp_filt_CLR,
              mypcoa_CLR = mypcoa_CLR, my_var_CLR = my_var_CLR,
              mypcoa_df_CLR = mypcoa_df_CLR,
              phenos_imputed_div_pc_CLR = phenos_imputed_div_pc_CLR))
}
