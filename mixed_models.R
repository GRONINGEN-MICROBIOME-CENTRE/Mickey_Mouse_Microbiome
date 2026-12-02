# ══════════════════════════════════════════════════════════════════════════════
# mixed_models(): per-feature linear mixed models against a list of phenotypes
# ══════════════════════════════════════════════════════════════════════════════
# For every feature (column of CLR_transformed_data) and every phenotype in
# pheno_list, fits by maximum likelihood
#
#   feature ~ Clean_reads_P1 + DNA_conc + Postnatal_Age + phenotype + (1|MM_ID)
#
# and tests the phenotype with a likelihood-ratio test against the same model
# without it, on the samples with a non-missing value for that phenotype.
#
# Arguments
#   metadata             sample-level metadata; must contain Clean_reads_P1,
#                        DNA_conc, Postnatal_Age and MM_ID (infant identifier)
#   ID                   name of the SAMPLE-identifier column in `metadata`;
#                        its values must match the row names of
#                        CLR_transformed_data
#   CLR_transformed_data features in columns, samples in rows (CLR-transformed
#                        species abundances, PCoA axes, alpha diversity, ...)
#   pheno_list           character vector of phenotype column names
#
# Returns a data frame with one row per phenotype COEFFICIENT (a factor with k
# levels gives k - 1 rows), with the estimate, SE, df, t value and Wald P from
# lmerTest, and in P the term-level likelihood-ratio P value, which is the
# same for every coefficient of one phenotype. FDR is Benjamini-Hochberg across
# all rows. Figure 1g recomputes the FDR over unique feature x phenotype tests
# so that multi-level factors are not counted once per level.
#
# Requires dplyr, tibble, rlang and lmerTest (loaded by 00_setup.R).
# ══════════════════════════════════════════════════════════════════════════════

mixed_models <- function(metadata, ID, CLR_transformed_data, pheno_list) {

  required <- c(ID, "Clean_reads_P1", "DNA_conc", "Postnatal_Age", "MM_ID")
  missing_cols <- setdiff(required, colnames(metadata))
  if (length(missing_cols))
    stop("mixed_models(): metadata lacks column(s) ", paste(missing_cols, collapse = ", "))
  if (anyDuplicated(metadata[[ID]]))
    stop("mixed_models(): `", ID, "` is not unique per row; it must be the sample identifier.")

  df <- metadata
  row.names(df) <- df[, ID]
  df <- merge(df, CLR_transformed_data, by = "row.names")
  row.names(df) <- df$Row.names
  df$Row.names <- NULL

  features <- colnames(CLR_transformed_data)
  covariates <- "Clean_reads_P1 + DNA_conc + Postnatal_Age"

  results <- vector("list", length(features) * length(pheno_list))
  k <- 0

  for (feature in features) {
    if (!feature %in% colnames(df)) next
    feature_q <- paste0("`", feature, "`")

    for (pheno in pheno_list) {
      pheno_q <- paste0("`", pheno, "`")

      # samples with a non-missing value for this phenotype
      to_keep  <- df[!is.na(df[[pheno]]), ID]
      df_pheno <- dplyr::filter(df, !!rlang::sym(ID) %in% to_keep)

      model0 <- as.formula(paste0(feature_q, " ~ ", covariates, " + (1|MM_ID)"))
      model1 <- as.formula(paste0(feature_q, " ~ ", covariates, " + ", pheno_q, " + (1|MM_ID)"))
      fit0 <- lmer(model0, df_pheno, REML = FALSE)
      fit1 <- lmer(model1, df_pheno, REML = FALSE)

      p_lrt <- as.data.frame(anova(fit1, fit0))["fit1", "Pr(>Chisq)"]

      # Coefficient rows of the phenotype: names start with the phenotype name
      # (e.g. "delivery_md1", "ca_typematernal response only").
      coefs <- as.data.frame(summary(fit1)$coefficients)
      coefs <- coefs[startsWith(rownames(coefs), pheno), , drop = FALSE]

      k <- k + 1
      results[[k]] <- coefs %>%
        tibble::rownames_to_column("Feature") %>%
        tibble::as_tibble() %>%
        dplyr::mutate(P = p_lrt, Model_choice = "Mixed", Bug = feature,
                      Pheno = pheno, Model = "simple")
    }
  }

  out <- as.data.frame(dplyr::bind_rows(results[seq_len(k)]))
  out$FDR <- p.adjust(out$P, method = "BH")
  out
}
