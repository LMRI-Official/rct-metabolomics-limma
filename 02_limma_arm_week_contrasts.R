# -----------------------------------------------------------------------------
# 02. Arm x week limma model with user-defined contrasts
#
# Tests, feature by feature, how each arm of a randomized trial with repeated
# metabolomics measurements changed from baseline.
#
# Input is a matrix of change-from-baseline values (follow-up visit minus the
# subject's baseline, on the log2 scale), features in rows and samples in
# columns. Computing these changes is left to the user, because how baseline is
# defined (a single pre-dose visit, or the mean of several) is study-specific.
#
# Model
#   * every sample is assigned to an arm x week group (arms listed in
#     pool_week_arms, typically the control arm, are pooled across weeks);
#   * a cell-means design (~ 0 + group) is fitted with limma;
#   * arrayWeights() estimates a quality weight per sample, down-weighting
#     noisy samples instead of removing them;
#   * duplicateCorrelation() estimates the correlation between repeated
#     visits of the same subject, which lmFit() then uses as a random-effect-
#     like block structure;
#   * contrasts (averages of weeks, differences between arms, washout, ...)
#     are read from contrast_list below;
#   * eBayes(robust = TRUE, trend = TRUE) moderates the variances, with a
#     mean-variance trend and protection against outlying variances.
#
# Output (output/02_limma_arm_week_contrasts/):
#   limma_results.csv      tidy table: feature_id, contrast, logFC, pct_change,
#                          SE, t, P.Value, adj.P.Val (BH within contrast)
#   decide_tests_summary.csv  up / down / not significant per contrast
#   sample_weights.csv     arrayWeights() weight of every sample
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(stringr)
  library(limma)
})
rm(list = ls()); gc()

# No screen device under Rscript: stop autoprinted plots creating Rplots.pdf
if (!interactive()) pdf(NULL)


# -----------------------------------------------------------------------------
# Parameters
# -----------------------------------------------------------------------------

# Repository root (folder of this script when run with Rscript; otherwise the
# working directory - set it to the repository root, or overwrite repo_dir).
script_arg <- commandArgs(trailingOnly = FALSE)
script_arg <- script_arg[str_detect(script_arg, "^--file=")]
if (length(script_arg) == 1) {
  script_path <- str_replace_all(str_remove(script_arg, "^--file="), "~\\+~", " ")
  repo_dir <- dirname(normalizePath(script_path))
} else {
  repo_dir <- getwd()
}
repo_dir

# TRUE = analyse the matrix written by script 01, which carries the signature
# scores as extra pseudo-features (run 01 first). FALSE = the plain matrix.
include_signatures <- TRUE

if (include_signatures) {
  expr_file <- file.path(repo_dir, "output", "01_project_signature_scores",
                         "expr_with_signatures.csv")
} else {
  expr_file <- file.path(repo_dir, "data", "expr_change_from_baseline.csv")
}
samples_file <- file.path(repo_dir, "data", "samples.csv")

out_dir <- file.path(repo_dir, "output", "02_limma_arm_week_contrasts")

# Column names in the samples table
sample_col  <- "sample_id"
subject_col <- "subject_id"
arm_col     <- "arm"
week_col    <- "week"

# Weeks to include (NULL = all weeks present in the samples table)
analysis_weeks <- NULL

# Arms whose weeks are pooled into one group (named after the arm). Pool the
# control arm when no change over time is expected there; set to character(0)
# to keep every arm split by week.
pool_week_arms <- c("control")

# Significance threshold for decideTests() (BH-adjusted)
q_threshold <- 0.05

# Contrasts. Each element is: name = "expression in group levels". A group
# level is "<arm>_<week>" (or "<arm>" for pooled arms), passed through
# make.names(). The script stops if an expression refers to a level that does
# not exist, and prints the available levels.
contrast_list <- c(
  control                 = "control",
  drugA_low               = "(drugA_low_3 + drugA_low_6) / 2",
  drugA_high              = "(drugA_high_3 + drugA_high_6) / 2",
  drugA                   = "(drugA_low_3 + drugA_low_6 + drugA_high_3 + drugA_high_6) / 4",
  drugA_vs_control        = "(drugA_low_3 + drugA_low_6 + drugA_high_3 + drugA_high_6) / 4 - control",
  drugA_high_vs_low       = "(drugA_high_3 + drugA_high_6) / 2 - (drugA_low_3 + drugA_low_6) / 2",
  drugA_week3             = "(drugA_low_3 + drugA_high_3) / 2",
  drugA_week6             = "(drugA_low_6 + drugA_high_6) / 2",
  drugA_week6_vs_week3    = "(drugA_low_6 + drugA_high_6) / 2 - (drugA_low_3 + drugA_high_3) / 2",
  drugB                   = "(drugB_3 + drugB_6) / 2",
  drugB_vs_control        = "(drugB_3 + drugB_6) / 2 - control",
  drugB_week3             = "drugB_3",
  drugB_week6             = "drugB_6",
  drugB_week6_vs_week3    = "drugB_6 - drugB_3",
  drugB_vs_drugA          = "(drugB_3 + drugB_6) / 2 - (drugA_low_3 + drugA_low_6 + drugA_high_3 + drugA_high_6) / 4",
  drugA_drugB             = "(drugA_low_drugB_3 + drugA_low_drugB_6 + drugA_high_drugB_3 + drugA_high_drugB_6) / 4",
  drugA_drugB_vs_drugA    = "(drugA_low_drugB_3 + drugA_low_drugB_6 + drugA_high_drugB_3 + drugA_high_drugB_6) / 4 - (drugA_low_3 + drugA_low_6 + drugA_high_3 + drugA_high_6) / 4",
  drugA_washout           = "(drugA_low_10 + drugA_high_10) / 2",
  drugA_washout_vs_drugA  = "(drugA_low_10 + drugA_high_10) / 2 - (drugA_low_3 + drugA_low_6 + drugA_high_3 + drugA_high_6) / 4",
  drugB_washout           = "drugB_10",
  drugB_washout_vs_drugB  = "drugB_10 - (drugB_3 + drugB_6) / 2"
)

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# -----------------------------------------------------------------------------
# 1. Load the change-from-baseline matrix and the samples table
# -----------------------------------------------------------------------------

expr <- read_csv(expr_file, show_col_types = FALSE) %>% as.data.frame()
rownames(expr) <- expr$feature_id
expr$feature_id <- NULL
expr <- as.matrix(expr)
samples <- read_csv(samples_file, show_col_types = FALSE) %>% as.data.frame()

dim(expr)
dim(samples)
sum(is.na(expr))
head(samples)


# -----------------------------------------------------------------------------
# 2. Align samples to the matrix columns and select weeks
# -----------------------------------------------------------------------------

# Every matrix column must have exactly one row in the samples table
setdiff(colnames(expr), samples[[sample_col]])
stopifnot(all(colnames(expr) %in% samples[[sample_col]]))
stopifnot(!any(duplicated(samples[[sample_col]])))

samples <- samples[match(colnames(expr), samples[[sample_col]]), ]
sum(samples[[sample_col]] != colnames(expr))   # must be 0

if (!is.null(analysis_weeks)) {
  sel <- samples[[week_col]] %in% analysis_weeks
  table(sel)
  samples <- samples[sel, ]
  expr <- expr[, sel]
}
dim(expr)
sum(samples[[sample_col]] != colnames(expr))   # must be 0

# Arms are taken from the data, not hard-coded
arms <- sort(unique(samples[[arm_col]]))
arms
table(samples[[arm_col]], samples[[week_col]])
setdiff(pool_week_arms, arms)                  # pooled arms not in the data


# -----------------------------------------------------------------------------
# 3. Build the arm x week group factor
# -----------------------------------------------------------------------------

samples$group <- paste(samples[[arm_col]], samples[[week_col]], sep = "_")
samples$group[samples[[arm_col]] %in% pool_week_arms] <-
  samples[[arm_col]][samples[[arm_col]] %in% pool_week_arms]
samples$group <- make.names(samples$group)
table(samples$group)

# Repeated visits per subject (the block structure for duplicateCorrelation)
table(table(samples[[subject_col]]))


# -----------------------------------------------------------------------------
# 4. Design matrix and contrast check
# -----------------------------------------------------------------------------

design <- model.matrix(~ 0 + group, data = samples)
colnames(design) <- str_remove(colnames(design), "^group")
dim(design)
colnames(design)

# Every level referenced in a contrast must exist in the design
contrast_levels <- character(0)
for (i in contrast_list) {
  contrast_levels <- union(contrast_levels, all.vars(parse(text = i)))
}
missing_levels <- setdiff(contrast_levels, colnames(design))
missing_levels
if (length(missing_levels) > 0) {
  stop("Contrast(s) refer to group levels not in the data: ",
       paste(missing_levels, collapse = ", "),
       "\nAvailable levels: ", paste(colnames(design), collapse = ", "))
}

contrast <- makeContrasts(contrasts = contrast_list, levels = design)
colnames(contrast) <- names(contrast_list)
dim(contrast)


# -----------------------------------------------------------------------------
# 5. Sample quality weights
# -----------------------------------------------------------------------------

samples$weight <- arrayWeights(expr, design = design)
summary(samples$weight)
samples[order(samples$weight)[1:5], c(sample_col, subject_col, arm_col, week_col, "weight")]

p <- ggplot(samples, aes(x = weight, y = reorder(.data[[sample_col]], weight),
                         fill = factor(.data[[week_col]]))) +
  geom_col() +
  geom_vline(xintercept = 1, linetype = "dashed", alpha = 0.5) +
  facet_wrap(~ .data[[arm_col]], scales = "free_y") +
  labs(x = "arrayWeights() sample weight", y = NULL, fill = "Week") +
  theme_bw() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
ggsave(file.path(out_dir, "sample_weights.pdf"), p, width = 10, height = 7)


# -----------------------------------------------------------------------------
# 6. Within-subject correlation
# -----------------------------------------------------------------------------

dupcor <- duplicateCorrelation(expr, design = design,
                               block = as.character(samples[[subject_col]]))
cat("Consensus within-subject correlation:", round(dupcor$consensus.correlation, 3), "\n")


# -----------------------------------------------------------------------------
# 7. Fit the model, apply contrasts, moderate
# -----------------------------------------------------------------------------

fit  <- lmFit(expr, design = design, weights = samples$weight,
              block = as.character(samples[[subject_col]]),
              correlation = dupcor$consensus.correlation)
cfit <- contrasts.fit(fit, contrast)
efit <- eBayes(cfit, robust = TRUE, trend = TRUE)

results <- decideTests(efit, p.value = q_threshold)
summary(results)


# -----------------------------------------------------------------------------
# 8. Collect a tidy results table
# -----------------------------------------------------------------------------

res_all <- data.frame()
for (i in colnames(efit)) {
  t <- topTable(efit, coef = i, number = Inf, sort.by = "none")
  stopifnot(identical(rownames(t), rownames(efit)))
  t$feature_id <- rownames(t)
  t$contrast   <- i
  # Moderated standard error of the contrast
  t$SE         <- sqrt(efit$s2.post) * efit$stdev.unscaled[, i]
  # Percentage change implied by a log2 fold change
  t$pct_change <- (2^t$logFC - 1) * 100
  res_all <- rbind(res_all, t[, c("feature_id", "contrast", "logFC", "pct_change",
                                  "SE", "t", "P.Value", "adj.P.Val")])
}
rownames(res_all) <- NULL
dim(res_all)
nrow(res_all) == nrow(expr) * ncol(contrast)   # must be TRUE
table(res_all$contrast)

# Spot check: SE x t reproduces logFC
max(abs(res_all$SE * res_all$t - res_all$logFC))


# -----------------------------------------------------------------------------
# 9. Write outputs
# -----------------------------------------------------------------------------

summary_tab <- as.data.frame.matrix(t(summary(results)))
summary_tab <- data.frame(contrast = rownames(summary_tab), summary_tab, check.names = FALSE)
summary_tab

write_csv(res_all, file.path(out_dir, "limma_results.csv"))
write_csv(summary_tab, file.path(out_dir, "decide_tests_summary.csv"))
write_csv(samples[, c(sample_col, subject_col, arm_col, week_col, "group", "weight")],
          file.path(out_dir, "sample_weights.csv"))
list.files(out_dir)

# -----------------------------------------------------------------------------

sessionInfo()
