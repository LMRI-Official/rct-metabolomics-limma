# -----------------------------------------------------------------------------
# 05. Project a pre-trained signature model onto the trial data
#
# A signature model, trained elsewhere (for example a factor analysis of
# disease-associated features in an independent cohort, followed by a ridge
# regression that combines the factor scores into one composite score), is
# applied to the trial's change-from-baseline matrix. The resulting factor
# scores and composite score are appended to the matrix as pseudo-features, so
# that script 02 tests them with exactly the same model as the real features.
#
# Run this script BEFORE script 02 if signature pseudo-features are wanted
# (set include_signatures <- TRUE in script 02).
#
# Signature model file (long format, one value per row; see README):
#   component      term           value
#   feature_scale  <feature_id>   per-feature SD used to standardise the data
#   <factor name>  <feature_id>   factor-score coefficient of that feature
#   composite      (Intercept)    ridge intercept
#   composite      <factor name>  ridge coefficient of that factor
#
# Why this works on change-from-baseline data: a factor score is a weighted sum
# of standardised features, sum_j w_j * (x_j - centre_j) / sd_j. Taking the
# difference between a follow-up visit and baseline, the centre cancels, so the
# change in the score is sum_j w_j * delta_j / sd_j. The same holds for the
# composite (a linear predictor): its intercept cancels. The per-feature SD must
# therefore be supplied (it does not cancel); use the SD of the absolute
# (not change) levels in the trial, or in the training cohort.
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(stringr)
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

# Inputs
expr_file      <- file.path(repo_dir, "data", "expr_change_from_baseline.csv")
samples_file   <- file.path(repo_dir, "data", "samples.csv")
features_file  <- file.path(repo_dir, "data", "features.csv")
signature_file <- file.path(repo_dir, "data", "signature_model.csv")

# Outputs
out_dir <- file.path(repo_dir, "output", "01_project_signature_scores")

# Name given to the composite score pseudo-feature, and the pathway label
# given to all signature pseudo-features (scripts 04 / 05 can exclude it)
composite_name     <- "signature_composite"
signature_pathway  <- "Signature"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# -----------------------------------------------------------------------------
# 1. Load the data
# -----------------------------------------------------------------------------

expr <- read_csv(expr_file, show_col_types = FALSE) %>% as.data.frame()
rownames(expr) <- expr$feature_id
expr$feature_id <- NULL
expr <- as.matrix(expr)
samples  <- read_csv(samples_file, show_col_types = FALSE) %>% as.data.frame()
features <- read_csv(features_file, show_col_types = FALSE) %>% as.data.frame()
sig      <- read_csv(signature_file, show_col_types = FALSE) %>% as.data.frame()

dim(expr)
dim(features)
sum(rownames(expr) != features$feature_id)     # must be 0
table(sig$component)


# -----------------------------------------------------------------------------
# 2. Split the signature model into its three parts
# -----------------------------------------------------------------------------

sig_scale     <- sig %>% filter(component == "feature_scale")
sig_composite <- sig %>% filter(component == "composite")
sig_weights   <- sig %>% filter(!component %in% c("feature_scale", "composite"))
factor_names  <- unique(sig_weights$component)
factor_names

# Every factor used by the composite must have weights, and vice versa
setdiff(sig_composite$term[sig_composite$term != "(Intercept)"], factor_names)
stopifnot(setequal(sig_composite$term[sig_composite$term != "(Intercept)"], factor_names))

# Factor-score coefficients as a features x factors matrix (0 where a feature
# does not contribute to a factor)
sig_features <- sig_scale$term
W <- matrix(0, nrow = length(sig_features), ncol = length(factor_names),
            dimnames = list(sig_features, factor_names))
for (i in seq_len(nrow(sig_weights))) {
  W[sig_weights$term[i], sig_weights$component[i]] <- sig_weights$value[i]
}
dim(W)
colSums(W != 0)

# Every feature with a weight must also have a scale
stopifnot(all(sig_weights$term %in% sig_scale$term))


# -----------------------------------------------------------------------------
# 3. Check that the trial measures every signature feature
# -----------------------------------------------------------------------------

missing_features <- setdiff(sig_features, rownames(expr))
length(missing_features)
missing_features
# A score built from a subset of its features is not the same score: stop
# rather than silently projecting an incomplete signature. If features are
# genuinely unavailable, re-train the signature on the shared features.
stopifnot(length(missing_features) == 0)


# -----------------------------------------------------------------------------
# 4. Standardise and project
# -----------------------------------------------------------------------------

# Divide each feature's change by its SD (the centre cancels, see header)
x <- expr[sig_features, , drop = FALSE] / sig_scale$value
dim(x)
sum(rownames(x) != rownames(W))                # must be 0

# Factor scores: factors x samples
factor_scores <- t(W) %*% x
dim(factor_scores)

# Composite score: ridge linear predictor on the factor scores. The intercept
# is not added because it cancels in a change from baseline.
beta <- sig_composite$value[match(factor_names, sig_composite$term)]
names(beta) <- factor_names
beta
composite <- t(beta) %*% factor_scores
rownames(composite) <- composite_name

scores <- rbind(factor_scores, composite)
dim(scores)
sum(colnames(scores) != colnames(expr))        # must be 0
round(cor(t(scores)), 2)


# -----------------------------------------------------------------------------
# 5. Append the scores to the matrix as pseudo-features
# -----------------------------------------------------------------------------

stopifnot(!any(rownames(scores) %in% rownames(expr)))
expr_aug <- rbind(expr, scores)
features_aug <- bind_rows(features,
                          data.frame(feature_id = rownames(scores),
                                     name       = rownames(scores),
                                     pathway    = signature_pathway))
dim(expr_aug)
dim(features_aug)
sum(rownames(expr_aug) != features_aug$feature_id)   # must be 0
table(features_aug$pathway == signature_pathway)


# -----------------------------------------------------------------------------
# 6. Quick look: composite score by arm and week
# -----------------------------------------------------------------------------

d <- data.frame(sample_id = colnames(scores), composite = as.numeric(composite)) %>%
  left_join(samples, by = "sample_id")
sum(d$sample_id != colnames(scores))           # must be 0
d %>% group_by(arm, week) %>% summarise(n = n(), mean = mean(composite), .groups = "drop")

p <- ggplot(d, aes(x = factor(week), y = composite, fill = arm)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_boxplot(outlier.size = 0.8) +
  labs(x = "Week", y = "Change in composite signature score", fill = "Arm") +
  theme_bw()
ggsave(file.path(out_dir, "composite_score_by_arm_week.pdf"), p, width = 8, height = 5)


# -----------------------------------------------------------------------------
# 7. Write outputs
# -----------------------------------------------------------------------------

write_csv(data.frame(feature_id = rownames(expr_aug), expr_aug, check.names = FALSE),
          file.path(out_dir, "expr_with_signatures.csv"))
write_csv(features_aug, file.path(out_dir, "features_with_signatures.csv"))
write_csv(data.frame(feature_id = rownames(scores), scores, check.names = FALSE),
          file.path(out_dir, "signature_scores.csv"))
list.files(out_dir)

# -----------------------------------------------------------------------------

sessionInfo()
