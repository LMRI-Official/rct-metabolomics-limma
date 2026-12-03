# -----------------------------------------------------------------------------
# 03. Linear dose and interaction models
#
# Same pipeline as script 02 (arrayWeights, duplicateCorrelation blocked on
# subject, lmFit, eBayes(robust = TRUE, trend = TRUE)), but instead of one
# group per arm x week the design uses numeric columns of the samples table:
#
#   dose_main        ~ dose + second drug             linear dose-response
#   dose_x_drugB     ~ dose * second drug             does the second drug
#                                                     modify the dose effect?
#   dose_x_baseline  ~ dose * baseline level + drugB  does the dose effect
#                                                     depend on a baseline
#                                                     (pre-treatment) level?
#   dose_x_stratum   ~ dose * binary stratum + drugB  does it differ between
#                                                     two subgroups?
#
# Models are listed in model_list and can be edited freely: any column of the
# samples table may be used. Only on-treatment weeks are used (model_weeks).
#
# Interaction terms are tested for every feature, but because interactions are
# only interpretable where there is a main effect, an extra BH adjustment is
# also reported among the features significant for a "focus" contrast of
# script 02 (adj.P.Val_focus).
#
# Output (output/03_linear_dose_interaction_models/):
#   linear_model_results.csv  model, coefficient, feature_id, logFC (change per
#                             unit of the covariate), SE, t, P.Value,
#                             adj.P.Val, adj.P.Val_focus
#   decide_tests_summary.csv  up / down / not significant per model and term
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

# Inputs (use the plain matrix from data/ if script 01 was not run)
expr_file    <- file.path(repo_dir, "output", "01_project_signature_scores",
                          "expr_with_signatures.csv")
samples_file <- file.path(repo_dir, "data", "samples.csv")
focus_file   <- file.path(repo_dir, "output", "02_limma_arm_week_contrasts",
                          "limma_results.csv")

out_dir <- file.path(repo_dir, "output", "03_linear_dose_interaction_models")

# Column names in the samples table
sample_col  <- "sample_id"
subject_col <- "subject_id"
week_col    <- "week"

# On-treatment weeks only (washout visits would dilute a dose-response)
model_weeks <- c(3, 6)

# Continuous moderators that are standardised (mean 0, SD 1) before modelling,
# so that the dose main effect in an interaction model is the effect at the
# average moderator value rather than at moderator = 0
scale_columns <- c("baseline_level")

# Models: name = right-hand side formula on columns of the samples table
model_list <- c(
  dose_main       = "~ dose_drugA + drugB",
  dose_x_drugB    = "~ dose_drugA * drugB",
  dose_x_baseline = "~ dose_drugA * baseline_level + drugB",
  dose_x_stratum  = "~ dose_drugA * stratum + drugB"
)

# Dose term, and the script 02 contrast that defines the "focus" features
dose_term      <- "dose_drugA"
focus_contrast <- "drugA"

q_threshold <- 0.05

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# -----------------------------------------------------------------------------
# 1. Load and align the data
# -----------------------------------------------------------------------------

expr <- read_csv(expr_file, show_col_types = FALSE) %>% as.data.frame()
rownames(expr) <- expr$feature_id
expr$feature_id <- NULL
expr <- as.matrix(expr)
samples <- read_csv(samples_file, show_col_types = FALSE) %>% as.data.frame()
dim(expr)
dim(samples)

stopifnot(all(colnames(expr) %in% samples[[sample_col]]))
samples <- samples[match(colnames(expr), samples[[sample_col]]), ]
sum(samples[[sample_col]] != colnames(expr))   # must be 0

sel <- samples[[week_col]] %in% model_weeks
table(sel)
samples <- samples[sel, ]
expr <- expr[, sel]
dim(expr)
sum(samples[[sample_col]] != colnames(expr))   # must be 0


# -----------------------------------------------------------------------------
# 2. Check and prepare the model covariates
# -----------------------------------------------------------------------------

model_vars <- character(0)
for (i in model_list) {
  model_vars <- union(model_vars, all.vars(as.formula(i)))
}
model_vars
setdiff(model_vars, colnames(samples))
stopifnot(all(model_vars %in% colnames(samples)))

# Missing covariate values would silently drop samples in model.matrix(); stop
# instead, so the user decides how to handle them
colSums(is.na(samples[, model_vars]))
stopifnot(sum(is.na(samples[, model_vars])) == 0)

for (i in intersect(scale_columns, model_vars)) {
  samples[[i]] <- as.numeric(scale(samples[[i]]))
}
summary(samples[, model_vars])
table(samples[[dose_term]], samples$drugB)


# -----------------------------------------------------------------------------
# 3. Fit every model
# -----------------------------------------------------------------------------

res_all <- data.frame()
summary_all <- data.frame()
for (m in names(model_list)) {
  design <- model.matrix(as.formula(model_list[m]), data = samples)
  stopifnot(nrow(design) == ncol(expr))
  cat("\n==", m, ":", model_list[m], "==\n")
  print(colnames(design))

  # Sample weights and within-subject correlation are re-estimated per design
  w <- arrayWeights(expr, design = design)
  dupcor <- duplicateCorrelation(expr, design = design,
                                 block = as.character(samples[[subject_col]]))
  cat("Consensus within-subject correlation:", round(dupcor$consensus.correlation, 3), "\n")

  fit  <- lmFit(expr, design = design, weights = w,
                block = as.character(samples[[subject_col]]),
                correlation = dupcor$consensus.correlation)
  efit <- eBayes(fit, robust = TRUE, trend = TRUE)

  results <- decideTests(efit, p.value = q_threshold)
  print(summary(results))
  s <- as.data.frame.matrix(t(summary(results)))
  summary_all <- rbind(summary_all, data.frame(model = m, coefficient = rownames(s), s,
                                               row.names = NULL))

  for (i in colnames(design)[colnames(design) != "(Intercept)"]) {
    t <- topTable(efit, coef = i, number = Inf, sort.by = "none")
    stopifnot(identical(rownames(t), rownames(efit)))
    t$feature_id  <- rownames(t)
    t$model       <- m
    t$coefficient <- i
    t$SE          <- sqrt(efit$s2.post) * efit$stdev.unscaled[, i]
    res_all <- rbind(res_all, t[, c("model", "coefficient", "feature_id", "logFC",
                                    "SE", "t", "P.Value", "adj.P.Val")])
  }
}
rownames(res_all) <- NULL
dim(res_all)
table(res_all$model, res_all$coefficient)


# -----------------------------------------------------------------------------
# 4. Interaction terms re-adjusted among the focus features
# -----------------------------------------------------------------------------

focus <- read_csv(focus_file, show_col_types = FALSE) %>%
  filter(contrast == focus_contrast)
stopifnot(nrow(focus) > 0)
focus_features <- focus$feature_id[focus$adj.P.Val < q_threshold]
length(focus_features)

res_all$is_interaction <- str_detect(res_all$coefficient, ":")
res_all <- res_all %>%
  group_by(model, coefficient) %>%
  mutate(adj.P.Val_focus = ifelse(is_interaction & feature_id %in% focus_features,
                                  p.adjust(ifelse(feature_id %in% focus_features,
                                                  P.Value, NA), method = "BH"),
                                  NA)) %>%
  ungroup() %>%
  as.data.frame()
res_all$is_interaction <- NULL
table(res_all$coefficient[!is.na(res_all$adj.P.Val_focus)])
res_all %>%
  filter(!is.na(adj.P.Val_focus)) %>%
  group_by(model, coefficient) %>%
  summarise(n_focus = n(), n_sig = sum(adj.P.Val_focus < q_threshold), .groups = "drop")


# -----------------------------------------------------------------------------
# 5. Linear dose slope vs the categorical contrast from script 02
# -----------------------------------------------------------------------------

d <- res_all %>%
  filter(model == "dose_main", coefficient == dose_term) %>%
  select(feature_id, dose_logFC = logFC) %>%
  inner_join(focus %>% select(feature_id, contrast_logFC = logFC), by = "feature_id")
dim(d)
round(cor(d$dose_logFC, d$contrast_logFC), 3)

p <- ggplot(d, aes(x = contrast_logFC, y = dose_logFC)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(alpha = 0.6) +
  labs(x = paste0("Arm contrast '", focus_contrast, "' log2 fold change (script 02)"),
       y = paste0("Linear slope per unit of ", dose_term)) +
  theme_bw()
ggsave(file.path(out_dir, "dose_slope_vs_arm_contrast.pdf"), p, width = 6, height = 6)


# -----------------------------------------------------------------------------
# 6. Dose main effect vs interaction, focus features
# -----------------------------------------------------------------------------

d <- res_all %>% filter(feature_id %in% focus_features, model != "dose_main")
d_main <- d %>% filter(coefficient == dose_term) %>%
  select(model, feature_id, dose_logFC = logFC)
d_int  <- d %>% filter(str_detect(coefficient, ":")) %>%
  select(model, feature_id, coefficient, interaction_logFC = logFC, adj.P.Val_focus)
d <- inner_join(d_main, d_int, by = c("model", "feature_id"))
dim(d)
table(d$coefficient)

p <- ggplot(d, aes(x = dose_logFC, y = interaction_logFC,
                   colour = adj.P.Val_focus < q_threshold)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point() +
  facet_wrap(~ coefficient) +
  scale_colour_manual(values = c("FALSE" = "grey60", "TRUE" = "#D55E00")) +
  labs(x = "Dose main effect", y = "Interaction effect",
       colour = paste0("Interaction adj.P (focus) < ", q_threshold)) +
  theme_bw() +
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "dose_vs_interaction_focus_features.pdf"), p, width = 10, height = 4.5)


# -----------------------------------------------------------------------------
# 7. Write outputs
# -----------------------------------------------------------------------------

write_csv(res_all, file.path(out_dir, "linear_model_results.csv"))
write_csv(summary_all, file.path(out_dir, "decide_tests_summary.csv"))
summary_all
list.files(out_dir)

# -----------------------------------------------------------------------------

sessionInfo()
