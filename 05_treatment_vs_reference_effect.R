# -----------------------------------------------------------------------------
# 06. Compare treatment effects with a reference effect
#
# A reference effect table (for example the differences between cases and
# controls estimated in an independent cohort, one row per feature) is compared
# with the treatment effects estimated by script 02. The question is whether a
# treatment moves features in the direction opposite to the reference effect,
# i.e. whether it "reverses" the reference profile.
#
# For each treatment contrast the script reports
#   * the Pearson correlation of the two log2 fold changes, over all shared
#     features, over features significant in either table, and over features
#     significant in both;
#   * the percentage of reference-significant features that the treatment
#     moved in the opposite direction (sign of the treatment logFC differs
#     from the sign of the reference logFC), plus the same percentage among
#     features significant in both / either / all features;
# and draws a reversal scatter (reference vs treatment logFC, with the line of
# perfect reversal y = -x) and a heatmap of the reference-significant features.
#
# Reference effect table: feature_id, logFC, adj.P (see README). The feature_id
# values must use the same identifiers as the trial data.
#
# Output (output/05_treatment_vs_reference_effect/):
#   reference_comparison_summary.csv   one row per treatment contrast
#   reference_comparison_features.csv  one row per feature and contrast
#   reversal_scatter_<contrast>.pdf
#   reversal_heatmap.pdf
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

results_file   <- file.path(repo_dir, "output", "02_limma_arm_week_contrasts", "limma_results.csv")
reference_file <- file.path(repo_dir, "data", "reference_effects.csv")
features_file  <- file.path(repo_dir, "output", "01_project_signature_scores",
                            "features_with_signatures.csv")

out_dir <- file.path(repo_dir, "output", "05_treatment_vs_reference_effect")

# Treatment contrasts from script 02 to compare with the reference
treatment_contrasts <- c("drugA", "drugA_low", "drugA_high", "drugB", "drugA_drugB")

# Significance thresholds (BH-adjusted) in the reference and the trial
ref_q_threshold <- 0.05
q_threshold     <- 0.05

# Features to leave out (by feature_id and by pathway label)
exclude_features <- character(0)
exclude_pathways <- c("Signature")

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# -----------------------------------------------------------------------------
# 1. Load the data
# -----------------------------------------------------------------------------

res <- read_csv(results_file, show_col_types = FALSE) %>% as.data.frame()
ref <- read_csv(reference_file, show_col_types = FALSE) %>% as.data.frame()
features <- read_csv(features_file, show_col_types = FALSE) %>% as.data.frame()
dim(res)
dim(ref)
head(ref)

stopifnot(all(c("feature_id", "logFC", "adj.P") %in% colnames(ref)))
stopifnot(!any(duplicated(ref$feature_id)))
setdiff(treatment_contrasts, unique(res$contrast))
stopifnot(all(treatment_contrasts %in% unique(res$contrast)))

drop_ids <- union(exclude_features,
                  features$feature_id[features$pathway %in% exclude_pathways])
length(drop_ids)
res <- res %>% filter(!feature_id %in% drop_ids, contrast %in% treatment_contrasts)
ref <- ref %>% filter(!feature_id %in% drop_ids)

# Overlap between the reference and the trial
length(unique(res$feature_id))
nrow(ref)
sum(ref$feature_id %in% res$feature_id)
table(reference_significant = ref$adj.P < ref_q_threshold)


# -----------------------------------------------------------------------------
# 2. Join and classify, per treatment contrast
# -----------------------------------------------------------------------------

d_all <- res %>%
  select(contrast, feature_id, logFC, adj.P.Val) %>%
  inner_join(ref %>% select(feature_id, ref_logFC = logFC, ref_adj.P = adj.P),
             by = "feature_id")
dim(d_all)
table(d_all$contrast)

d_all$sig_trt <- d_all$adj.P.Val < q_threshold
d_all$sig_ref <- d_all$ref_adj.P < ref_q_threshold
d_all$type <- case_when(
  d_all$sig_trt & d_all$sig_ref ~ "Both",
  d_all$sig_ref ~ "Reference only",
  d_all$sig_trt ~ "Treatment only",
  TRUE ~ "Neither"
)
d_all$opposite <- sign(d_all$logFC) != sign(d_all$ref_logFC)
table(d_all$contrast, d_all$type)


# -----------------------------------------------------------------------------
# 3. Correlation and percentage moved in the opposite direction
# -----------------------------------------------------------------------------

summary_tab <- d_all %>%
  group_by(contrast) %>%
  summarise(
    n_features        = n(),
    n_ref_sig         = sum(sig_ref),
    n_trt_sig         = sum(sig_trt),
    n_both_sig        = sum(sig_ref & sig_trt),
    cor_all           = cor(logFC, ref_logFC),
    cor_either_sig    = cor(logFC[sig_ref | sig_trt], ref_logFC[sig_ref | sig_trt]),
    cor_both_sig      = ifelse(sum(sig_ref & sig_trt) > 2,
                               cor(logFC[sig_ref & sig_trt], ref_logFC[sig_ref & sig_trt]),
                               NA),
    pct_opposite_ref_sig    = 100 * mean(opposite[sig_ref]),
    pct_opposite_both_sig   = 100 * mean(opposite[sig_ref & sig_trt]),
    pct_opposite_either_sig = 100 * mean(opposite[sig_ref | sig_trt]),
    pct_opposite_all        = 100 * mean(opposite),
    .groups = "drop"
  ) %>%
  as.data.frame()
summary_tab <- summary_tab[match(treatment_contrasts, summary_tab$contrast), ]
summary_tab %>% mutate(across(where(is.numeric), ~ round(.x, 2)))
# Correlations need at least three points; with fewer, NA is reported


# -----------------------------------------------------------------------------
# 4. Reversal scatter per contrast
# -----------------------------------------------------------------------------

colorType <- c("Both" = "#D55E00", "Reference only" = "#0072B2",
               "Treatment only" = "#009E73", "Neither" = "grey80")

for (i in treatment_contrasts) {
  d <- d_all %>% filter(contrast == i)
  d$type <- factor(d$type, levels = names(colorType))
  d <- d[order(d$type != "Neither"), ]
  p <- ggplot(d, aes(x = ref_logFC, y = logFC, colour = type)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_abline(slope = -1, intercept = 0, linetype = "dotted", colour = "grey30") +
    geom_point(size = 1.8, alpha = 0.85) +
    scale_colour_manual(values = colorType, drop = FALSE) +
    labs(title = paste0(i, " vs reference (dotted line = perfect reversal)"),
         x = "Reference log2 fold change", y = paste0(i, " log2 fold change"),
         colour = "Significant in") +
    theme_bw()
  ggsave(file.path(out_dir, paste0("reversal_scatter_", i, ".pdf")), p, width = 7, height = 6)
}
list.files(out_dir, pattern = "scatter")


# -----------------------------------------------------------------------------
# 5. Reversal heatmap of the reference-significant features
# -----------------------------------------------------------------------------

# Rows: reference-significant features, ordered by reference effect. Columns:
# the reference and every treatment contrast. Opposite colours across a row
# mean the treatment moves the feature against the reference direction.
ref_sig <- ref %>% filter(adj.P < ref_q_threshold, feature_id %in% d_all$feature_id) %>%
  arrange(logFC)
nrow(ref_sig)

h <- rbind(data.frame(feature_id = ref_sig$feature_id, column = "reference",
                      logFC = ref_sig$logFC, significant = TRUE),
           d_all %>% filter(feature_id %in% ref_sig$feature_id) %>%
             select(feature_id, column = contrast, logFC, significant = sig_trt))
h <- h %>% left_join(features %>% select(feature_id, name), by = "feature_id")
sum(is.na(h$name))                             # must be 0
h$name   <- factor(h$name, levels = features$name[match(ref_sig$feature_id, features$feature_id)])
h$column <- factor(h$column, levels = c("reference", treatment_contrasts))
table(h$column)

p <- ggplot(h, aes(x = column, y = name, fill = logFC)) +
  geom_tile(colour = "white") +
  geom_point(data = h[h$significant & h$column != "reference", ], shape = 8, size = 1,
             show.legend = FALSE) +
  scale_fill_gradient2(low = scales::muted("blue"), high = scales::muted("red"), mid = "white") +
  labs(x = NULL, y = NULL, fill = "log2 FC",
       caption = paste0("* = treatment adj.P < ", q_threshold)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out_dir, "reversal_heatmap.pdf"), p, width = 6,
       height = max(4, 0.18 * nrow(ref_sig) + 2))


# -----------------------------------------------------------------------------
# 6. Write outputs
# -----------------------------------------------------------------------------

write_csv(summary_tab, file.path(out_dir, "reference_comparison_summary.csv"))
write_csv(d_all, file.path(out_dir, "reference_comparison_features.csv"))
list.files(out_dir)

# -----------------------------------------------------------------------------

sessionInfo()
