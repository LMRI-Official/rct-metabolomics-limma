# -----------------------------------------------------------------------------
# 04. Compare treatment effects between contrasts
#
# Uses the tidy results table of script 02. For each pair of contrasts listed
# in contrast_pairs (for example drug A vs drug B, or week 3 vs week 6 of the
# same drug), every feature is classified as
#   * not significant in either contrast
#   * significant in both, same direction
#   * significant in both, opposite direction
#   * significant in the first contrast only
#   * significant in the second contrast only
# and the two log2 fold changes are plotted against each other.
# It also counts up- and down-regulated features per contrast.
#
# Features can be left out of all counts and plots with exclude_features (by
# feature_id, for example a co-medication that is unbalanced between arms) and
# exclude_pathways (for example the signature pseudo-features of script 01).
# Report in the methods what was excluded and why.
#
# Output (output/04_treatment_comparison/):
#   pair_classification.csv   pair, feature_id, logFC / adj.P.Val of both
#                             contrasts, category
#   pair_category_counts.csv  number of features per pair and category
#   counts_per_contrast.csv   up / down per contrast
#   scatter_<x>_vs_<y>.pdf    logFC-vs-logFC scatter per pair
#   counts_per_contrast.pdf   bar chart of the counts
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

results_file  <- file.path(repo_dir, "output", "02_limma_arm_week_contrasts", "limma_results.csv")
features_file <- file.path(repo_dir, "output", "01_project_signature_scores",
                           "features_with_signatures.csv")

out_dir <- file.path(repo_dir, "output", "04_treatment_comparison")

# Pairs of script 02 contrasts to compare: c(x axis, y axis)
contrast_pairs <- list(
  c("drugA", "drugB"),
  c("drugA_week3", "drugA_week6"),
  c("drugB_week3", "drugB_week6")
)

# Contrasts for the up / down counts (NULL = every contrast in the results)
count_contrasts <- c("control", "drugA_low", "drugA_high", "drugA", "drugB",
                     "drugA_drugB", "drugA_week3", "drugA_week6", "drugA_washout",
                     "drugB_week3", "drugB_week6", "drugB_washout")

# Features to leave out of every count and plot
exclude_features <- character(0)      # e.g. c("feature_017")
exclude_pathways <- c("Signature")    # pathway labels in the features table

q_threshold <- 0.05

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# -----------------------------------------------------------------------------
# 1. Load the results and apply exclusions
# -----------------------------------------------------------------------------

res <- read_csv(results_file, show_col_types = FALSE) %>% as.data.frame()
features <- read_csv(features_file, show_col_types = FALSE) %>% as.data.frame()
dim(res)
length(unique(res$feature_id))
unique(res$contrast)

# Every feature in the results must be annotated
setdiff(unique(res$feature_id), features$feature_id)
stopifnot(all(res$feature_id %in% features$feature_id))

drop_ids <- union(exclude_features,
                  features$feature_id[features$pathway %in% exclude_pathways])
features[features$feature_id %in% drop_ids, ]       # what is excluded
setdiff(exclude_features, features$feature_id)       # requested but not present
res <- res %>% filter(!feature_id %in% drop_ids)
dim(res)
length(unique(res$feature_id))

# All requested contrasts must exist
setdiff(c(unlist(contrast_pairs), count_contrasts), unique(res$contrast))
stopifnot(all(c(unlist(contrast_pairs), count_contrasts) %in% unique(res$contrast)))


# -----------------------------------------------------------------------------
# 2. Up / down counts per contrast
# -----------------------------------------------------------------------------

if (is.null(count_contrasts)) count_contrasts <- unique(res$contrast)

counts <- res %>%
  filter(contrast %in% count_contrasts) %>%
  group_by(contrast) %>%
  summarise(Up = sum(adj.P.Val < q_threshold & logFC > 0),
            Down = sum(adj.P.Val < q_threshold & logFC < 0),
            n_features = n(), .groups = "drop") %>%
  mutate(Total = Up + Down) %>%
  as.data.frame()
counts <- counts[match(count_contrasts, counts$contrast), ]
counts

d <- rbind(data.frame(contrast = counts$contrast, direction = "Up", n = counts$Up),
           data.frame(contrast = counts$contrast, direction = "Down", n = -counts$Down))
d$contrast  <- factor(d$contrast, levels = rev(count_contrasts))
d$direction <- factor(d$direction, levels = c("Down", "Up"))
table(d$direction)

p <- ggplot(d, aes(x = n, y = contrast, fill = direction)) +
  geom_col(width = 0.6) +
  geom_vline(xintercept = 0, colour = "grey30") +
  scale_fill_manual(values = c("Up" = "#C8473B", "Down" = "#2257A4")) +
  labs(x = paste0("Significant features (adj.P < ", q_threshold, "); down left, up right"),
       y = NULL, fill = NULL) +
  theme_bw() +
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "counts_per_contrast.pdf"), p, width = 6.5, height = 5)


# -----------------------------------------------------------------------------
# 3. Classify features for each pair of contrasts and plot
# -----------------------------------------------------------------------------

colorCategory <- c("Significant in both, same direction"     = "#0072B2",
                   "Significant in both, opposite direction" = "#D55E00",
                   "Significant in first only"               = "#E69F00",
                   "Significant in second only"              = "#009E73",
                   "Not significant"                         = "grey80")

class_all <- data.frame()
for (k in seq_along(contrast_pairs)) {
  cx <- contrast_pairs[[k]][1]
  cy <- contrast_pairs[[k]][2]
  pair_name <- paste0(cx, "_vs_", cy)
  cat("\n==", pair_name, "==\n")

  dx <- res %>% filter(contrast == cx) %>% select(feature_id, logFC_x = logFC, adj.P.Val_x = adj.P.Val)
  dy <- res %>% filter(contrast == cy) %>% select(feature_id, logFC_y = logFC, adj.P.Val_y = adj.P.Val)
  d  <- inner_join(dx, dy, by = "feature_id")
  stopifnot(nrow(d) == nrow(dx), nrow(d) == nrow(dy))

  sig_x <- d$adj.P.Val_x < q_threshold
  sig_y <- d$adj.P.Val_y < q_threshold
  print(table(first = sig_x, second = sig_y))

  d$category <- case_when(
    sig_x & sig_y & sign(d$logFC_x) == sign(d$logFC_y) ~ "Significant in both, same direction",
    sig_x & sig_y ~ "Significant in both, opposite direction",
    sig_x ~ "Significant in first only",
    sig_y ~ "Significant in second only",
    TRUE ~ "Not significant"
  )
  d$category <- factor(d$category, levels = names(colorCategory))
  cat_counts <- table(d$category)
  print(cat_counts)

  # Legend labels carry the real contrast names and the counts
  cat_labels <- str_replace(names(colorCategory), "first", cx)
  cat_labels <- str_replace(cat_labels, "second", cy)
  cat_labels <- paste0(cat_labels, " (n = ", as.integer(cat_counts), ")")
  names(cat_labels) <- names(colorCategory)

  # Grey points first so the coloured ones are drawn on top
  d <- d[order(d$category != "Not significant"), ]
  axis_lim <- max(abs(c(d$logFC_x, d$logFC_y)))

  p <- ggplot(d, aes(x = logFC_x, y = logFC_y, colour = category)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey50") +
    geom_point(size = 1.6, alpha = 0.85) +
    scale_colour_manual(values = colorCategory, labels = cat_labels, drop = FALSE) +
    coord_equal(xlim = c(-axis_lim, axis_lim), ylim = c(-axis_lim, axis_lim)) +
    labs(x = paste0(cx, " log2 fold change"), y = paste0(cy, " log2 fold change"),
         colour = NULL) +
    theme_bw() +
    theme(legend.position = "bottom") +
    guides(colour = guide_legend(ncol = 2, override.aes = list(size = 3, alpha = 1)))
  ggsave(file.path(out_dir, paste0("scatter_", pair_name, ".pdf")), p, width = 7, height = 7.5)

  d$category <- as.character(d$category)
  d$category <- str_replace(d$category, "first", cx)
  d$category <- str_replace(d$category, "second", cy)
  class_all <- rbind(class_all, data.frame(pair = pair_name, contrast_x = cx, contrast_y = cy, d))
}
rownames(class_all) <- NULL
dim(class_all)


# -----------------------------------------------------------------------------
# 4. Write outputs
# -----------------------------------------------------------------------------

pair_counts <- class_all %>% count(pair, category) %>% as.data.frame()
pair_counts

write_csv(class_all, file.path(out_dir, "pair_classification.csv"))
write_csv(pair_counts, file.path(out_dir, "pair_category_counts.csv"))
write_csv(counts, file.path(out_dir, "counts_per_contrast.csv"))
list.files(out_dir)

# -----------------------------------------------------------------------------

sessionInfo()
