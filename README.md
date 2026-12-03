# Differential analysis of a randomized trial with repeated metabolomics measurements

R scripts that reproduce the main statistical analyses of a randomized,
multi-arm trial in which metabolomics (or any other omics) features were
measured repeatedly in each participant. The scripts are generic: arm names,
weeks, contrasts and covariates are read from the input files or set in a
parameter block at the top of each script.

What the scripts do:

| Script | Purpose |
|---|---|
| `01_project_signature_scores.R` | Applies a pre-trained signature model (factor-score coefficients + ridge coefficients) to the trial data and appends the factor scores and composite score as pseudo-features. |
| `02_limma_arm_week_contrasts.R` | Arm x week limma model of change from baseline: sample quality weights (`arrayWeights`), within-subject correlation (`duplicateCorrelation` blocked on subject), `lmFit`, user-defined contrasts, `eBayes(robust = TRUE, trend = TRUE)`. |
| `03_linear_dose_interaction_models.R` | The same pipeline with a continuous dose, and dose x second drug, dose x baseline level and dose x binary stratum interactions. |
| `04_treatment_comparison.R` | Compares two contrasts feature by feature (not significant / both same direction / both opposite / one only), counts up and down features per contrast, logFC-vs-logFC scatter plots. |
| `05_treatment_vs_reference_effect.R` | Compares treatment effects with an external reference effect: correlation, percentage of reference-significant features moved in the opposite direction, reversal scatter and heatmap. |

## Run order

```
01_project_signature_scores.R         (optional; needed if signature scores are wanted)
02_limma_arm_week_contrasts.R
03_linear_dose_interaction_models.R   (uses 02's results for its "focus" features)
04_treatment_comparison.R             (uses 02's results)
05_treatment_vs_reference_effect.R    (uses 02's results)
```

Script 01 is optional. When signature pseudo-features are to be tested it must
run before 02, which then reads the augmented matrix (`include_signatures <- TRUE`, the default). Without a
signature model, set `include_signatures <- FALSE` in 02, point `expr_file` in
03 and `features_file` in 04 / 05 at the plain inputs.

## Running the scripts

Place the input files described below in a `data/` folder at the repository
root (no data are distributed with this repository). From a terminal, pass the full path of each script to `Rscript`:

```
Rscript /path/to/repo/01_project_signature_scores.R
Rscript /path/to/repo/02_limma_arm_week_contrasts.R
Rscript /path/to/repo/03_linear_dose_interaction_models.R
Rscript /path/to/repo/04_treatment_comparison.R
Rscript /path/to/repo/05_treatment_vs_reference_effect.R
```

Each script finds the repository root itself: `repo_dir` defaults to the
folder that contains the script (read from the `--file=` argument that
`Rscript` passes), so the scripts can be run from any working directory. When a
script is run interactively (e.g. line by line in RStudio), `repo_dir` falls
back to the working directory, so set the working directory to the repository
root first, or overwrite `repo_dir` by hand.

All input and output paths are set in the `Parameters` block at the top of
each script, relative to `repo_dir`. Every script writes only into its own
folder `output/<script name>/`. The `output/` folder is listed in `.gitignore`.

Before running, edit the parameter blocks to match your data: in particular
`contrast_list` in 02 and `model_list` in 03, which use placeholder arm names
(`control`, `drugA_low`, `drugA_high`, `drugB`, ...).

## Input formats

All files are comma-separated with a header row.

### Change-from-baseline matrix (`expr_change_from_baseline.csv`)

Features in rows, samples in columns. First column `feature_id`, then one
column per sample, named by `sample_id`. Values are the change from the
subject's baseline on the log2 scale (follow-up minus baseline), one column per
follow-up visit. Computing these changes is left to the user (baseline may be a
single visit or the mean of several pre-dose visits). No missing values.

| feature_id | sample_0001 | sample_0002 | ... |
|---|---|---|---|
| feature_001 | 0.12 | -0.40 | ... |

### Samples table (`samples.csv`)

One row per column of the matrix.

| Column | Type | Meaning |
|---|---|---|
| `sample_id` | text | Matches a matrix column name. Unique. |
| `subject_id` | text | Participant; repeated visits share the same value. |
| `arm` | text | Randomized arm. Any names; read from the data. |
| `week` | number | Visit time (e.g. 3, 6 on treatment; 10 after washout). |
| `dose_drugA` | number | Dose of the first drug (0 = none). Used by 03. |
| `drugB` | 0/1 | Indicator of the second drug. Used by 03. |
| `baseline_level` | number | A continuous subject-level covariate measured before treatment. Used by 03. |
| `stratum` | 0/1 | A binary subgroup. Used by 03. |

Only the first four columns are required by 02; the column names can be
changed in the parameter blocks.

### Features table (`features.csv`)

| Column | Meaning |
|---|---|
| `feature_id` | Matches the matrix row names, same order. |
| `name` | Display name. |
| `pathway` | Pathway / class label. Script 01 labels its pseudo-features `Signature`. |

### Signature model (`signature_model.csv`)

Long format, columns `component`, `term`, `value`:

| component | term | value |
|---|---|---|
| `feature_scale` | a `feature_id` | SD used to standardise that feature |
| a factor name (e.g. `factor_1`) | a `feature_id` | factor-score coefficient of the feature |
| `composite` | `(Intercept)` | ridge intercept |
| `composite` | a factor name | ridge coefficient of that factor |

`feature_scale` and `composite` are reserved component names; every other
component is a factor. Factor-score coefficients are the weights that turn
standardised features into factor scores (for a factor analysis fitted with
`psych::fa()`, the `$weights` matrix; regression-method scores). Ridge
coefficients are those of a model of the outcome on the factor scores (e.g.
`glmnet::glmnet(alpha = 0)` at the chosen lambda). Score = sum of coefficient x
(change / SD); composite = sum of ridge coefficient x factor score. The feature
centre and the ridge intercept cancel when working with changes from baseline,
so only the SD is needed. Use the SD of the absolute (not change) levels.

### Reference effect table (`reference_effects.csv`)

| Column | Meaning |
|---|---|
| `feature_id` | Same identifiers as the trial data. |
| `logFC` | Reference effect on the log2 scale (e.g. cases vs controls in an independent cohort). |
| `adj.P` | Multiple-testing adjusted p-value of the reference effect. |

## Main outputs

* `output/02_limma_arm_week_contrasts/limma_results.csv`: `feature_id`,
  `contrast`, `logFC`, `pct_change` = (2^logFC - 1) x 100, `SE` (moderated),
  `t`, `P.Value`, `adj.P.Val` (Benjamini-Hochberg within contrast, over all
  features in the matrix, including any signature pseudo-features). The
  consensus within-subject correlation and the `decideTests()` summary are
  printed and the summary is also saved.
* `output/03_.../linear_model_results.csv`: one row per model, coefficient and
  feature; `adj.P.Val_focus` re-adjusts interaction p-values among the
  features significant for the focus contrast of 02.
* `output/04_.../pair_classification.csv`, `counts_per_contrast.csv`, plots.
* `output/05_.../reference_comparison_summary.csv`, plots.

For signature pseudo-features `logFC` is the mean change of the score (not a
log2 ratio), so `pct_change` is not meaningful for them.

## Software

Developed and tested with R 4.6.1 and

| Package | Version | Source |
|---|---|---|
| limma | 3.68.4 | Bioconductor |
| ggplot2 | 4.0.3 | CRAN |
| dplyr | 1.2.1 | CRAN |
| readr | 2.2.0 | CRAN |
| stringr | 1.6.0 | CRAN |
| scales | 1.4.0 | CRAN (used via `scales::`) |

Install with

```r
install.packages(c("ggplot2", "dplyr", "readr", "stringr", "scales", "BiocManager"))
BiocManager::install("limma")
```

Each script ends with `sessionInfo()`, which records the exact versions used in
a run.

### Reproducible package versions with renv

The repository does not ship an `renv` lockfile. To pin package versions for
your own run, from the repository root:

```r
install.packages("renv")
renv::init()       # creates a project library and renv.lock from the scripts
renv::snapshot()   # after any package change
```

Others can then restore the same versions with `renv::restore()`. The
`renv/library/` folder is already ignored in `.gitignore`; commit `renv.lock`.

## License

MIT, see `LICENSE`.
