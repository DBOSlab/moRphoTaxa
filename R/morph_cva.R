#' Run canonical variate analysis (CVA) on morphological trait blocks
#'
#' @description
#' Performs a canonical variate analysis (CVA), via a one-way MANOVA,
#' on morphological trait blocks derived from a morphometric matrix, and
#' generates a standard set of diagnostic figures and spreadsheets for each
#' trait block analyzed. The function is designed to work directly on the
#' objects produced by [morph_matrix_setting()].
#'
#' `morph_cva()` answers the question *do the taxa differ, and which pairs
#' differ?* It reports the MANOVA test of overall differences among taxa and
#' the Mahalanobis distance between every pair of taxa, with a test for each
#' pair. To ask whether individual specimens can be assigned to the right
#' taxon, use [morph_lda()]; to find groups without using the taxa, use
#' [morph_dapc()].
#'
#' For each requested trait block, the function fits a one-way MANOVA on the
#' (scaled) morphological traits by taxon, derives canonical variates from
#' the MANOVA sums-of-squares-and-cross-products matrices, tests the
#' differences among taxa (MANOVA and pairwise Mahalanobis distances), saves
#' a canonical-scores scatterplot (Can1 x Can2) with confidence ellipses per
#' taxon and the taxon means with their confidence regions, saves a barplot of standardized
#' canonical coefficients for the first canonical axis, saves a barplot of
#' structure coefficients (trait-axis correlations) for the first canonical
#' axis, and saves an Excel workbook with the block summary, canonical
#' scores, standardized coefficients, structure coefficients, MANOVA tests,
#' and pairwise distances.
#'
#' @details
#' `morph_cva()` expects `analysis_data` as produced by
#' [morph_matrix_setting()]: a numeric data frame with `id` and `taxon`
#' columns plus one column per morphological trait, with specimen IDs as row
#' names. The trait blocks (`"veg"`, `"flo"`, `"fru"`, or any subset thereof)
#' are not passed in separately — they are read directly from the
#' `"base_cols"` attribute that [morph_matrix_setting()] attaches to
#' `analysis_data`. If `analysis_data` has no `"base_cols"` attribute (e.g.
#' it was not built with [morph_matrix_setting()], or the attribute was
#' dropped by an intervening subsetting operation), the function stops with
#' an informative error.
#'
#' The `cva_blocks` argument controls which trait sets are analyzed:
#'
#' \itemize{
#'   \item `"all"`: runs CVA on each individual block in `base_cols`
#'   (typically `"veg"`, `"flo"`, `"fru"`), as well as on every pairwise and
#'   full combination of these blocks (`"vegflo"`, `"vegfru"`, `"flofru"`,
#'   `"vegflofru"`);
#'   \item a character vector naming one or more blocks in `base_cols`: runs
#'   CVA only on the requested block(s), individually.
#' }
#'
#' For each trait block, the grouping variable is the `taxon` column of
#' `analysis_data`. Rows with a missing taxon are dropped, and any taxon
#' with fewer than `cva_min_n` specimens (after that step) is removed from
#' the block entirely, with a message identifying the removed taxa. Blocks
#' left with fewer than 2 taxa are skipped with a warning.
#'
#' Within each retained block, missing trait values are imputed with the
#' column mean, and any trait with zero variance is dropped. A block is
#' skipped, with a warning, if fewer than 2 traits remain, or if the number
#' of specimens does not exceed the number of taxa. Remaining traits are
#' centred and scaled ([base::scale()]) before the one-way
#' [stats::manova()] is fit and canonical variates are extracted from its
#' within- and between-group SSCP matrices. The computation is the one used
#' by `candisc::candisc()` for a one-way design (same axes, scores,
#' standardized and structure coefficients), implemented internally so that
#' \pkg{moRphoTaxa} does not depend on \pkg{candisc} and its 3D-graphics
#' dependency \pkg{rgl}.
#'
#' **MANOVA.** The four classical statistics (Pillai, Wilks,
#' Hotelling-Lawley and Roy) are computed with [stats::summary.manova()] and
#' saved; the one chosen in `cva_test` is printed and kept in the summary.
#' Pillai's trace (the default) is the most robust to unequal covariance
#' matrices and unequal group sizes (Olson 1974). The test needs more
#' specimens than traits plus taxa; otherwise it is reported as `NA` with a
#' warning.
#'
#' **Pairwise Mahalanobis distances.** For every pair of taxa, the
#' Mahalanobis distance D between the taxon means is computed with the pooled
#' within-taxon covariance matrix of all taxa in the block (the MANOVA error
#' matrix). Each pair is tested with a two-sample Hotelling T^2 test based on
#' that pooled covariance, F = (m - p + 1) / (m p) T^2 with p and m - p + 1
#' degrees of freedom, where m = n - g is the error degrees of freedom. If
#' `cva_perm > 0`, a permutation test is added: taxon labels are shuffled
#' across all specimens, the pooled covariance and all distances are
#' recomputed, and the p-value is the proportion of permutations with a
#' distance at least as large as the observed one. p-values are adjusted for
#' the number of pairs with `cva_p_adjust`.
#'
#' **Confidence regions of the means.** Canonical scores are scaled so that
#' the pooled within-taxon variance of every axis is 1. The confidence
#' region of a taxon mean on the Can1 x Can2 plane is therefore a circle of
#' radius `sqrt(qchisq(cva_ellipse, 2) / n_taxon)` around its centroid
#' (an interval of half-width `qnorm((1 + cva_ellipse) / 2) / sqrt(n_taxon)`
#' when there is a single axis). Non-overlapping circles indicate taxa whose
#' means differ; the dashed ellipses show the spread of the specimens.
#'
#' Taxon colours are taken from the `"taxon_colors"` attribute attached to
#' `analysis_data` by [morph_matrix_setting()], so that each taxon keeps the
#' same colour used in other plots (e.g. [morph_pca()],
#' [morph_boxplots()]). If this attribute is missing, or lacks an entry for
#' a taxon retained in a given block, colours are generated automatically
#' from the `viridis` palette for the affected taxa, with a warning.
#'
#' Output files are written to a date-specific directory inside `Figs_CVA`.
#' For each analyzed block, the following files are generated:
#'
#' \itemize{
#'   \item a canonical-scores scatterplot (Can1 x Can2), with a normal
#'   confidence ellipse per taxon at level `cva_ellipse` and each taxon mean
#'   with its confidence region; with only one canonical axis (two taxa), a
#'   density plot of Can1 per taxon with the taxon means and their confidence
#'   intervals (`"CVA_scatter_"` prefix);
#'   \item a barplot of standardized canonical coefficients for Can1
#'   (`"CVA_coefficients_"` prefix);
#'   \item a barplot of structure coefficients for Can1, with reference lines
#'   at |r| = 0.3 (`"CVA_structure_"` prefix);
#'   \item an Excel workbook with the block summary, MANOVA tests, pairwise
#'   Mahalanobis distances and tests, the distance matrix, canonical scores,
#'   standardized coefficients, and structure coefficients (`"CVA_"` prefix,
#'   `.xlsx`; only if `save_xlsx = TRUE`).
#' }
#'
#' Plots are saved in the formats specified by `file_formats`. Once every
#' requested block has been processed, a `"CVA_summary.xlsx"` file
#' collecting one row per successfully analyzed block is written to the same
#' output directory (if `save_xlsx = TRUE`).
#'
#' @param analysis_data A numeric data frame containing morphological traits
#' as columns and specimens as rows, with `id` and `taxon` columns and
#' specimen identifiers as row names. Typically the `analysis_data` element
#' returned by [morph_matrix_setting()]. If this object carries a
#' `"taxon_colors"` attribute, those colours are reused; otherwise a
#' `viridis` palette is generated automatically.
#'
#' @param cva_blocks Character. Either `"all"`, to run CVA on every
#' individual block in `base_cols` plus all pairwise and full combinations
#' of these blocks, or a character vector naming one or more blocks in
#' `base_cols` to analyze individually. Default is `"all"`.
#'
#' @param cva_ellipse Numeric. Confidence level (between 0 and 1) used for
#' the per-taxon normal confidence ellipses drawn on the canonical-scores
#' scatterplot. Default is `0.95`.
#'
#' @param cva_min_n Integer. Minimum number of specimens a taxon must have,
#' within a given trait block, to be retained in the CVA for that block.
#' Taxa with fewer specimens are dropped block-by-block. Default is `3`.
#'
#' @param cva_test Character. MANOVA statistic printed and kept in the
#' summary: `"Pillai"` (default), `"Wilks"`, `"Hotelling-Lawley"` or
#' `"Roy"`. All four are saved in the Excel workbook.
#'
#' @param cva_perm Integer. Number of permutations for the pairwise
#' Mahalanobis distance test. `0` (default) skips it and only the Hotelling
#' T^2 test is reported.
#'
#' @param cva_p_adjust Character. Method used by [stats::p.adjust()] to
#' adjust the pairwise p-values for the number of pairs. Default is
#' `"holm"`.
#'
#' @param save_xlsx Logical. If `TRUE` (default), saves the per-block and
#' summary Excel workbooks.
#'
#' @param file_formats Character vector specifying which image formats to
#' save. One or more of `"pdf"` and `"jpeg"`. Default is
#' `c("pdf", "jpeg")`.
#'
#' @param verbose Logical. If `TRUE` (default), prints progress messages,
#' including removed taxa, skipped blocks, canonical-axis summaries, and the
#' output directory, to the console.
#'
#' @return
#' Invisibly returns a data frame summarizing the blocks successfully
#' analyzed, with one row per block and columns `block`, `n`, `n_groups`,
#' `can1_pct`, `can1_r`, `manova_test`, `manova_stat`, `manova_F`,
#' `manova_df1`, `manova_df2`, `manova_p`, `n_pairs` and `n_pairs_sig`
#' (pairs with adjusted Hotelling p < 0.05); or invisibly returns `NULL` if
#' no block could be analyzed. The MANOVA table and the pairwise distance
#' table of each block are kept in the `"details"` attribute.
#'
#' The function is primarily called for its side effects: canonical-scores
#' scatterplots, coefficient and structure barplots, and per-block and
#' summary Excel workbooks are written to disk for each analyzed trait
#' block.
#'
#' @references
#' Campbell, N. A. & Atchley, W. R. (1981). The geometry of canonical variate
#' analysis. *Systematic Zoology* 30: 268-280. \doi{10.1093/sysbio/30.3.268}
#'
#' @seealso
#' [morph_lda()],
#' [morph_dapc()],
#' [morph_permanova()],
#' [morph_matrix_setting()],
#' [morph_pca()],
#' [morph_boxplots()]
#'
#' @examples
#' \dontrun{
#' # Build the morphometric matrix
#' res <- morph_matrix_setting(
#'   xlsx_path = "output_data/all_data.xlsx",
#'   taxon_col = "taxon",
#'   trait_name_type = "code",
#'   veg_first = "petiole_length/PETIlng",
#'   flo_first = "inflorescence_length/INFLlng",
#'   fru_first = "fruit_stipe_length/FRSTlng"
#' )
#'
#' # Run CVA on every individual block and every block combination
#' morph_cva(
#'   analysis_data = res,
#'   cva_blocks = "all"
#' )
#'
#' # Run CVA on the vegetative block only, with a 90% confidence ellipse
#' morph_cva(
#'   analysis_data = res,
#'   cva_blocks = "veg",
#'   cva_ellipse = 0.90
#' )
#'
#' # Wilks' lambda and a permutation test for the pairwise distances
#' morph_cva(
#'   analysis_data = res,
#'   cva_blocks = "veg",
#'   cva_test = "Wilks",
#'   cva_perm = 999
#' )
#'
#' # Run CVA on selected blocks, requiring at least 5 specimens per taxon,
#' # saving PDF output only
#' morph_cva(
#'   analysis_data = res,
#'   cva_blocks = c("veg", "flo"),
#'   cva_min_n = 5,
#'   file_formats = "pdf"
#' )
#' }
#'
#' @importFrom stats manova var setNames p.adjust pf qchisq qnorm
#' @importFrom ggplot2 aes coord_flip element_blank element_text geom_col
#'   geom_hline geom_point geom_vline ggplot ggtitle labs scale_color_manual
#'   scale_fill_manual stat_ellipse theme theme_bw
#' @importFrom rlang .data
#' @importFrom cowplot save_plot
#' @importFrom openxlsx write.xlsx
#'
#' @export

morph_cva <- function(analysis_data,
                      cva_blocks = "all",
                      cva_ellipse = 0.95,
                      cva_min_n = 3,
                      cva_test = c("Pillai", "Wilks", "Hotelling-Lawley", "Roy"),
                      cva_perm = 0,
                      cva_p_adjust = "holm",
                      save_xlsx = TRUE,
                      file_formats = c("pdf", "jpeg"),
                      verbose = TRUE) {

# ---- Validate input ---------------------------------------------------------

if (!is.data.frame(analysis_data)) {
  stop("`analysis_data` must be a data frame.")
}

if (!"taxon" %in% names(analysis_data)) {
  stop("`analysis_data` must contain a `taxon` column")
}

if (is.null(rownames(analysis_data))) {
  stop("`analysis_data` must have specimen IDs as row names.")
}

base_cols <- attr(analysis_data, "base_cols")

if (!is.list(base_cols) || is.null(names(base_cols)) || any(names(base_cols) == "")) {
  stop(
    "`analysis_data` has no valid \"base_cols\" attribute. ",
    "Build `analysis_data` with `morph_matrix_setting()`, which attaches ",
    "this attribute automatically."
  )
}

if (!is.character(cva_blocks) || length(cva_blocks) < 1) {
  stop("`cva_blocks` must be \"all\" or a character vector of block names.")
}

if (!is.numeric(cva_ellipse) ||
    length(cva_ellipse) != 1L ||
    cva_ellipse <= 0 || cva_ellipse >= 1) {
  stop("`cva_ellipse` must be a single numeric value between 0 and 1.")
}

if (!is.numeric(cva_min_n) ||
    length(cva_min_n) != 1L ||
    cva_min_n < 1) {
  stop("`cva_min_n` must be a positive integer.")
}

cva_test <- match.arg(cva_test)

if (is.null(cva_perm)) cva_perm <- 0
if (!is.numeric(cva_perm) || length(cva_perm) != 1L || is.na(cva_perm) ||
    cva_perm < 0) {
  stop("`cva_perm` must be a single non-negative integer (0 skips the test).")
}
cva_perm <- as.integer(cva_perm)

if (!is.character(cva_p_adjust) || length(cva_p_adjust) != 1L ||
    !cva_p_adjust %in% stats::p.adjust.methods) {
  stop(
    "`cva_p_adjust` must be one of: ",
    paste(stats::p.adjust.methods, collapse = ", "), "."
  )
}

if (!is.logical(save_xlsx) || length(save_xlsx) != 1L || is.na(save_xlsx)) {
  stop("`save_xlsx` must be TRUE or FALSE.")
}

file_formats <- match.arg(
  file_formats,
  choices = c("pdf", "jpeg"),
  several.ok = TRUE
)

if (!is.logical(verbose) || length(verbose) != 1L) {
  stop("`verbose` must be TRUE or FALSE.")
}

# ---- Species vector ----------------------------------------------------------

species_all <- stats::setNames(
  as.character(analysis_data$taxon),
  rownames(analysis_data)
)

# ---- Output folder ------------------------------------------------------------

output_dir <- file.path("Figs_CVA", format(Sys.time(), "%d%b%Y"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (verbose) {
  message("Running CVA analysis")
}

# ---- Resolve blocks ----------------------------------------------------------

if (identical(cva_blocks, "all")) {
  combo_defs <- list(
    vegflo = c("veg", "flo"),
    vegfru = c("veg", "fru"),
    flofru = c("flo", "fru"),
    vegflofru = c("veg", "flo", "fru")
  )

combos <- lapply(combo_defs, function(parts) {
  if (!all(parts %in% names(base_cols))) return(NULL)
  unlist(base_cols[parts], use.names = FALSE)
})

run_blocks <- c(base_cols, combos)

# Drop combinations whose required source block(s) are missing
run_blocks <- run_blocks[!vapply(run_blocks, is.null, logical(1))]
} else {
requested <- intersect(cva_blocks, names(base_cols))
if (length(requested) == 0) {
  stop(
    "No valid blocks in `cva_blocks`. Use \"all\" or any of: ",
    paste(names(base_cols), collapse = ", ")
  )
}
run_blocks <- base_cols[requested]
}

if (verbose) {
  message("  Blocks to run: ", paste(names(run_blocks), collapse = ", "))
}

# ---- Helper: save a plot in the requested formats ----------------------------

save_outputs <- function(filename_stub, plot_obj, base_height, base_aspect_ratio, nrow = 1) {
  if ("pdf" %in% file_formats) {
    cowplot::save_plot(
      file.path(output_dir, paste0(filename_stub, ".pdf")),
      plot_obj,
      ncol = 1,
      nrow = nrow,
      base_height = base_height,
      base_aspect_ratio = base_aspect_ratio,
      base_width = NULL
    )
  }

if ("jpeg" %in% file_formats) {
  cowplot::save_plot(
    file.path(output_dir, paste0(filename_stub, ".jpeg")),
    plot_obj,
    ncol = 1,
    nrow = nrow,
    base_height = base_height,
    base_aspect_ratio = base_aspect_ratio,
    base_width = NULL
  )
}
}

# ---- Helper: pairwise Mahalanobis distances ----------------------------------

# Uses the pooled within-group covariance of all groups (the error matrix of
# the one-way MANOVA). Each pair is tested with a two-sample Hotelling T^2
# based on that pooled covariance and, optionally, with a permutation test
# in which group labels are shuffled across all specimens and the pooled
# covariance and all distances are recomputed.
#   X: numeric matrix (complete), g: factor.
pairwise_mahalanobis <- function(X, g, n_perm = 0, p_adjust = "holm") {

  X <- as.matrix(X)
  g <- droplevels(as.factor(g))
  lv <- levels(g)
  K <- length(lv)
  n <- nrow(X)
  p <- ncol(X)
  dfe <- n - K

  d2_all <- function(gr) {
    M <- rowsum(X, gr) / as.vector(table(gr))
    D <- X - M[as.integer(gr), , drop = FALSE]
    S <- crossprod(D) / dfe
    if (rcond(S) < 1e-10) return(NULL)
    Si <- solve(S)
    out <- matrix(0, K, K, dimnames = list(lv, lv))
    for (i in seq_len(K - 1)) {
      for (j in (i + 1):K) {
        d <- M[i, ] - M[j, ]
        out[i, j] <- out[j, i] <- drop(t(d) %*% Si %*% d)
      }
    }
    out
  }

  D2 <- if (dfe >= p) d2_all(g) else NULL
  if (is.null(D2)) return(NULL)

  pairs <- utils::combn(K, 2)
  nk <- as.vector(table(g))

  res <- data.frame(
    group_1 = lv[pairs[1, ]],
    group_2 = lv[pairs[2, ]],
    n_1 = nk[pairs[1, ]],
    n_2 = nk[pairs[2, ]],
    stringsAsFactors = FALSE
  )
  res$D2 <- D2[t(pairs)]
  res$D <- sqrt(res$D2)
  res$T2 <- res$n_1 * res$n_2 / (res$n_1 + res$n_2) * res$D2
  res$df1 <- p
  res$df2 <- dfe - p + 1
  res$F <- (dfe - p + 1) / (dfe * p) * res$T2
  res$p_value <- stats::pf(res$F, res$df1, res$df2, lower.tail = FALSE)
  res$p_adj <- stats::p.adjust(res$p_value, method = p_adjust)

  if (n_perm > 0) {
    exceed <- numeric(ncol(pairs))
    n_ok <- 0
    for (b in seq_len(n_perm)) {
      Dp <- d2_all(sample(g))
      if (is.null(Dp)) next
      n_ok <- n_ok + 1
      exceed <- exceed + (Dp[t(pairs)] >= res$D2 - 1e-12)
    }
    res$p_perm <- (exceed + 1) / (n_ok + 1)
    res$p_perm_adj <- stats::p.adjust(res$p_perm, method = p_adjust)
  }

  list(table = res, D = sqrt(D2))
}

# ---- Helper: run CVA for one block -------------------------------------------

run_cva_block <- function(block_name, block_columns) {

if (verbose) {
  message("\n  --- Block: ", block_name, " ---")
}

valid_cols <- intersect(block_columns, names(analysis_data))
block_data <- analysis_data[, valid_cols, drop = FALSE]

# Attach grouping variable
group_vals <- analysis_data[rownames(block_data), "taxon"]
block_data$group <- as.factor(group_vals)
block_data <- block_data[!is.na(block_data$group), ]
block_data$group <- droplevels(block_data$group)

# Remove small groups
group_counts <- table(block_data$group)
small_groups <- names(group_counts)[group_counts < cva_min_n]
if (length(small_groups) > 0) {
  if (verbose) {
    message("  Removing small groups: ", paste(small_groups, collapse = ", "))
  }
  block_data <- block_data[!block_data$group %in% small_groups, ]
  block_data$group <- droplevels(block_data$group)
}

groups <- block_data$group
n_groups <- length(levels(groups))

if (n_groups < 2) {
  warning("Skipping '", block_name, "': fewer than 2 groups.")
  return(NULL)
}

trait_data <- block_data[, valid_cols, drop = FALSE]

# Impute column means for NAs
trait_data[] <- lapply(trait_data, function(x) {
  x[is.na(x)] <- mean(x, na.rm = TRUE)
  x
})

# Remove zero-variance columns
keep_cols <- vapply(trait_data, function(x) {
  v <- stats::var(x, na.rm = TRUE)
  !is.na(v) && v > 0
}, logical(1))
trait_data <- trait_data[, keep_cols, drop = FALSE]
kept_cols_names <- valid_cols[keep_cols]

if (ncol(trait_data) < 2 || nrow(trait_data) < n_groups + 1) {
  warning("Skipping '", block_name, "': not enough data.")
  return(NULL)
}

if (verbose) {
  message(
    "  Specimens: ", nrow(trait_data),
    " | Traits: ", ncol(trait_data),
    " | Groups: ", n_groups
  )
}

# Scale traits
trait_scaled <- as.data.frame(scale(trait_data))
trait_scaled$group <- groups

# ---- Fit MANOVA + CVA ------------------------------------------------------

manova_fit <- tryCatch(
  stats::manova(
    as.matrix(trait_scaled[, kept_cols_names, drop = FALSE]) ~ group,
    data = trait_scaled
  ),
  error = function(e) {
    warning("MANOVA failed for '", block_name, "': ", conditionMessage(e))
    NULL
  }
)
if (is.null(manova_fit)) return(NULL)

cva_res <- tryCatch(
  .candisc_fit(manova_fit),
  error = function(e) {
    warning("CVA failed for '", block_name, "': ", conditionMessage(e))
    NULL
  }
)
if (is.null(cva_res)) return(NULL)

# ---- Print results ---------------------------------------------------------

n_axes <- length(cva_res$canrsq)
pct_var <- round(cva_res$pct, 1)  # already a percentage
can_corr <- round(sqrt(cva_res$canrsq), 3)

if (verbose) {
  cat("\n  Block          :", block_name, "\n")
  cat("  Specimens      :", nrow(trait_data), "\n")
  cat("  Groups         :", paste(levels(groups), collapse = ", "), "\n")
  cat("  Canonical axes :", n_axes, "\n")
  for (i in seq_len(n_axes)) {
    cat(sprintf(
      "  Can%d: %.1f%% variance | r = %.3f\n",
      i, pct_var[i], can_corr[i]
    ))
  }
}

# ---- MANOVA tests -----------------------------------------------------------

test_names <- c("Pillai", "Wilks", "Hotelling-Lawley", "Roy")
manova_tab <- do.call(rbind, lapply(test_names, function(tn) {
  st <- tryCatch(
    suppressWarnings(summary(manova_fit, test = tn)$stats),
    error = function(e) NULL
  )
  if (is.null(st)) {
    return(data.frame(test = tn, statistic = NA_real_, approx_F = NA_real_,
                      df1 = NA_real_, df2 = NA_real_, p_value = NA_real_))
  }
  data.frame(
    test = tn,
    statistic = unname(st[1, 2]),
    approx_F = unname(st[1, 3]),
    df1 = unname(st[1, 4]),
    df2 = unname(st[1, 5]),
    p_value = unname(st[1, 6])
  )
}))
main_test <- manova_tab[manova_tab$test == cva_test, , drop = FALSE]

if (is.na(main_test$p_value)) {
  warning(
    "Block '", block_name, "': the MANOVA test could not be computed ",
    "(too few specimens for the number of traits)."
  )
}

# ---- Pairwise Mahalanobis distances ------------------------------------------

pw <- pairwise_mahalanobis(
  trait_scaled[, kept_cols_names, drop = FALSE], groups,
  n_perm = cva_perm, p_adjust = cva_p_adjust
)

if (is.null(pw)) {
  warning(
    "Block '", block_name, "': pairwise Mahalanobis distances could not be ",
    "computed (pooled covariance matrix is singular)."
  )
}

if (verbose) {
  cat(sprintf(
    "  MANOVA (%s)  : %s\n", cva_test,
    if (is.na(main_test$p_value)) "not computed" else sprintf(
      "%.4f, approx F(%g, %g) = %.3f, p = %.3g",
      main_test$statistic, main_test$df1, main_test$df2,
      main_test$approx_F, main_test$p_value
    )
  ))
  if (!is.null(pw)) {
    cat("  Pairwise Mahalanobis distances (Hotelling T2, p adjusted by ",
        cva_p_adjust, "):\n", sep = "")
    pw_print <- pw$table[, intersect(
      c("group_1", "group_2", "D", "F", "p_adj", "p_perm_adj"),
      names(pw$table)
    )]
    pw_print$D <- round(pw_print$D, 3)
    pw_print$F <- round(pw_print$F, 3)
    pw_print$p_adj <- signif(pw_print$p_adj, 3)
    if (!is.null(pw_print$p_perm_adj)) {
      pw_print$p_perm_adj <- signif(pw_print$p_perm_adj, 3)
    }
    cat(paste0("    ", utils::capture.output(print(pw_print, row.names = FALSE)),
               collapse = "\n"), "\n")
  }
}

# ---- Taxon colours -------------------------------------------------------

color_vector <- attr(analysis_data, "taxon_colors")

if (is.null(color_vector)) {

  color_vector <- stats::setNames(
    viridisLite::viridis(n_groups),
    levels(groups)
  )

} else {

  missing_sp <- setdiff(levels(groups), names(color_vector))

  if (length(missing_sp) > 0) {
    warning(
      "No stored colour found for: ", paste(missing_sp, collapse = ", "),
      ". Assigning automatic colours for these taxa."
    )
    color_vector <- c(
      color_vector,
      stats::setNames(viridisLite::viridis(length(missing_sp)), missing_sp)
    )
  }

  color_vector <- color_vector[levels(groups)]
}

# ---- CVA scatter plot (Can1 vs Can2) ---------------------------------------

scores_df <- as.data.frame(cva_res$scores)
scores_df$group <- groups
scores_df$taxon <- as.character(species_all[rownames(scores_df)])

x_ax <- "Can1"
y_ax <- if (n_axes >= 2) "Can2" else "Can1"

# Taxon means and confidence regions of the means (within-taxon variance of
# every canonical axis is 1, so the region is a circle of radius r / sqrt(n))
n_by_group <- as.vector(table(groups))
cent_df <- data.frame(
  group = factor(levels(groups), levels = levels(groups)),
  x = as.vector(tapply(scores_df[[x_ax]], groups, mean)),
  y = if (n_axes >= 2) as.vector(tapply(scores_df[[y_ax]], groups, mean)) else 0,
  n = n_by_group
)
ci_mult <- if (n_axes >= 2) {
  sqrt(stats::qchisq(cva_ellipse, 2))
} else {
  stats::qnorm((1 + cva_ellipse) / 2)
}
cent_df$radius <- ci_mult / sqrt(cent_df$n)

theta <- seq(0, 2 * pi, length.out = 73)
circle_df <- do.call(rbind, lapply(seq_len(nrow(cent_df)), function(i) {
  data.frame(
    group = cent_df$group[i],
    x = cent_df$x[i] + cent_df$radius[i] * cos(theta),
    y = cent_df$y[i] + cent_df$radius[i] * sin(theta)
  )
}))

x_lab <- paste0("Can1 (", pct_var[1], "% | r = ", can_corr[1], ")")
y_lab <- if (n_axes >= 2) {
  paste0("Can2 (", pct_var[2], "% | r = ", can_corr[2], ")")
} else {
  "Can2"
}

manova_txt <- if (is.na(main_test$p_value)) {
  "MANOVA not computed"
} else {
  p_txt <- format.pval(main_test$p_value, digits = 3)
  sprintf(
    "MANOVA %s = %.3f, F(%g, %g) = %.2f, p %s",
    cva_test, main_test$statistic, main_test$df1, main_test$df2,
    main_test$approx_F,
    if (startsWith(p_txt, "<")) p_txt else paste("=", p_txt)
  )
}

if (n_axes >= 2) {

  p_scatter <- ggplot2::ggplot(
    scores_df,
    ggplot2::aes(x = .data[[x_ax]], y = .data[[y_ax]])
  ) +
    ggplot2::stat_ellipse(
      ggplot2::aes(color = .data[["group"]]),
      level = cva_ellipse,
      type = "norm",
      linetype = "dashed",
      linewidth = 0.8,
      show.legend = FALSE
    ) +
    ggplot2::geom_point(
      ggplot2::aes(fill = .data[["group"]]), shape = 21, size = 3,
      colour = "white", alpha = 0.8) +
    ggplot2::geom_path(
      data = circle_df,
      ggplot2::aes(x = .data[["x"]], y = .data[["y"]],
                   color = .data[["group"]]),
      linewidth = 0.9, inherit.aes = FALSE, show.legend = FALSE
    ) +
    ggplot2::geom_point(
      data = cent_df,
      ggplot2::aes(x = .data[["x"]], y = .data[["y"]], color = .data[["group"]]),
      shape = 3, size = 4, stroke = 1.2, inherit.aes = FALSE, show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(values = color_vector) +
    ggplot2::scale_color_manual(values = color_vector) +
    ggplot2::geom_vline(xintercept = 0, color = "gray40", linetype = "dashed") +
    ggplot2::geom_hline(yintercept = 0, color = "gray40", linetype = "dashed") +
    ggplot2::labs(
      x = x_lab, y = y_lab, fill = "taxon",
      title = paste0("CVA \u2014 ", block_name),
      subtitle = manova_txt,
      caption = paste0(
        "Crosses = taxon means; solid outlines = ", round(100 * cva_ellipse),
        "% confidence regions of the means; dashed ellipses = ",
        round(100 * cva_ellipse), "% of the specimens"
      )
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(face = "italic")
    )

  save_outputs(
    paste0("CVA_scatter_", block_name), p_scatter,
    base_height = 7, base_aspect_ratio = 1.3
  )

} else {

  # Only one canonical axis (exactly 2 taxa): a 2-D plot is degenerate, so
  # show the distribution of each taxon along Can1, with the taxon means and
  # their confidence intervals.
  p_scatter <- ggplot2::ggplot(
    scores_df,
    ggplot2::aes(x = .data[[x_ax]])
  ) +
    ggplot2::geom_rect(
      data = cent_df,
      ggplot2::aes(xmin = .data[["x"]] - .data[["radius"]],
                   xmax = .data[["x"]] + .data[["radius"]],
                   fill = .data[["group"]]),
      ymin = -Inf, ymax = Inf, alpha = 0.25,
      inherit.aes = FALSE, show.legend = FALSE
    ) +
    ggplot2::geom_density(
      ggplot2::aes(fill = .data[["group"]], color = .data[["group"]]),
      alpha = 0.35
    ) +
    ggplot2::geom_rug(
      ggplot2::aes(color = .data[["group"]]),
      show.legend = FALSE
    ) +
    ggplot2::geom_vline(
      data = cent_df,
      ggplot2::aes(xintercept = .data[["x"]], color = .data[["group"]]),
      linewidth = 0.9, show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(values = color_vector) +
    ggplot2::scale_color_manual(values = color_vector) +
    ggplot2::geom_vline(xintercept = 0, color = "gray40", linetype = "dashed") +
    ggplot2::labs(
      x = x_lab, y = "Density", fill = "taxon", color = "taxon",
      title = paste0("CVA \u2014 ", block_name, " (single canonical axis)"),
      subtitle = manova_txt,
      caption = paste0(
        "Solid lines = taxon means; shaded = ", round(100 * cva_ellipse),
        "% confidence intervals of the means"
      )
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(face = "italic")
    )

  save_outputs(
    paste0("CVA_scatter_", block_name), p_scatter,
    base_height = 5, base_aspect_ratio = 1.6
  )
}

# ---- Standardized coefficients plot ----------------------------------------

std_coef <- as.data.frame(cva_res$coeffs.std)
std_coef$trait <- gsub("_", " ", gsub("/.*", "", rownames(std_coef)))
std_coef <- std_coef[order(abs(std_coef$Can1), decreasing = TRUE), ]
std_coef$trait <- factor(std_coef$trait, levels = rev(std_coef$trait))

p_coef <- ggplot2::ggplot(
  std_coef,
  ggplot2::aes(
    x = .data[["trait"]],
    y = .data[["Can1"]],
    fill = .data[["Can1"]] > 0
  )
) +
  ggplot2::geom_col() +
  ggplot2::scale_fill_manual(
    values = c("TRUE" = "#1a9850", "FALSE" = "#d73027"),
    guide = "none"
  ) +
  ggplot2::coord_flip() +
  ggplot2::labs(
    x = NULL, y = "Standardized Canonical Coefficient (Can1)",
    title = paste0("CVA Coefficients \u2014 ", block_name)
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    panel.grid.major.y = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_text(size = 7)
  )

save_outputs(
  paste0("CVA_coefficients_", block_name), p_coef,
  base_height = max(4, nrow(std_coef) * 0.3),
  base_aspect_ratio = 1.5
)

# ---- Structure coefficients (trait-axis correlations) ----------------------

struct_coef <- as.data.frame(cva_res$structure)
struct_coef$trait <- gsub("_", " ", gsub("/.*", "", rownames(struct_coef)))
struct_coef <- struct_coef[order(abs(struct_coef$Can1), decreasing = TRUE), ]
struct_coef$trait <- factor(struct_coef$trait, levels = rev(struct_coef$trait))

p_struct <- ggplot2::ggplot(
  struct_coef,
  ggplot2::aes(
    x = .data[["trait"]],
    y = .data[["Can1"]],
    fill = .data[["Can1"]] > 0
  )
) +
  ggplot2::geom_col() +
  ggplot2::scale_fill_manual(
    values = c("TRUE" = "#1a9850", "FALSE" = "#d73027"),
    guide = "none"
  ) +
  ggplot2::geom_hline(
    yintercept = c(-0.3, 0.3), linetype = "dashed",
    color = "gray50", linewidth = 0.5
  ) +
  ggplot2::coord_flip() +
  ggplot2::labs(
    x = NULL, y = "Structure Coefficient (Can1)",
    title = paste0("CVA Structure \u2014 ", block_name),
    subtitle = "Dashed lines = |r| = 0.3 (minimum meaningful loading)"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    panel.grid.major.y = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_text(size = 7)
  )

save_outputs(
  paste0("CVA_structure_", block_name), p_struct,
  base_height = max(4, nrow(struct_coef) * 0.3),
  base_aspect_ratio = 1.5
)

# ---- Save Excel ------------------------------------------------------------

pw_table <- if (is.null(pw)) NULL else pw$table
n_pairs <- n_groups * (n_groups - 1) / 2
n_pairs_sig <- if (is.null(pw_table)) NA_integer_ else sum(pw_table$p_adj < 0.05)

summary_row <- data.frame(
  block = block_name,
  n = nrow(trait_data),
  n_groups = n_groups,
  can1_pct = pct_var[1],
  can1_r = can_corr[1],
  manova_test = cva_test,
  manova_stat = round(main_test$statistic, 4),
  manova_F = round(main_test$approx_F, 4),
  manova_df1 = main_test$df1,
  manova_df2 = main_test$df2,
  manova_p = signif(main_test$p_value, 4),
  n_pairs = n_pairs,
  n_pairs_sig = n_pairs_sig,
  stringsAsFactors = FALSE
)

if (save_xlsx) {
  dist_out <- if (is.null(pw)) {
    data.frame(note = "not computed (singular pooled covariance)")
  } else {
    data.frame(taxon = rownames(pw$D), round(pw$D, 4),
               row.names = NULL, check.names = FALSE)
  }

  openxlsx::write.xlsx(
    list(
      summary = data.frame(
        block = block_name,
        n = nrow(trait_data),
        n_groups = n_groups,
        n_axes = n_axes,
        can1_pct = pct_var[1],
        can1_r = can_corr[1],
        can2_pct = if (n_axes >= 2) pct_var[2] else NA,
        can2_r = if (n_axes >= 2) can_corr[2] else NA
      ),
      manova = manova_tab,
      mahalanobis_pairs = if (is.null(pw_table)) dist_out else pw_table,
      mahalanobis_D = dist_out,
      scores = scores_df,
      std_coefficients = as.data.frame(cva_res$coeffs.std),
      structure_coefs = as.data.frame(cva_res$structure)
    ),
    file.path(output_dir, paste0("CVA_", block_name, ".xlsx"))
  )
}

if (verbose) {
  message("  Done: ", block_name)
}

list(
  summary = summary_row,
  details = list(manova = manova_tab, pairwise = pw_table,
                 distances = if (is.null(pw)) NULL else pw$D)
)
}

# ---- Run all blocks ----------------------------------------------------------

all_results <- Filter(
  Negate(is.null),
  mapply(
    run_cva_block,
    names(run_blocks), run_blocks,
    SIMPLIFY = FALSE
  )
)

# ---- Save summary ------------------------------------------------------------

if (length(all_results) > 0) {
  summary_df <- do.call(rbind, lapply(all_results, function(x) x$summary))
  rownames(summary_df) <- NULL
  attr(summary_df, "details") <- lapply(all_results, function(x) x$details)
  if (save_xlsx) {
    openxlsx::write.xlsx(summary_df, file.path(output_dir, "CVA_summary.xlsx"))
  }
} else {
  summary_df <- NULL
}

if (verbose) {
  message("\nCVA analysis done. Outputs saved in: ", output_dir)
}

invisible(summary_df)
}


# Canonical discriminant analysis for a one-way MANOVA fit.
# Same algorithm as candisc::candisc() (type-II SSCP matrices for a single
# term): canonical axes are the eigenvectors of H relative to E, where E is
# the within-group and H the between-group SSCP matrix.
.candisc_fit <- function(fit) {
  mf <- stats::model.frame(fit)
  Y  <- stats::model.response(mf)
  group <- mf[["group"]]

  E <- crossprod(stats::residuals(fit))
  Yc <- scale(Y, center = TRUE, scale = FALSE)
  H <- crossprod(Yc) - E
  dfe <- fit$df.residual
  dfh <- nlevels(droplevels(group)) - 1

  # Whitening of E: eInv = V diag(1 / sqrt(lambda)), so t(eInv) E eInv = I.
  # When E is rank-deficient (more traits than error df, or collinear
  # traits), only the eigenvectors with non-negligible eigenvalues are kept,
  # so the canonical axes are found in the subspace where E is invertible.
  # This keeps the result deterministic across R versions and BLAS/LAPACK
  # builds instead of depending on how near-zero eigenvalues are rounded.
  eE <- eigen(E, symmetric = TRUE)
  tol <- max(eE$values[1], 0) * max(dim(E)) * .Machine$double.eps * 100
  keep <- eE$values > tol
  if (!any(keep)) stop("within-group SSCP matrix has no positive eigenvalues")
  eInv <- eE$vectors[, keep, drop = FALSE] %*%
    diag(1 / sqrt(eE$values[keep]), nrow = sum(keep))
  dc <- eigen(t(eInv) %*% H %*% eInv, symmetric = TRUE)

  ndim <- min(dfh, sum(dc$values > 0))
  if (ndim < 1) stop("no canonical dimensions with positive eigenvalues")
  cn <- paste0("Can", seq_len(ndim))

  coeffs.raw <- (eInv %*% dc$vectors * sqrt(dfe))[, seq_len(ndim), drop = FALSE]
  dimnames(coeffs.raw) <- list(colnames(Y), cn)
  coeffs.std <- diag(sqrt(diag(E / dfe)), nrow = ncol(Y)) %*% coeffs.raw
  dimnames(coeffs.std) <- list(colnames(Y), cn)

  scores <- Yc %*% coeffs.raw
  colnames(scores) <- cn

  list(
    eigenvalues = dc$values,
    canrsq      = dc$values[seq_len(ndim)] / (1 + dc$values[seq_len(ndim)]),
    pct         = 100 * dc$values / sum(dc$values),
    rank        = ndim,
    coeffs.raw  = coeffs.raw,
    coeffs.std  = coeffs.std,
    structure   = stats::cor(Yc, scores),
    scores      = data.frame(group = group, as.data.frame(scores),
                             row.names = rownames(Y))
  )
}
