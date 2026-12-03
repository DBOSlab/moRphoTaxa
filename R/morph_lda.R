#' Linear discriminant analysis of morphological trait blocks, with
#' cross-validated classification
#'
#' @description
#' Performs linear discriminant analysis (LDA) on morphological trait blocks
#' derived from a morphometric matrix, and generates a standard set of
#' diagnostic figures and tables for each block. Designed to work directly on
#' the objects produced by [morph_matrix_setting()].
#'
#' For each block, the function imputes missing trait values, standardizes the
#' traits, fits an LDA with [MASS::lda()] against the grouping column, and
#' saves a scores plot, a loadings plot and spreadsheets.
#'
#' With `lda_cv = TRUE` (default) it also estimates how well specimens can be
#' *predicted* by the discriminant function, which is the evidence that groups
#' are separable rather than merely different in the training data: a
#' cross-validated confusion matrix, accuracy and balanced accuracy, a
#' permutation test, and the cross-validated posterior probability of every
#' specimen.
#'
#' `morph_lda()` answers the question *can a specimen be assigned to the
#' right taxon from its traits?* It always uses all traits of the block. To
#' test whether taxa differ and which pairs differ, use [morph_cva()]; to
#' reduce many traits to a few principal components first, or to find groups
#' without using the taxa, use [morph_dapc()].
#'
#' @details
#' `analysis_data` must come from [morph_matrix_setting()]; trait blocks are
#' read from its `"base_cols"` attribute. The groups discriminated are those
#' of the grouping column chosen with `taxon_col` in [morph_matrix_setting()]
#' (species, morphotype or any other a priori grouping), so the grouping is
#' defined when the matrix is built, not here. `lda_blocks = "all"` runs every
#' block and every combination of blocks; a character vector runs only the
#' named blocks. Within each block, specimens with a missing group or with no
#' trait observed are removed, groups with fewer than `lda_min_n` specimens
#' are dropped, and the block is skipped if fewer than 2 groups remain.
#'
#' **Imputation.** Missing trait values are imputed with the trait mean
#' (`lda_impute = "mean"`) or the specimen's group mean (`"group_mean"`). The
#' latter uses group identity to fill traits before predicting group identity
#' and can inflate separation. Traits that are constant after imputation are
#' dropped and the rest are centered and scaled.
#'
#' **Cross-validation.** Each specimen is held out in turn (leave-one-out)
#' and classified by an LDA fitted on the remaining specimens. With
#' `lda_impute = "mean"` the imputation does not use group labels and LDA
#' classifications do not depend on how traits are centred or scaled, so
#' the leave-one-out is computed exactly in closed form (a rank-one update of
#' the pooled within-group covariance for each held-out specimen), which is
#' orders of magnitude faster than refitting the model n times. With
#' `"group_mean"` the imputation uses group identity, so it is redone inside
#' every fold from the training specimens only (held-out specimens are imputed
#' with the training mean); this is much slower. Specimens are treated as
#' independent; if several come from the same population or individual, the
#' estimates will be optimistic. The reported estimates are `acc_cv` and
#' `bal_acc_cv`; `acc_resub` (accuracy on the training data) is
#' optimistic, and a warning is issued when the number of traits approaches
#' the number of specimens.
#'
#' **Permutation test.** Group labels are shuffled among specimens `lda_perm`
#' times, the whole cross-validation is repeated, and the observed
#' cross-validated balanced accuracy is compared with this null distribution.
#' `p = (1 + #{null >= observed}) / (1 + lda_perm)`, so the smallest possible
#' value is `1 / (1 + lda_perm)` (0.001 with 999 permutations; report it as
#' `p <= 0.001`). Call `set.seed()` beforehand for reproducible results.
#'
#' **Posterior probabilities.** Specimens that are misclassified, or whose
#' largest cross-validated posterior is below 0.90, are flagged `uncertain`;
#' the full table is saved so any other threshold can be applied afterwards.
#' A membership plot shows these cross-validated posteriors as one stacked
#' bar per specimen, with one panel per group, so specimens of doubtful
#' identity stand out.
#'
#' **Many traits, few specimens.** When the number of traits approaches the
#' number of specimens, the pooled covariance is poorly estimated and the
#' LDA overfits; a warning suggests [morph_dapc()] with
#' `dapc_use_taxon = TRUE`, which reduces the traits to principal components
#' chosen by cross-validation before the discriminant step.
#'
#' **Complete-case check.** If some specimens had values imputed, the
#' cross-validation is also run on complete cases only (`n_cc`, `acc_cv_cc`,
#' `bal_acc_cv_cc`) to show whether imputation affects the result.
#'
#' Output files go to a date-specific directory inside `Figs.LDA`: scores,
#' loadings and (with `lda_cv`) membership (`LDA_membership_*`) and
#' permutation-null plots, spreadsheets of scores
#' (`LDA_scores_*`), loadings (`LDA_loadings_*`) and cross-validation results
#' (`LDA_cv_*`, sheets `Summary`, `Confusion`, `Posteriors`), and a combined
#' `LDA_summary.xlsx`.
#'
#' @param analysis_data A data frame as returned by [morph_matrix_setting()].
#' @param lda_blocks `"all"` (default) or a character vector of block names.
#' @param lda_lds Discriminant axes to plot, length 1 or 2. Default
#' `c("LD1", "LD2")`.
#' @param lda_ellipse Confidence level of the ellipses on two-dimensional
#' scores plots. Default `0.95`.
#' @param lda_min_n Minimum specimens per group within a block. Default `3`.
#' @param lda_impute `"mean"` (default) or `"group_mean"`.
#' @param lda_cv Logical. Run the cross-validated classification, permutation
#' test and posterior table. Default `TRUE`.
#' @param lda_perm Number of label permutations for the cross-validation
#' test; `0` skips the test. Ignored when `lda_cv = FALSE`. Default `999`.
#' @param save_xlsx Write spreadsheets. Default `TRUE`.
#' @param file_formats `"pdf"` and/or `"jpeg"`. Default both.
#' @param verbose Print progress and per-block results. Default `TRUE`.
#'
#' @return
#' Invisibly, a data frame with one row per block (or `NULL`): `block`,
#' `n`, `n_traits`, `n_groups`, `n_lds`, `ld1_var`, `n_imputed`,
#' `acc_resub`, `cv_scheme`, `acc_cv`, `bal_acc_cv`, `p_perm`,
#' `n_misclassified`, `n_uncertain`, `n_cc`, `acc_cv_cc`, `bal_acc_cv_cc`.
#' The attribute `"details"` holds, per block, the confusion matrix, the
#' posterior table and the permutation null, e.g.
#' `attr(out, "details")[["veg"]]$posteriors`.
#'
#' @references
#' Fisher, R. A. (1936). The use of multiple measurements in taxonomic
#' problems. *Annals of Eugenics* 7: 179-188.
#' \doi{10.1111/j.1469-1809.1936.tb02137.x}
#'
#' Venables, W. N. & Ripley, B. D. (2002). *Modern Applied Statistics with
#' S*. 4th ed. Springer, New York.
#'
#' @seealso
#' [morph_cva()], [morph_dapc()], [morph_matrix_setting()], [morph_pca()],
#' [morph_kmeans()], [morph_nmm()], [morph_anova()], [morph_kruskal()]
#'
#' @examples
#' \dontrun{
#' res <- morph_matrix_setting(
#'   xlsx_path = "output_data/all_data.xlsx",
#'   taxon_col = "species",
#'   trait_name_type = "code",
#'   veg_first = "petiole_length/PETIlng",
#'   flo_first = "inflorescence_length/INFLlng",
#'   fru_first = "fruit_stipe_length/FRSTlng"
#' )
#'
#' set.seed(42)
#' out <- morph_lda(res, lda_blocks = "veg")
#' out
#'
#' # Only the descriptive LDA, no cross-validation
#' morph_lda(res, lda_blocks = "veg", lda_cv = FALSE)
#'
#' # More permutations for the final run
#' morph_lda(res, lda_blocks = "veg", lda_perm = 9999)
#'
#' # Misclassified or low-confidence specimens
#' subset(attr(out, "details")[["veg"]]$posteriors, uncertain)
#' }
#'
#' @importFrom stats setNames var sd predict complete.cases
#' @importFrom MASS lda
#' @importFrom ggplot2 aes coord_flip element_blank element_text geom_col
#'   geom_density geom_histogram geom_hline geom_point geom_rug geom_vline
#'   ggplot labs scale_color_manual scale_fill_manual stat_ellipse theme
#'   theme_bw
#' @importFrom cowplot save_plot
#' @importFrom openxlsx write.xlsx
#' @importFrom rlang .data
#'
#' @export

morph_lda <- function(analysis_data,
                      lda_blocks = "all",
                      lda_lds = c("LD1", "LD2"),
                      lda_ellipse = 0.95,
                      lda_min_n = 3,
                      lda_impute = c("mean", "group_mean"),
                      lda_cv = TRUE,
                      lda_perm = 999,
                      save_xlsx = TRUE,
                      file_formats = c("pdf", "jpeg"),
                      verbose = TRUE) {

# ---- Validate input ---------------------------------------------------------

if (!is.data.frame(analysis_data)) {
  stop("`analysis_data` must be a data frame.")
}

# ---- Grouping column ---------------------------------------------------------
# morph_matrix_setting() renames the column chosen in `taxon_col` to "taxon".

if (!"taxon" %in% names(analysis_data)) {
  stop("`analysis_data` must contain a `taxon` column")
}

group_name <- "taxon"
group_col <- "taxon"
group_label <- "taxon"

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

if (!is.character(lda_blocks) || length(lda_blocks) < 1) {
  stop("`lda_blocks` must be \"all\" or a character vector of block names.")
}

if (!is.character(lda_lds) || length(lda_lds) < 1 || length(lda_lds) > 2) {
  stop("`lda_lds` must be a character vector of length 1 or 2, e.g. c(\"LD1\", \"LD2\").")
}

if (!is.numeric(lda_ellipse) ||
    length(lda_ellipse) != 1L ||
    lda_ellipse <= 0 ||
    lda_ellipse >= 1) {
  stop("`lda_ellipse` must be a single number between 0 and 1.")
}

if (!is.numeric(lda_min_n) || length(lda_min_n) != 1L || lda_min_n < 2) {
  stop("`lda_min_n` must be a single integer >= 2.")
}

lda_impute <- match.arg(lda_impute)

if (!is.logical(lda_cv) || length(lda_cv) != 1L) {
  stop("`lda_cv` must be TRUE or FALSE.")
}

if (is.null(lda_perm)) lda_perm <- 0
if (!is.numeric(lda_perm) || length(lda_perm) != 1L || lda_perm < 0) {
  stop("`lda_perm` must be a single non-negative integer (0 skips the test).")
}
lda_perm <- as.integer(lda_perm)

# Posterior below which a specimen is flagged as low-confidence
post_threshold <- 0.90

if (!is.logical(save_xlsx) || length(save_xlsx) != 1L) {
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

# ---- Output folder ------------------------------------------------------------

output_dir <- file.path("Figs.LDA", format(Sys.time(), "%d%b%Y"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (verbose) {
  message("Running LDA")
}

# ---- Resolve blocks ----------------------------------------------------------

if (identical(lda_blocks, "all")) {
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
  requested <- intersect(lda_blocks, names(base_cols))
  if (length(requested) == 0) {
    stop(
      "No valid blocks in `lda_blocks`. Use \"all\" or any of: ",
      paste(names(base_cols), collapse = ", ")
    )
  }
  run_blocks <- base_cols[requested]
}

if (verbose) {
  message("  Blocks to run: ", paste(names(run_blocks), collapse = ", "))
}

# ---- Helper: trait display label ---------------------------------------------

trait_label <- function(x) {
  gsub("_", " ", gsub("/.*", "", x))
}

# ---- Helper: discriminant axis index and % variance label --------------------

ld_index <- function(ld_name) as.integer(gsub("^LD", "", ld_name))

ld_label <- function(ld_name, prop_var) {
  paste0(ld_name, " (", round(prop_var[ld_index(ld_name)], 1), "%)")
}

# ---- Helper: taxon/group colours ----------------------------------------------

resolve_colors <- function(levels_present) {

  color_vector <- attr(analysis_data, "taxon_colors")

  if (is.null(color_vector)) {
    return(stats::setNames(viridisLite::viridis(length(levels_present)), levels_present))
  }

  missing_lv <- setdiff(levels_present, names(color_vector))

  if (length(missing_lv) > 0) {
    warning(
      "No stored colour found for: ", paste(missing_lv, collapse = ", "),
      ". Assigning automatic colours for these groups."
    )
    color_vector[missing_lv] <- viridisLite::viridis(length(missing_lv))
  }

  color_vector[levels_present]
}

# ---- Helper: impute missing trait values --------------------------------------

impute_traits <- function(trait_data, group) {

  out <- as.data.frame(lapply(trait_data, function(x) {

    if (!anyNA(x)) return(x)

    if (lda_impute == "mean") {
      x[is.na(x)] <- mean(x, na.rm = TRUE)
      return(x)
    }

    # "group_mean": fill within each group; fall back to the overall mean
    # for a group with no non-missing values for this trait at all
    overall_mean <- mean(x, na.rm = TRUE)

    for (lv in levels(group)) {
      idx <- which(group == lv & is.na(x))
      if (length(idx) == 0) next

      lv_mean <- mean(x[group == lv], na.rm = TRUE)

      if (is.nan(lv_mean)) {
        warning(
          "Group '", lv, "' has no non-missing values for one trait; ",
          "using the overall mean for its specimens instead."
        )
        lv_mean <- overall_mean
      }

      x[idx] <- lv_mean
    }

    x
  }))

  # keep specimen IDs (as.data.frame(lapply(...)) would reset them to 1..n)
  rownames(out) <- rownames(trait_data)
  out
}

# ---- Helper: drop zero-variance traits -----------------------------------------

drop_constant <- function(df) {
  keep <- vapply(df, function(x) {
    v <- stats::var(x, na.rm = TRUE)
    !is.na(v) && v > 0
  }, logical(1))

  df[, keep, drop = FALSE]
}

# ---- Helper: save a plot in the requested formats -------------------------------

save_outputs <- function(filename_stub, plot_obj, base_height, base_aspect_ratio) {
  if ("pdf" %in% file_formats) {
    cowplot::save_plot(
      file.path(output_dir, paste0(filename_stub, ".pdf")),
      plot_obj,
      ncol = 1,
      nrow = 1,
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
      nrow = 1,
      base_height = base_height,
      base_aspect_ratio = base_aspect_ratio,
      base_width = NULL
    )
  }
}

# ---- Helper: preprocess one cross-validation fold -------------------------------
# Imputes, drops constant traits and scales using the TRAINING specimens only;
# held-out specimens are imputed with the training mean and scaled with the
# training centre and scale (group identity is never used for them).

preprocess_fold <- function(train_raw, g_train, test_raw) {

  # matrix operations only: this runs lda_perm x n_folds times
  mu_obs <- colMeans(train_raw, na.rm = TRUE)
  tr <- train_raw

  na_tr <- is.na(tr)
  if (any(na_tr)) {
    fill <- matrix(mu_obs, nrow(tr), ncol(tr), byrow = TRUE)

    if (lda_impute == "group_mean") {
      for (lv in levels(g_train)) {
        idx <- which(g_train == lv)
        gm <- colMeans(tr[idx, , drop = FALSE], na.rm = TRUE)
        gm[is.nan(gm)] <- mu_obs[is.nan(gm)]
        fill[idx, ] <- matrix(gm, length(idx), ncol(tr), byrow = TRUE)
      }
    }

    tr[na_tr] <- fill[na_tr]
  }

  n_tr <- nrow(tr)
  ctr <- colMeans(tr)
  trc <- tr - rep(ctr, each = n_tr)
  v <- colSums(trc^2) / (n_tr - 1)
  keep <- which(!is.na(v) & v > 0)

  if (length(keep) < 1) return(NULL)

  scl <- sqrt(v[keep])
  ctr <- ctr[keep]

  te <- test_raw[, keep, drop = FALSE]
  na_te <- is.na(te)
  if (any(na_te)) {
    te[na_te] <- matrix(mu_obs[keep], nrow(te), length(keep), byrow = TRUE)[na_te]
  }

  list(
    train = trc[, keep, drop = FALSE] / rep(scl, each = n_tr),
    test = (te - rep(ctr, each = nrow(te))) / rep(scl, each = nrow(te))
  )
}

# ---- Helper: lightweight LDA used inside the cross-validation folds -----------
# Same model as MASS::lda() (pooled within-group covariance, priors equal to
# the training group proportions), without the overhead of the full object, as
# it is fitted lda_perm x n_folds times. Returns NULL if the pooled covariance
# is singular (e.g. more traits than specimens).

fit_predict_lda <- function(x_tr, g_tr, x_te) {

  k <- nlevels(g_tr)
  n <- nrow(x_tr)
  p <- ncol(x_tr)

  if (n - k < 1) return(NULL)

  M <- matrix(0, k, p)
  Sw <- matrix(0, p, p)

  for (i in seq_len(k)) {
    xi <- x_tr[g_tr == levels(g_tr)[i], , drop = FALSE]
    mi <- colMeans(xi)
    M[i, ] <- mi
    xc <- sweep(xi, 2, mi)
    Sw <- Sw + crossprod(xc)
  }

  S <- Sw / (n - k)

  if (rcond(S) < 1e-10) return(NULL)

  Sinv_M <- tryCatch(solve(S, t(M)), error = function(e) NULL)
  if (is.null(Sinv_M)) return(NULL)

  prior <- tabulate(g_tr, nbins = k) / n
  const <- -0.5 * colSums(t(M) * Sinv_M) + log(prior)

  sc <- x_te %*% Sinv_M + matrix(const, nrow(x_te), k, byrow = TRUE)
  sc <- sc - apply(sc, 1, max)
  pr <- exp(sc)
  pr <- pr / rowSums(pr)
  colnames(pr) <- levels(g_tr)

  list(
    class = factor(levels(g_tr)[max.col(pr, ties.method = "first")], levels = levels(g_tr)),
    posterior = pr
  )
}

# ---- Helper: cross-validated classification --------------------------------------
# X: data frame of RAW traits (NAs allowed); preprocessing is redone in every
# fold from the training specimens only. g: factor. folds: list of integer
# vectors with the row indices held out together.

cv_classify <- function(X, g, folds) {

  if (is.data.frame(X)) X <- as.matrix(X)
  classes <- levels(g)
  n <- nrow(X)

  pred <- factor(rep(NA_character_, n), levels = classes)
  post <- matrix(
    NA_real_, nrow = n, ncol = length(classes),
    dimnames = list(rownames(X), classes)
  )

  for (te in folds) {

    tr <- setdiff(seq_len(n), te)
    g_tr <- droplevels(g[tr])

    # a training set needs both groups, each with at least 2 specimens
    if (nlevels(g_tr) < 2 || any(tabulate(g_tr, nlevels(g_tr)) < 2)) next

    pp <- preprocess_fold(X[tr, , drop = FALSE], g_tr, X[te, , drop = FALSE])
    if (is.null(pp)) next

    pr <- tryCatch(
      fit_predict_lda(pp$train, g_tr, pp$test),
      error = function(e) NULL
    )
    if (is.null(pr)) next

    pred[te] <- as.character(pr$class)
    post[te, colnames(pr$posterior)] <- pr$posterior
  }

  list(pred = pred, post = post)
}

# ---- Helper: exact closed-form leave-one-out LDA -------------------------------
# Equivalent to refitting the LDA (pooled within-group covariance, priors equal
# to the training group proportions) once per held-out specimen, but computed
# for all specimens at once: removing specimen i from group c changes the
# within-group scatter W by a rank-one term, W_i = W - a d d', with
# d = x_i - m_c and a = n_c / (n_c - 1), so W_i^-1 follows from W^-1 by the
# Sherman-Morrison formula. X must be complete (no NA).

fast_loo_lda <- function(X, g) {

  X <- as.matrix(X)
  lv <- levels(g)
  K <- length(lv)
  n <- nrow(X)
  p <- ncol(X)
  gi <- as.integer(g)
  nk <- tabulate(gi, K)

  pred <- factor(rep(NA_character_, n), levels = lv)
  post <- matrix(NA_real_, n, K, dimnames = list(rownames(X), lv))

  df_w <- n - 1 - K
  if (df_w < 1 || any(nk < 2)) return(list(pred = pred, post = post))

  # Group means and within-group residuals on the full data
  ind <- matrix(0, n, K)
  ind[cbind(seq_len(n), gi)] <- 1
  M <- crossprod(ind, X) / nk
  D <- X - M[gi, , drop = FALSE]
  W <- crossprod(D)

  if (rcond(W) < 1e-10) return(list(pred = pred, post = post))
  A <- solve(W)

  # Rank-one downdate terms for each held-out specimen
  a <- nk[gi] / (nk[gi] - 1)
  U <- D %*% A
  den <- 1 - a * rowSums(U * D)
  ok <- den > 1e-10
  cf <- a / den

  # Discriminant score of each specimen for each group, using the means and
  # covariance of the training set without that specimen
  sc <- matrix(NA_real_, n, K)
  for (k in seq_len(K)) {
    own <- gi == k
    Mk <- matrix(M[k, ], n, p, byrow = TRUE)
    Mk[own, ] <- Mk[own, , drop = FALSE] - D[own, , drop = FALSE] / (nk[k] - 1)
    Y <- X - 0.5 * Mk
    q <- rowSums((Y %*% A) * Mk) + cf * rowSums(Y * U) * rowSums(U * Mk)
    sc[, k] <- df_w * q + log((nk[k] - own) / (n - 1))
  }

  sc <- sc - apply(sc, 1, max)
  pr <- exp(sc)
  pr <- pr / rowSums(pr)
  pr[!ok, ] <- NA_real_

  post[] <- pr
  cls <- max.col(pr, ties.method = "first")
  cls[!ok] <- NA_integer_
  pred[] <- lv[cls]

  list(pred = pred, post = post)
}

# ---- Helper: accuracy, balanced accuracy and confusion matrix ------------------

cv_performance <- function(g, pred) {

  ok <- !is.na(pred)

  if (!any(ok)) {
    return(list(acc = NA_real_, bal = NA_real_, tab = NULL, n_ok = 0L))
  }

  tab <- table(
    observed = g,
    predicted = factor(pred, levels = levels(g))
  )

  recall <- vapply(levels(g), function(lv) {
    i <- which(g == lv & ok)
    if (length(i) == 0) NA_real_ else mean(pred[i] == lv)
  }, numeric(1))

  list(
    acc = mean(pred[ok] == g[ok]),
    bal = mean(recall, na.rm = TRUE),
    tab = tab,
    recall = recall,
    n_ok = sum(ok)
  )
}

# ---- Helper: membership (assignment probability) plot ------------------------

# Stacked bar plot with one bar per specimen showing its probability of
# belonging to each group, with one panel per observed taxon.
#   post:     numeric matrix, one row per specimen (row names = IDs), one
#             column per group; rows that are all NA are dropped.
#   panel:    character vector, the taxon of each specimen (panels).
#   colors:   named colour vector for the columns of `post`.
#   fill_lab: legend title.
membership_plot <- function(post, panel, colors, title, subtitle = NULL,
                             fill_lab = "taxon") {

  post <- as.matrix(post)
  keep <- rowSums(!is.na(post)) > 0
  post <- post[keep, , drop = FALSE]
  panel <- as.character(panel)[keep]
  ids <- rownames(post)
  classes <- colnames(post)

  # order specimens within each panel by their highest-probability group
  best <- classes[max.col(replace(post, is.na(post), 0), ties.method = "first")]
  best_p <- apply(post, 1, max, na.rm = TRUE)
  ord <- order(panel, match(best, classes), -best_p, method = "radix")

  long <- data.frame(
    id = rep(ids, times = length(classes)),
    panel = rep(panel, times = length(classes)),
    assigned = rep(classes, each = length(ids)),
    probability = as.vector(post),
    stringsAsFactors = FALSE
  )
  long$id <- factor(long$id, levels = ids[ord])
  long$assigned <- factor(long$assigned, levels = rev(classes))

  ggplot2::ggplot(
    long,
    ggplot2::aes(
      x = .data[["id"]], y = .data[["probability"]],
      fill = .data[["assigned"]]
    )
  ) +
    ggplot2::geom_col(width = 1) +
    ggplot2::scale_fill_manual(values = colors, breaks = classes) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::facet_grid(
      cols = ggplot2::vars(.data[["panel"]]),
      scales = "free_x", space = "free_x"
    ) +
    ggplot2::labs(
      x = "Specimens", y = "Membership probability",
      fill = fill_lab, title = title, subtitle = subtitle
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.spacing = grid::unit(0.5, "lines"),
      strip.text = ggplot2::element_text(face = "italic", size = 8),
      legend.text = ggplot2::element_text(
        face = if (fill_lab == "taxon") "italic" else "plain"
      ),
      panel.grid = ggplot2::element_blank()
    )
}

# ---- Helper: LDA for one trait block --------------------------------------------

run_lda_block <- function(block_name, block_columns) {

  valid_cols <- intersect(block_columns, names(analysis_data))
  block_data <- analysis_data[, valid_cols, drop = FALSE]

  # Grouping variable, read directly from analysis_data so it stays aligned
  # with block_data by specimen ID (row name) regardless of row order
  block_data[["taxon"]] <- as.factor(analysis_data[rownames(block_data), group_col])

  # Drop specimens with a missing group or with no observation for any trait
  block_data <- block_data[!is.na(block_data[["taxon"]]), , drop = FALSE]
  block_data <- block_data[rowSums(!is.na(block_data[, valid_cols, drop = FALSE])) > 0, , drop = FALSE]

  # Drop group levels with too few remaining specimens
  group_counts <- table(block_data[["taxon"]])
  small_groups <- names(group_counts)[group_counts < lda_min_n]

  if (length(small_groups) > 0) {
    if (verbose) {
      message(
        "  Removing groups with fewer than ", lda_min_n, " specimens: ",
        paste(small_groups, collapse = ", ")
      )
    }
    block_data <- block_data[!block_data[["taxon"]] %in% small_groups, , drop = FALSE]
    block_data[["taxon"]] <- droplevels(block_data[["taxon"]])
  }

  n_groups <- length(unique(block_data[["taxon"]]))

  if (n_groups < 2) {
    warning("Skipping '", block_name, "': fewer than 2 groups remaining.")
    return(NULL)
  }

  if (verbose) {
    message("Running LDA for: ", block_name)
  }

  grp <- block_data[["taxon"]]

  # Raw traits (with NAs) kept for the fold-wise and complete-case analyses
  raw_traits <- block_data[, valid_cols, drop = FALSE]
  n_imputed <- sum(rowSums(is.na(raw_traits)) > 0)

  # ---- Impute, then drop constant traits -------------------------------------

  trait_data <- impute_traits(raw_traits, grp)
  trait_data <- drop_constant(trait_data)

  if (ncol(trait_data) < 1) {
    warning("Skipping '", block_name, "': no variable traits after filtering.")
    return(NULL)
  }

  trait_scaled <- as.data.frame(scale(trait_data))

  if (verbose) {
    message(
      "  Specimens: ", nrow(trait_scaled),
      " (", n_imputed, " with imputed values)",
      " | Traits: ", ncol(trait_scaled),
      " | Groups: ", n_groups
    )
  }

  if (ncol(trait_scaled) >= nrow(trait_scaled) - n_groups) {
    warning(
      "Block '", block_name, "': number of traits (", ncol(trait_scaled),
      ") is close to or larger than the number of specimens (",
      nrow(trait_scaled), "). Resubstitution accuracy is uninformative and ",
      "cross-validated results may be unstable. Consider ",
      "morph_dapc(dapc_use_taxon = TRUE), which reduces the traits to ",
      "principal components before the discriminant step."
    )
  }

  # ---- Fit LDA ------------------------------------------------------------------

  lda_model <- tryCatch(
    MASS::lda(trait_scaled, grouping = grp),
    error = function(e) {
      warning("LDA failed for '", block_name, "': ", conditionMessage(e))
      NULL
    }
  )

  if (is.null(lda_model)) return(NULL)

  lda_result <- stats::predict(lda_model)

  acc_resub <- mean(lda_result$class == grp)

  # ---- Plot data -----------------------------------------------------------------

  lda_df <- as.data.frame(lda_result$x)
  lda_df$group <- grp
  lda_df$id <- rownames(lda_df)

  prop_var <- lda_model$svd^2 / sum(lda_model$svd^2) * 100

  available_lds <- colnames(lda_result$x)
  missing_lds <- setdiff(lda_lds, available_lds)

  if (length(missing_lds) > 0) {
    if (verbose) {
      message(
        "  Requested LD(s) not available: ", paste(missing_lds, collapse = ", "),
        ". Available: ", paste(available_lds, collapse = ", "),
        ". Using first available axis/axes."
      )
    }
    plot_lds <- available_lds[seq_len(min(2, length(available_lds)))]
  } else {
    plot_lds <- lda_lds
  }

  if (verbose) {
    message("  Group sizes: ", paste(table(lda_df$group), collapse = " | "))
    message("  Discriminant functions available: ", length(available_lds))
    for (i in seq_along(prop_var)) {
      message(sprintf("  LD%d: %.1f%% variance explained", i, prop_var[i]))
    }
    message(sprintf("  Resubstitution accuracy: %.1f%% (optimistic)", 100 * acc_resub))
  }

  # ---- Colours -----------------------------------------------------------------

  color_vector <- resolve_colors(sort(levels(lda_df$group)))

  # ---- Scores plot -----------------------------------------------------------

  fname_suffix <- paste0(block_name, "_", group_label)

  if (length(plot_lds) >= 2) {

    xld <- plot_lds[1]
    yld <- plot_lds[2]

    p_lda <- ggplot2::ggplot(
      lda_df,
      ggplot2::aes(x = .data[[xld]], y = .data[[yld]])
    ) +
      ggplot2::stat_ellipse(
        ggplot2::aes(color = .data[["group"]]),
        level = lda_ellipse,
        type = "norm",
        linetype = "dashed",
        linewidth = 0.8,
        show.legend = FALSE
      ) +
      ggplot2::geom_point(
        ggplot2::aes(fill = .data[["group"]]),
        shape = 21, size = 3, colour = "white", alpha = 0.8
      ) +
      ggplot2::scale_fill_manual(values = color_vector) +
      ggplot2::scale_color_manual(values = color_vector) +
      ggplot2::geom_vline(xintercept = 0, color = "gray40", linetype = "dashed") +
      ggplot2::geom_hline(yintercept = 0, color = "gray40", linetype = "dashed") +
      ggplot2::labs(
        x = ld_label(xld, prop_var),
        y = ld_label(yld, prop_var),
        fill = group_name,
        title = paste0("LDA - ", block_name)
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(
        panel.grid = ggplot2::element_blank(),
        legend.text = ggplot2::element_text(face = "italic")
      )

    save_outputs(
      paste0("LDA_plot_", fname_suffix),
      p_lda,
      base_height = 7,
      base_aspect_ratio = 1.3
    )

  } else {

    # Only one discriminant axis available (e.g. exactly 2 groups): a 2-D
    # ellipse plot is degenerate here, so show a 1-D density instead.
    xld <- plot_lds[1]

    p_lda <- ggplot2::ggplot(
      lda_df,
      ggplot2::aes(x = .data[[xld]])
    ) +
      ggplot2::geom_density(
        ggplot2::aes(fill = .data[["group"]], color = .data[["group"]]),
        alpha = 0.4
      ) +
      ggplot2::geom_rug(
        ggplot2::aes(color = .data[["group"]]),
        show.legend = FALSE
      ) +
      ggplot2::scale_fill_manual(values = color_vector) +
      ggplot2::scale_color_manual(values = color_vector) +
      ggplot2::geom_vline(xintercept = 0, color = "gray40", linetype = "dashed") +
      ggplot2::labs(
        x = ld_label(xld, prop_var),
        y = "Density",
        fill = group_name,
        color = group_name,
        title = paste0("LDA - ", block_name, " (single discriminant axis)")
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(panel.grid = ggplot2::element_blank())

    save_outputs(
      paste0("LDA_plot_", fname_suffix),
      p_lda,
      base_height = 5,
      base_aspect_ratio = 1.6
    )
  }

  # ---- Loadings plot: trait contributions to LD1 ------------------------------

  loadings_df <- as.data.frame(lda_model$scaling)
  loadings_df$trait_raw <- rownames(loadings_df)
  loadings_df$trait <- trait_label(loadings_df$trait_raw)
  loadings_df <- loadings_df[order(abs(loadings_df$LD1), decreasing = TRUE), ]
  loadings_df$trait <- factor(loadings_df$trait, levels = rev(loadings_df$trait))

  p_load <- ggplot2::ggplot(
    loadings_df,
    ggplot2::aes(
      x = .data[["trait"]],
      y = .data[["LD1"]],
      fill = .data[["LD1"]] > 0
    )
  ) +
    ggplot2::geom_col() +
    ggplot2::scale_fill_manual(
      values = c("TRUE" = "#1a9850", "FALSE" = "#d73027"),
      guide = "none"
    ) +
    ggplot2::coord_flip() +
    ggplot2::labs(
      x = NULL, y = "LD1 loading",
      title = paste0("LDA loadings - ", block_name)
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid.major.y = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 7)
    )

  save_outputs(
    paste0("LDA_loadings_", fname_suffix),
    p_load,
    base_height = max(4, nrow(loadings_df) * 0.3),
    base_aspect_ratio = 1.5
  )

  # ---- Cross-validated classification -----------------------------------------

  cv_scheme <- NA_character_
  acc_cv <- bal_cv <- p_perm <- NA_real_
  n_misclassified <- n_uncertain <- NA_integer_
  n_cc <- NA_integer_
  acc_cv_cc <- bal_cv_cc <- NA_real_
  conf_tab <- NULL
  post_df <- NULL
  perm_null <- NULL

  if (lda_cv) {

    n_spec <- nrow(block_data)

    # Leave-one-out: one specimen held out per fold
    folds <- as.list(seq_len(n_spec))
    cv_scheme <- "leave-one-out"

    # Mean imputation is label-free and LDA is invariant to centring and
    # scaling, so the exact closed-form leave-one-out is used on the
    # preprocessed block. Group-mean imputation uses the labels, so it is
    # redone inside every fold instead (much slower).
    run_cv <- if (lda_impute == "mean") {
      x_fast <- as.matrix(trait_scaled)
      function(g) fast_loo_lda(x_fast, g)
    } else {
      function(g) cv_classify(raw_traits, g, folds)
    }

    cv_obs <- run_cv(grp)
    perf <- cv_performance(grp, cv_obs$pred)

    if (perf$n_ok == 0) {
      warning("Cross-validation could not be computed for '", block_name, "'.")
    } else {

      if (perf$n_ok < n_spec) {
        warning(
          "Block '", block_name, "': ", n_spec - perf$n_ok,
          " specimen(s) could not be classified in cross-validation ",
          "(training set too small or LDA failed) and are excluded from ",
          "the accuracy."
        )
      }

      acc_cv <- perf$acc
      bal_cv <- perf$bal
      conf_tab <- perf$tab

      # ---- Posterior table ------------------------------------------------------
      max_post <- apply(cv_obs$post, 1, function(r) {
        if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE)
      })

      correct <- as.character(cv_obs$pred) == as.character(grp)

      post_df <- data.frame(
        id = rownames(block_data),
        group = as.character(grp),
        predicted_cv = as.character(cv_obs$pred),
        correct = correct,
        max_posterior = round(max_post, 3),
        round(cv_obs$post, 3),
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
      names(post_df)[seq(ncol(post_df) - length(levels(grp)) + 1, ncol(post_df))] <-
        paste0("post_", levels(grp))

      names(post_df)[names(post_df) == "group"] <- group_name

      post_df$uncertain <- is.na(post_df$correct) |
        !post_df$correct |
        post_df$max_posterior < post_threshold
      post_df$uncertain[is.na(post_df$uncertain)] <- TRUE

      rownames(post_df) <- NULL

      # ---- Membership plot (cross-validated posteriors) ---------------------------
      p_member <- membership_plot(
        cv_obs$post, panel = as.character(grp), colors = color_vector,
        title = paste0("LDA membership probabilities - ", block_name),
        subtitle = paste0(
          "Cross-validated (", cv_scheme, ") posterior probabilities; ",
          "panels = observed ", group_name
        ),
        fill_lab = group_name
      )

      save_outputs(
        paste0("LDA_membership_", fname_suffix),
        p_member,
        base_height = 5,
        base_aspect_ratio = 2
      )

      n_misclassified <- sum(!post_df$correct, na.rm = TRUE)
      n_uncertain <- sum(post_df$uncertain)

      if (verbose) {
        message(sprintf(
          "  Cross-validated (%s): accuracy %.1f%% | balanced accuracy %.1f%%",
          cv_scheme, 100 * acc_cv, 100 * bal_cv
        ))
        message("  Confusion matrix (rows = observed, columns = predicted):")
        message(paste0("    ", utils::capture.output(print(conf_tab)), collapse = "\n"))
        message(
          "  Misclassified: ", n_misclassified,
          " | flagged as uncertain (misclassified or posterior < ",
          post_threshold, "): ", n_uncertain
        )
        if (n_uncertain > 0) {
          unc <- post_df[post_df$uncertain, c("id", group_name, "predicted_cv", "max_posterior")]
          message(paste0("    ", utils::capture.output(print(unc, row.names = FALSE)), collapse = "\n"))
        }
      }

      # ---- Permutation test -------------------------------------------------------
      if (lda_perm > 0) {

        if (verbose) {
          message("  Permutation test: ", lda_perm, " permutations")
        }

        perm_null <- vapply(seq_len(lda_perm), function(i) {
          g_perm <- sample(grp)
          r <- run_cv(g_perm)
          cv_performance(g_perm, r$pred)$bal
        }, numeric(1))

        valid_perm <- perm_null[!is.na(perm_null)]

        if (length(valid_perm) > 0) {
          p_perm <- (sum(valid_perm >= bal_cv - 1e-12) + 1) / (length(valid_perm) + 1)
        }

        if (verbose) {
          message(sprintf(
            "  Permutation p-value (balanced accuracy): %s%.4f (null mean %.3f; min possible p = %.4f)",
            if (!is.na(p_perm) && p_perm <= 1 / (length(valid_perm) + 1) + 1e-12) "<= " else "",
            p_perm, mean(valid_perm), 1 / (length(valid_perm) + 1)
          ))
        }

        # Null distribution plot
        p_null <- ggplot2::ggplot(
          data.frame(bal_acc = valid_perm),
          ggplot2::aes(x = .data[["bal_acc"]])
        ) +
          ggplot2::geom_histogram(bins = 30, fill = "gray70", color = "white") +
          ggplot2::geom_vline(xintercept = bal_cv, color = "#d73027", linewidth = 1) +
          ggplot2::labs(
            x = "Cross-validated balanced accuracy",
            y = "Permutations",
            title = paste0("Permutation null - ", block_name),
            subtitle = sprintf("Observed = %.3f; p = %.4f", bal_cv, p_perm)
          ) +
          ggplot2::theme_bw() +
          ggplot2::theme(panel.grid = ggplot2::element_blank())

        save_outputs(
          paste0("LDA_perm_", fname_suffix),
          p_null,
          base_height = 4,
          base_aspect_ratio = 1.6
        )
      }
    }

    # ---- Complete-case sensitivity analysis ---------------------------------------
    if (n_imputed > 0) {

      cc <- stats::complete.cases(raw_traits)
      n_cc <- sum(cc)

      cc_res <- tryCatch({
        g_cc <- droplevels(grp[cc])
        if (nlevels(g_cc) < 2 || any(table(g_cc) < lda_min_n)) {
          stop("too few complete cases per group")
        }
        x_cc <- raw_traits[cc, , drop = FALSE]
        x_cc <- as.matrix(drop_constant(x_cc))
        if (ncol(x_cc) < 1) stop("no variable traits among complete cases")
        r_cc <- fast_loo_lda(x_cc, g_cc)
        cv_performance(g_cc, r_cc$pred)
      }, error = function(e) {
        if (verbose) message("  Complete-case check skipped: ", conditionMessage(e))
        NULL
      })

      if (!is.null(cc_res) && cc_res$n_ok > 0) {
        acc_cv_cc <- cc_res$acc
        bal_cv_cc <- cc_res$bal
        if (verbose) {
          message(sprintf(
            "  Complete cases only (n = %d of %d): accuracy %.1f%% | balanced accuracy %.1f%%",
            n_cc, n_spec, 100 * acc_cv_cc, 100 * bal_cv_cc
          ))
        }
      }
    }
  }

  # ---- Block summary -----------------------------------------------------------

  summary_row <- data.frame(
    block = block_name,
    n = nrow(lda_df),
    n_traits = ncol(trait_scaled),
    n_groups = n_groups,
    n_lds = length(available_lds),
    ld1_var = round(prop_var[1], 2),
    n_imputed = n_imputed,
    acc_resub = round(acc_resub, 4),
    cv_scheme = cv_scheme,
    acc_cv = round(acc_cv, 4),
    bal_acc_cv = round(bal_cv, 4),
    p_perm = round(p_perm, 5),
    n_misclassified = n_misclassified,
    n_uncertain = n_uncertain,
    n_cc = n_cc,
    acc_cv_cc = round(acc_cv_cc, 4),
    bal_acc_cv_cc = round(bal_cv_cc, 4),
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  # ---- Save spreadsheets ------------------------------------------------------

  if (save_xlsx) {

    scores_out <- lda_df[, c("id", "group", available_lds), drop = FALSE]
    names(scores_out)[names(scores_out) == "group"] <- group_name

    openxlsx::write.xlsx(
      scores_out,
      file.path(output_dir, paste0("LDA_scores_", fname_suffix, ".xlsx"))
    )

    openxlsx::write.xlsx(
      loadings_df[, c("trait_raw", "trait", setdiff(names(loadings_df), c("trait_raw", "trait")))],
      file.path(output_dir, paste0("LDA_loadings_", fname_suffix, ".xlsx"))
    )

    if (!is.null(post_df)) {
      conf_out <- data.frame(
        observed = rownames(conf_tab),
        as.data.frame.matrix(conf_tab),
        row.names = NULL,
        check.names = FALSE
      )

      openxlsx::write.xlsx(
        list(
          Summary = summary_row,
          Confusion = conf_out,
          Posteriors = post_df
        ),
        file.path(output_dir, paste0("LDA_cv_", fname_suffix, ".xlsx"))
      )
    }
  }

  if (verbose) {
    message("  Done: ", block_name)
  }

  list(
    summary = summary_row,
    details = list(
      confusion = conf_tab,
      posteriors = post_df,
      perm_null = perm_null,
      loadings = loadings_df
    )
  )
}

# ---- Run all blocks -------------------------------------------------------------

all_results <- Filter(
  Negate(is.null),
  mapply(
    run_lda_block,
    names(run_blocks),
    run_blocks,
    SIMPLIFY = FALSE
  )
)

if (length(all_results) == 0) {
  warning("No trait block could be analyzed.")
  return(invisible(NULL))
}

lda_summary <- do.call(rbind, lapply(all_results, function(x) x$summary))
rownames(lda_summary) <- NULL

attr(lda_summary, "details") <- lapply(all_results, function(x) x$details)

if (save_xlsx) {
  openxlsx::write.xlsx(lda_summary, file.path(output_dir, "LDA_summary.xlsx"))
}

if (verbose) {
  message("LDA analysis done. Outputs saved in: ", output_dir)
}

invisible(lda_summary)
}
