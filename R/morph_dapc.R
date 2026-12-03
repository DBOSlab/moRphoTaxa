#' Run discriminant analysis of principal components (DAPC) on morphological
#' trait blocks
#'
#' @description
#' Performs a discriminant analysis of principal components (DAPC; Jombart
#' et al. 2010), via \pkg{adegenet}, on morphological trait blocks derived
#' from a morphometric matrix, and generates a standard set of diagnostic
#' figures and spreadsheets for each trait block analyzed. The function is
#' designed to work directly on the objects produced by
#' [morph_matrix_setting()].
#'
#' `morph_dapc()` answers the question *which groups do the data form?* By
#' default (`dapc_use_taxon = FALSE`) the groups are found from the traits
#' alone, without using the taxa, with [adegenet::find.clusters()] (k-means
#' on principal components, with the number of groups chosen by BIC), and
#' are then compared with the taxa. With `dapc_use_taxon = TRUE` the `taxon`
#' column is used as the a priori grouping, which is useful when there are
#' many traits for few specimens. In both cases the number of principal
#' components kept before the discriminant step is chosen by
#' cross-validation ([adegenet::xvalDapc()]).
#'
#' To test whether the taxa differ, use [morph_cva()]; to assess whether
#' specimens can be assigned to the right taxon using all traits, use
#' [morph_lda()].
#'
#' @details
#' `morph_dapc()` expects `analysis_data` as produced by
#' [morph_matrix_setting()]: a numeric data frame with `id` and `taxon`
#' columns plus one column per morphological trait, with specimen IDs as row
#' names. The trait blocks (`"veg"`, `"flo"`, `"fru"`, or any subset thereof)
#' are read directly from the `"base_cols"` attribute that
#' [morph_matrix_setting()] attaches to `analysis_data`. If `analysis_data`
#' has no `"base_cols"` attribute, the function stops with an informative
#' error.
#'
#' The `dapc_blocks` argument controls which trait sets are analyzed:
#'
#' \itemize{
#'   \item `"all"`: runs DAPC on each individual block in `base_cols`
#'   (typically `"veg"`, `"flo"`, `"fru"`), as well as on every pairwise and
#'   full combination of these blocks (`"vegflo"`, `"vegfru"`, `"flofru"`,
#'   `"vegflofru"`);
#'   \item a character vector naming one or more blocks in `base_cols`: runs
#'   DAPC only on the requested block(s), individually.
#' }
#'
#' **Specimens and traits.** Specimens with no observed trait in a block are
#' dropped. With `dapc_use_taxon = TRUE`, specimens with a missing taxon are
#' also dropped, and any taxon with fewer than `dapc_min_n` specimens is
#' removed from the block, with a message. With `dapc_use_taxon = FALSE`, the
#' taxon is used only to compare with the groups found, so no specimen is
#' dropped for its taxon (a missing taxon is shown as `"(no taxon)"`).
#' Missing trait values are imputed with the column mean, traits with zero
#' variance are dropped, and the remaining traits are centred and scaled
#' ([base::scale()]). A block is skipped, with a warning, if fewer than 2
#' traits remain or if there are not enough specimens for the groups.
#'
#' **Finding groups** (`dapc_use_taxon = FALSE`). [adegenet::find.clusters()]
#' runs k-means on all principal components of the block for every number
#' of groups from 1 to `dapc_max_k` and computes the BIC of each solution.
#' The number of groups is chosen automatically with the `"diffNgroup"`
#' criterion of \pkg{adegenet}, unless it is fixed with `dapc_n_clust`. The
#' BIC curve is saved so that the choice can be checked. Because k-means
#' starts from random centres, set a seed with [set.seed()] for reproducible
#' groups.
#'
#' **Number of principal components.** If `dapc_n_pca = NULL` (default),
#' [adegenet::xvalDapc()] fits the DAPC with an increasing number of
#' principal components, each time on a random 90% of the specimens, and
#' assigns the remaining 10%; this is repeated `dapc_xval_rep` times. The
#' number of components with the lowest mean squared error of the
#' assignment success is kept, as recommended by Jombart & Collins. If
#' `dapc_n_pca` is a number, that number is used and its cross-validated
#' success is still reported. The success is the mean proportion of
#' held-out specimens assigned to their own group, averaged over groups, so
#' it is comparable with the balanced accuracy of [morph_lda()]. When the
#' groups were found with [adegenet::find.clusters()] on the same data, this
#' success measures how consistent the groups are, not independent evidence
#' that they exist.
#'
#' The number of discriminant functions is controlled by `dapc_n_da`: if
#' `NULL` (default), `n_groups - 1` is used; otherwise the supplied value is
#' used, capped at `n_groups - 1`.
#'
#' **Membership probabilities.** The membership plot (compoplot) shows, for
#' each specimen, its posterior probability of belonging to each group, with
#' one panel per taxon. With groups found from the data, it shows how the
#' specimens of each taxon are split among the groups. These probabilities
#' come from the model fitted to all specimens, so they are more optimistic
#' than the cross-validated probabilities of [morph_lda()].
#'
#' **Comparison with the taxa** (`dapc_use_taxon = FALSE`). A contingency
#' table of taxa by groups found is saved, and the agreement between the two
#' partitions is summarized by the adjusted Rand index (Hubert & Arabie
#' 1985): 1 when the groups match the taxa exactly and close to 0 when they
#' agree no more than expected by chance.
#'
#' Taxon colours are taken from the `"taxon_colors"` attribute attached to
#' `analysis_data` by [morph_matrix_setting()]. If this attribute is missing,
#' or lacks an entry for a taxon, colours are generated automatically from
#' the `viridis` palette, with a warning. Groups found from the data are
#' coloured with the `viridis` palette.
#'
#' Output files are written to a date-specific directory inside `Figs_DAPC`.
#' For each analyzed block, the following files are generated:
#'
#' \itemize{
#'   \item a discriminant-scores scatterplot (LD1 x LD2), with a normal
#'   confidence ellipse per group at level `dapc_ellipse`; with a single
#'   discriminant function (two groups), a density plot of LD1 per group
#'   (`"DAPC_scatter_"` prefix);
#'   \item a membership-probability plot, with one panel per taxon and one
#'   bar per specimen (`"DAPC_membership_"` prefix);
#'   \item the cross-validation curve of assignment success by number of
#'   principal components (`"DAPC_xval_"` prefix);
#'   \item with `dapc_use_taxon = FALSE`, the BIC curve of
#'   [adegenet::find.clusters()] (`"DAPC_BIC_"` prefix) and a heat map of
#'   taxa by groups found (`"DAPC_taxon_vs_groups_"` prefix);
#'   \item an Excel workbook with the membership probabilities, discriminant
#'   scores, cross-validation results and, when groups were found, the BIC
#'   values and the taxa-by-groups table (`"DAPC_"` prefix, `.xlsx`; only
#'   if `save_xlsx = TRUE`).
#' }
#'
#' Plots are saved in the formats specified by `file_formats`. Once every
#' requested block has been processed, a `"DAPC_summary.xlsx"` file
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
#' @param dapc_blocks Character. Either `"all"`, to run DAPC on every
#' individual block in `base_cols` plus all pairwise and full combinations
#' of these blocks, or a character vector naming one or more blocks in
#' `base_cols` to analyze individually. Default is `"all"`.
#'
#' @param dapc_use_taxon Logical. If `FALSE` (default), groups are found
#' from the traits with [adegenet::find.clusters()] and then compared with
#' the taxa. If `TRUE`, the `taxon` column is used as the a priori grouping.
#'
#' @param dapc_max_k Integer or `NULL`. Largest number of groups tried by
#' [adegenet::find.clusters()] (only used when `dapc_use_taxon = FALSE`). If
#' `NULL` (default), twice the number of taxa, with a minimum of 10, capped
#' at the number of specimens minus 1.
#'
#' @param dapc_n_clust Integer or `NULL`. Number of groups to find (only used
#' when `dapc_use_taxon = FALSE`). If `NULL` (default), it is chosen from the
#' BIC curve.
#'
#' @param dapc_n_pca Integer or `NULL`. Number of principal components to
#' retain before the discriminant step. If `NULL` (default), it is chosen by
#' cross-validation with [adegenet::xvalDapc()].
#'
#' @param dapc_n_da Integer or `NULL`. Number of discriminant functions to
#' retain. If `NULL` (default), `n_groups - 1` is used for each block (the
#' maximum possible number of discriminant axes).
#'
#' @param dapc_xval_rep Integer. Number of cross-validation replicates per
#' number of principal components. Default is `30`.
#'
#' @param dapc_min_n Integer. Minimum number of specimens a taxon must have,
#' within a given trait block, to be retained (only used when
#' `dapc_use_taxon = TRUE`). Default is `3`.
#'
#' @param dapc_ellipse Numeric. Confidence level (between 0 and 1) used for
#' the per-group normal confidence ellipses drawn on the discriminant-scores
#' scatterplot. Default is `0.95`.
#'
#' @param save_xlsx Logical. If `TRUE` (default), saves the per-block and
#' summary Excel workbooks.
#'
#' @param file_formats Character vector specifying which image formats to
#' save. One or more of `"pdf"` and `"jpeg"`. Default is
#' `c("pdf", "jpeg")`.
#'
#' @param verbose Logical. If `TRUE` (default), prints progress messages,
#' including removed taxa, skipped blocks, the number of groups and
#' components retained, and the output directory, to the console.
#'
#' @return
#' Invisibly returns a data frame summarizing the blocks successfully
#' analyzed, with one row per block and columns `block`, `mode` (`"find"` or
#' `"taxon"`), `n`, `n_taxa`, `n_groups`, `n_pca`, `n_da`, `xval_success`
#' (cross-validated assignment success with the retained components) and
#' `ari` (adjusted Rand index between groups found and taxa; `NA` when
#' `dapc_use_taxon = TRUE`); or invisibly returns `NULL` if no block could be
#' analyzed. The group of every specimen, the membership probabilities and,
#' when groups were found, the taxa-by-groups table of each block are kept
#' in the `"details"` attribute.
#'
#' The function is primarily called for its side effects: figures and Excel
#' workbooks are written to disk for each analyzed trait block.
#'
#' @references
#' Hubert, L. & Arabie, P. (1985). Comparing partitions. *Journal of
#' Classification* 2: 193-218. \doi{10.1007/BF01908075}
#'
#' Jombart, T. (2008). adegenet: a R package for the multivariate analysis of
#' genetic markers. *Bioinformatics* 24: 1403-1405.
#' \doi{10.1093/bioinformatics/btn129}
#'
#' Jombart, T., Devillard, S. & Balloux, F. (2010). Discriminant analysis of
#' principal components: a new method for the analysis of genetically
#' structured populations. *BMC Genetics* 11: 94.
#' \doi{10.1186/1471-2156-11-94}
#'
#' @seealso
#' [morph_lda()],
#' [morph_cva()],
#' [morph_kmeans()],
#' [morph_matrix_setting()],
#' [morph_pca()]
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
#' # Find groups in every block and block combination and compare them with
#' # the taxa
#' set.seed(1)
#' morph_dapc(
#'   analysis_data = res,
#'   dapc_blocks = "all"
#' )
#'
#' # Force 4 groups in the vegetative block
#' morph_dapc(
#'   analysis_data = res,
#'   dapc_blocks = "veg",
#'   dapc_n_clust = 4
#' )
#'
#' # Use the taxa as a priori groups (many traits, few specimens)
#' morph_dapc(
#'   analysis_data = res,
#'   dapc_blocks = c("veg", "flo"),
#'   dapc_use_taxon = TRUE,
#'   dapc_min_n = 5,
#'   file_formats = "pdf"
#' )
#' }
#'
#' @importFrom stats var setNames
#' @importFrom ggplot2 aes element_blank element_text facet_grid geom_col
#'   geom_hline geom_line geom_point geom_text geom_tile geom_vline ggplot
#'   labs scale_color_manual scale_fill_gradient scale_fill_manual
#'   scale_y_continuous stat_ellipse theme theme_bw vars
#' @importFrom rlang .data
#' @importFrom cowplot save_plot
#' @importFrom openxlsx write.xlsx
#' @importFrom grid unit
#'
#' @export

morph_dapc <- function(analysis_data,
                       dapc_blocks = "all",
                       dapc_use_taxon = FALSE,
                       dapc_max_k = NULL,
                       dapc_n_clust = NULL,
                       dapc_n_pca = NULL,
                       dapc_n_da = NULL,
                       dapc_xval_rep = 30,
                       dapc_min_n = 3,
                       dapc_ellipse = 0.95,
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

if (!is.character(dapc_blocks) || length(dapc_blocks) < 1) {
  stop("`dapc_blocks` must be \"all\" or a character vector of block names.")
}

if (!is.logical(dapc_use_taxon) || length(dapc_use_taxon) != 1L ||
    is.na(dapc_use_taxon)) {
  stop("`dapc_use_taxon` must be TRUE or FALSE.")
}

check_count <- function(x, name, min = 1, allow_null = TRUE) {
  if (allow_null && is.null(x)) return(invisible(NULL))
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < min) {
    stop(
      "`", name, "` must be ", if (allow_null) "NULL or ",
      "a single integer >= ", min, "."
    )
  }
}

check_count(dapc_max_k, "dapc_max_k", min = 2)
check_count(dapc_n_clust, "dapc_n_clust", min = 2)
check_count(dapc_n_pca, "dapc_n_pca", min = 1)
check_count(dapc_n_da, "dapc_n_da", min = 1)
check_count(dapc_xval_rep, "dapc_xval_rep", min = 1, allow_null = FALSE)
check_count(dapc_min_n, "dapc_min_n", min = 1, allow_null = FALSE)

if (!is.numeric(dapc_ellipse) ||
    length(dapc_ellipse) != 1L ||
    dapc_ellipse <= 0 || dapc_ellipse >= 1) {
  stop("`dapc_ellipse` must be a single numeric value between 0 and 1.")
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

.check_suggested("adegenet", "morph_dapc")

mode <- if (dapc_use_taxon) "taxon" else "find"
no_taxon <- "(no taxon)"

# ---- Output folder ------------------------------------------------------------

output_dir <- file.path("Figs_DAPC", format(Sys.time(), "%d%b%Y"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (verbose) {
  message(
    "Running DAPC analysis (",
    if (dapc_use_taxon) "taxa as a priori groups" else "groups found from the data",
    ")"
  )
}

# ---- Resolve blocks ----------------------------------------------------------

if (identical(dapc_blocks, "all")) {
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
  requested <- intersect(dapc_blocks, names(base_cols))
  if (length(requested) == 0) {
    stop(
      "No valid blocks in `dapc_blocks`. Use \"all\" or any of: ",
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
  for (fmt in file_formats) {
    cowplot::save_plot(
      file.path(output_dir, paste0(filename_stub, ".", fmt)),
      plot_obj,
      ncol = 1,
      nrow = nrow,
      base_height = base_height,
      base_aspect_ratio = base_aspect_ratio,
      base_width = NULL
    )
  }
}

# ---- Helper: taxon colours -----------------------------------------------------

taxon_colors <- function(taxa) {
  color_vector <- attr(analysis_data, "taxon_colors")

  if (is.null(color_vector)) {
    return(stats::setNames(viridisLite::viridis(length(taxa)), taxa))
  }

  missing_sp <- setdiff(taxa, names(color_vector))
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

  color_vector[taxa]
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

# ---- Helper: adjusted Rand index ---------------------------------------------

# Agreement between two partitions of the same specimens (Hubert & Arabie
# 1985): 1 = identical partitions, about 0 = agreement expected by chance.
adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  n <- sum(tab)
  if (n < 2) return(NA_real_)
  comb2 <- function(x) x * (x - 1) / 2
  s_ij <- sum(comb2(tab))
  s_a <- sum(comb2(rowSums(tab)))
  s_b <- sum(comb2(colSums(tab)))
  expected <- s_a * s_b / comb2(n)
  max_idx <- (s_a + s_b) / 2
  if (max_idx == expected) return(if (s_ij == expected) 1 else 0)
  (s_ij - expected) / (max_idx - expected)
}

# ---- Helper: run DAPC for one block -------------------------------------------

run_dapc_block <- function(block_name, block_columns) {

if (verbose) {
  message("\n  --- Block: ", block_name, " ---")
}

valid_cols <- intersect(block_columns, names(analysis_data))
block_data <- analysis_data[, valid_cols, drop = FALSE]

# Specimens with no observation for any trait of the block
block_data <- block_data[rowSums(!is.na(block_data)) > 0, , drop = FALSE]

taxon <- as.character(analysis_data[rownames(block_data), "taxon"])

if (dapc_use_taxon) {

  keep <- !is.na(taxon)
  block_data <- block_data[keep, , drop = FALSE]
  taxon <- taxon[keep]

  # Remove small groups
  group_counts <- table(taxon)
  small_groups <- names(group_counts)[group_counts < dapc_min_n]
  if (length(small_groups) > 0) {
    if (verbose) {
      message("  Removing small groups: ", paste(small_groups, collapse = ", "))
    }
    keep <- !taxon %in% small_groups
    block_data <- block_data[keep, , drop = FALSE]
    taxon <- taxon[keep]
  }

  if (length(unique(taxon)) < 2) {
    warning("Skipping '", block_name, "': fewer than 2 groups.")
    return(NULL)
  }

} else {
  taxon[is.na(taxon)] <- no_taxon
}

taxon_lv <- sort(unique(taxon))

trait_data <- block_data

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
trait_mat <- scale(as.matrix(trait_data))

n_spec <- nrow(trait_mat)
min_n <- if (dapc_use_taxon) length(taxon_lv) + 1 else 4

if (n_spec < min_n || ncol(trait_mat) < 2) {
  warning("Skipping '", block_name, "': not enough data.")
  return(NULL)
}

if (verbose) {
  message(
    "  Specimens: ", n_spec,
    " | Traits: ", ncol(trait_mat),
    " | Taxa: ", length(setdiff(taxon_lv, no_taxon))
  )
}

# ---- Groups ------------------------------------------------------------------

bic_df <- NULL

if (dapc_use_taxon) {

  groups <- factor(taxon, levels = taxon_lv)

} else {

  max_k <- if (is.null(dapc_max_k)) {
    max(10, 2 * length(taxon_lv))
  } else {
    dapc_max_k
  }
  max_k <- min(max_k, n_spec - 1)
  n_pc_all <- min(ncol(trait_mat), n_spec - 1)

  fc <- tryCatch(
    if (is.null(dapc_n_clust)) {
      adegenet::find.clusters(
        trait_mat, n.pca = n_pc_all, max.n.clust = max_k,
        choose.n.clust = FALSE, criterion = "diffNgroup",
        center = TRUE, scale = FALSE
      )
    } else {
      adegenet::find.clusters(
        trait_mat, n.pca = n_pc_all, n.clust = min(dapc_n_clust, max_k),
        center = TRUE, scale = FALSE
      )
    },
    error = function(e) {
      warning("find.clusters failed for '", block_name, "': ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(fc)) return(NULL)

  k_found <- length(fc$size)

  # Number the groups following the taxa: groups whose most frequent taxon
  # comes first alphabetically get the lowest numbers
  raw_grp <- as.integer(fc$grp)
  major <- vapply(seq_len(k_found), function(k) {
    tt <- table(factor(taxon[raw_grp == k], levels = taxon_lv))
    which.max(tt) + (1 - max(tt) / sum(tt))
  }, numeric(1))
  new_id <- match(seq_len(k_found), order(major, -fc$size))
  groups <- factor(
    paste0("G", new_id[raw_grp]),
    levels = paste0("G", seq_len(k_found))
  )

  if (!is.null(fc$Kstat)) {
    bic_df <- data.frame(
      k = seq_along(fc$Kstat),
      BIC = as.numeric(fc$Kstat),
      chosen = seq_along(fc$Kstat) == k_found
    )
  }

  if (verbose) {
    message(
      "  Groups found: ", k_found,
      if (is.null(dapc_n_clust)) " (chosen by BIC)" else " (set by `dapc_n_clust`)",
      " | sizes: ", paste(fc$size, collapse = ", ")
    )
  }

  if (k_found < 2) {
    warning(
      "Skipping '", block_name, "': find.clusters found a single group ",
      "(no structure detected). Set `dapc_n_clust` to force a number of groups."
    )
    return(NULL)
  }
}

group_lv <- levels(groups)
n_groups <- length(group_lv)

# ---- Number of PCs by cross-validation ----------------------------------------

n_pca_max <- min(ncol(trait_mat), floor(0.9 * n_spec) - n_groups)

if (n_pca_max < 1) {
  warning("Skipping '", block_name, "': not enough specimens for the groups.")
  return(NULL)
}

pca_try <- if (is.null(dapc_n_pca)) {
  if (n_pca_max <= 20) {
    seq_len(n_pca_max)
  } else {
    unique(pmax(1, round(pretty(seq_len(n_pca_max), 10))))
  }
} else {
  min(dapc_n_pca, n_pca_max)
}
pca_try <- pca_try[pca_try <= n_pca_max]

xv <- tryCatch(
  adegenet::xvalDapc(
    trait_mat, groups, n.pca = pca_try, n.pca.max = n_pca_max,
    training.set = 0.9, result = "groupMean", center = TRUE, scale = FALSE,
    n.rep = dapc_xval_rep, xval.plot = FALSE
  ),
  error = function(e) {
    warning("Cross-validation failed for '", block_name, "': ", conditionMessage(e))
    NULL
  }
)

xval_df <- NULL
if (!is.null(xv)) {
  success <- xv[["Mean Successful Assignment by Number of PCs of PCA"]]
  rmse <- xv[["Root Mean Squared Error by Number of PCs of PCA"]]
  xval_df <- data.frame(
    n_pca = as.integer(names(success)),
    mean_success = as.numeric(success),
    rmse = as.numeric(rmse[names(success)])
  )
}

if (!is.null(dapc_n_pca)) {
  n_pca <- min(dapc_n_pca, n_pca_max)
} else if (!is.null(xval_df)) {
  n_pca <- as.integer(xv[["Number of PCs Achieving Lowest MSE"]])
} else {
  n_pca <- n_pca_max
}

xval_success <- if (is.null(xval_df)) NA_real_ else {
  xval_df$mean_success[match(n_pca, xval_df$n_pca)]
}

if (!is.null(xval_df)) {
  xval_df$chosen <- xval_df$n_pca == n_pca
}

# ---- DAPC fit ------------------------------------------------------------------

n_da <- if (is.null(dapc_n_da)) n_groups - 1 else min(dapc_n_da, n_groups - 1)

dapc_res <- tryCatch(
  adegenet::dapc(
    trait_mat, grp = groups,
    n.pca = n_pca, n.da = n_da,
    center = TRUE, scale = FALSE
  ),
  error = function(e) {
    warning("DAPC failed for '", block_name, "': ", conditionMessage(e))
    NULL
  }
)
if (is.null(dapc_res)) return(NULL)

n_da <- ncol(dapc_res$ind.coord)

ari <- if (dapc_use_taxon) NA_real_ else {
  has_taxon <- taxon != no_taxon
  adjusted_rand(taxon[has_taxon], as.character(groups)[has_taxon])
}

# ---- Print results ---------------------------------------------------------

if (verbose) {
  cat("\n  Block      :", block_name, "\n")
  cat("  Groups     :", paste(group_lv, collapse = ", "), "\n")
  cat(
    "  PCs used   :", n_pca,
    if (is.null(dapc_n_pca)) "(chosen by cross-validation)" else "", "\n"
  )
  cat("  DAs used   :", n_da, "\n")
  if (!is.na(xval_success)) {
    cat(sprintf("  Cross-validated assignment success: %.1f%%\n", 100 * xval_success))
  }
  if (!dapc_use_taxon) {
    cat(sprintf("  Adjusted Rand index (groups vs taxa): %.3f\n", ari))
    cat("  Taxa (rows) by groups found (columns):\n")
    cat(paste0("    ", utils::capture.output(print(table(taxon, groups, dnn = NULL))),
               collapse = "\n"), "\n")
  }
}

# ---- Colours --------------------------------------------------------------------

taxa_obs <- setdiff(taxon_lv, no_taxon)
tax_col <- if (length(taxa_obs) > 0) taxon_colors(taxa_obs) else character(0)
if (no_taxon %in% taxon_lv) tax_col[no_taxon] <- "grey60"

group_col <- if (dapc_use_taxon) {
  tax_col[group_lv]
} else {
  stats::setNames(viridisLite::viridis(n_groups, end = 0.9), group_lv)
}
group_title <- if (dapc_use_taxon) "taxon" else "group"

# ---- Scatter plot (LD1 vs LD2) ---------------------------------------------

da_scores <- as.data.frame(dapc_res$ind.coord)
da_scores$group <- groups
da_scores$taxon <- taxon

scatter_subtitle <- paste0(
  n_pca, if (n_pca == 1) " PC, " else " PCs, ",
  n_da, if (n_da == 1) " discriminant function" else " discriminant functions",
  if (!is.na(xval_success)) sprintf("; cross-validated success %.1f%%", 100 * xval_success),
  if (!dapc_use_taxon) sprintf("; adjusted Rand index vs taxa %.2f", ari)
)
legend_face <- if (dapc_use_taxon) "italic" else "plain"

if (n_da >= 2) {

  ellipse_groups <- names(which(table(groups) >= 4))

  p_scatter <- ggplot2::ggplot(
    da_scores,
    ggplot2::aes(x = .data[["LD1"]], y = .data[["LD2"]])
  ) +
    {
      if (length(ellipse_groups) > 0) {
        ggplot2::stat_ellipse(
          data = da_scores[da_scores$group %in% ellipse_groups, ],
          ggplot2::aes(color = .data[["group"]]),
          type = "norm", level = dapc_ellipse,
          linetype = "dashed", linewidth = 0.8,
          show.legend = FALSE
        )
      }
    } +
    ggplot2::geom_point(
      ggplot2::aes(fill = .data[["group"]]), shape = 21, size = 3,
      colour = "white", alpha = 0.8
    ) +
    ggplot2::scale_fill_manual(values = group_col) +
    {
      if (length(ellipse_groups) > 0) {
        ggplot2::scale_color_manual(values = group_col)
      }
    } +
    ggplot2::geom_vline(xintercept = 0, color = "gray40", linetype = "dashed") +
    ggplot2::geom_hline(yintercept = 0, color = "gray40", linetype = "dashed") +
    ggplot2::labs(
      x = "LD1", y = "LD2",
      fill = group_title,
      title = paste0("DAPC \u2014 ", block_name),
      subtitle = scatter_subtitle
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(face = legend_face)
    )

  save_outputs(
    paste0("DAPC_scatter_", block_name), p_scatter,
    base_height = 7, base_aspect_ratio = 1.3
  )

} else {

  # Only one discriminant function (two groups, or dapc_n_da = 1): a 2-D
  # plot is degenerate, so show the distribution of each group along LD1.
  p_scatter <- ggplot2::ggplot(
    da_scores,
    ggplot2::aes(x = .data[["LD1"]])
  ) +
    ggplot2::geom_density(
      ggplot2::aes(fill = .data[["group"]], color = .data[["group"]]),
      alpha = 0.4
    ) +
    ggplot2::geom_rug(
      ggplot2::aes(color = .data[["group"]]),
      show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(values = group_col) +
    ggplot2::scale_color_manual(values = group_col) +
    ggplot2::geom_vline(xintercept = 0, color = "gray40", linetype = "dashed") +
    ggplot2::labs(
      x = "LD1", y = "Density",
      fill = group_title, color = group_title,
      title = paste0("DAPC \u2014 ", block_name, " (single discriminant function)"),
      subtitle = scatter_subtitle
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(face = legend_face)
    )

  save_outputs(
    paste0("DAPC_scatter_", block_name), p_scatter,
    base_height = 5, base_aspect_ratio = 1.6
  )
}

# ---- Membership probability plot (compoplot) ------------------------------------

post <- dapc_res$posterior
rownames(post) <- rownames(trait_mat)

p_membership <- membership_plot(
  post, panel = taxon, colors = group_col,
  title = paste0("DAPC membership probabilities \u2014 ", block_name),
  subtitle = if (dapc_use_taxon) {
    "Posterior probabilities of the fitted model; panels = taxa"
  } else {
    "Posterior probabilities of the groups found; panels = taxa"
  },
  fill_lab = group_title
)

save_outputs(
  paste0("DAPC_membership_", block_name), p_membership,
  base_height = 5, base_aspect_ratio = 2
)

# ---- Cross-validation curve -----------------------------------------------------

if (!is.null(xval_df) && nrow(xval_df) > 1) {
  p_xval <- ggplot2::ggplot(
    xval_df,
    ggplot2::aes(x = .data[["n_pca"]], y = .data[["mean_success"]])
  ) +
    ggplot2::geom_line(color = "gray40") +
    ggplot2::geom_point(
      ggplot2::aes(color = .data[["chosen"]]), size = 2.5, show.legend = FALSE
    ) +
    ggplot2::scale_color_manual(values = c("FALSE" = "gray40", "TRUE" = "#d73027")) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(
      x = "Number of PCs retained",
      y = "Mean cross-validated assignment success",
      title = paste0("DAPC cross-validation \u2014 ", block_name),
      subtitle = paste0("Red = retained (", n_pca, " PCs)")
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.grid = ggplot2::element_blank())

  save_outputs(
    paste0("DAPC_xval_", block_name), p_xval,
    base_height = 4, base_aspect_ratio = 1.6
  )
}

# ---- Groups found: BIC curve and comparison with taxa -----------------------------

cross_tab <- NULL

if (!dapc_use_taxon) {

  if (!is.null(bic_df)) {
    p_bic <- ggplot2::ggplot(
      bic_df,
      ggplot2::aes(x = .data[["k"]], y = .data[["BIC"]])
    ) +
      ggplot2::geom_line(color = "gray40") +
      ggplot2::geom_point(
        ggplot2::aes(color = .data[["chosen"]]), size = 2.5, show.legend = FALSE
      ) +
      ggplot2::scale_color_manual(values = c("FALSE" = "gray40", "TRUE" = "#d73027")) +
      ggplot2::labs(
        x = "Number of groups (k)", y = "BIC",
        title = paste0("DAPC number of groups \u2014 ", block_name),
        subtitle = paste0("Red = retained (k = ", n_groups, ")")
      ) +
      ggplot2::theme_bw() +
      ggplot2::theme(panel.grid = ggplot2::element_blank())

    save_outputs(
      paste0("DAPC_BIC_", block_name), p_bic,
      base_height = 4, base_aspect_ratio = 1.6
    )
  }

  cross_tab <- table(taxon = factor(taxon, levels = taxon_lv), group = groups)
  cross_df <- as.data.frame(cross_tab, stringsAsFactors = FALSE)
  names(cross_df) <- c("taxon", "group", "n")
  cross_df$taxon <- factor(cross_df$taxon, levels = rev(taxon_lv))
  cross_df$group <- factor(cross_df$group, levels = group_lv)

  p_cross <- ggplot2::ggplot(
    cross_df,
    ggplot2::aes(x = .data[["group"]], y = .data[["taxon"]], fill = .data[["n"]])
  ) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(
      ggplot2::aes(label = ifelse(.data[["n"]] > 0, .data[["n"]], "")),
      size = 3.5
    ) +
    ggplot2::scale_fill_gradient(low = "white", high = "#3b6fb6") +
    ggplot2::labs(
      x = "Group found", y = NULL, fill = "Specimens",
      title = paste0("Taxa vs groups found \u2014 ", block_name),
      subtitle = sprintf("Adjusted Rand index = %.2f", ari)
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(face = "italic")
    )

  save_outputs(
    paste0("DAPC_taxon_vs_groups_", block_name), p_cross,
    base_height = max(3, 0.4 * length(taxon_lv) + 1.5),
    base_aspect_ratio = max(1.2, 0.35 * n_groups + 0.8)
  )
}

# ---- Save Excel ------------------------------------------------------------

membership_df <- data.frame(
  id = rownames(trait_mat),
  taxon = taxon,
  group = as.character(groups),
  assigned = colnames(post)[max.col(post, ties.method = "first")],
  max_posterior = round(apply(post, 1, max), 3),
  round(post, 4),
  row.names = NULL,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (save_xlsx) {
  sheets <- list(
    membership = membership_df,
    da_scores = data.frame(id = rownames(da_scores), da_scores,
                           row.names = NULL, check.names = FALSE)
  )
  if (!is.null(xval_df)) sheets$xval <- xval_df
  if (!is.null(bic_df)) sheets$bic <- bic_df
  if (!is.null(cross_tab)) {
    sheets$taxon_vs_groups <- data.frame(
      taxon = rownames(cross_tab),
      as.data.frame.matrix(cross_tab),
      row.names = NULL, check.names = FALSE
    )
  }

  openxlsx::write.xlsx(
    sheets,
    file.path(output_dir, paste0("DAPC_", block_name, ".xlsx"))
  )
}

if (verbose) {
  message("  Done: ", block_name)
}

list(
  summary = data.frame(
    block = block_name,
    mode = mode,
    n = n_spec,
    n_taxa = length(taxa_obs),
    n_groups = n_groups,
    n_pca = n_pca,
    n_da = n_da,
    xval_success = round(xval_success, 4),
    ari = round(ari, 4),
    stringsAsFactors = FALSE
  ),
  details = list(
    membership = membership_df,
    xval = xval_df,
    bic = bic_df,
    taxon_vs_groups = cross_tab
  )
)
}

# ---- Run all blocks ----------------------------------------------------------

all_results <- Filter(
  Negate(is.null),
  mapply(
    run_dapc_block,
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
    openxlsx::write.xlsx(summary_df, file.path(output_dir, "DAPC_summary.xlsx"))
  }
} else {
  summary_df <- NULL
}

if (verbose) {
  message("\nDAPC analysis done. Outputs saved in: ", output_dir)
}

invisible(summary_df)
}
