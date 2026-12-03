#' Pairwise niche overlap between taxa, separately for climate and edaphic variables
#'
#' @description
#' Quantifies the environmental niche overlap between every pair of taxa in the
#' geographical/environmental matrix produced by [geo_matrix_setting()].
#' Climate variables and edaphic variables (when available) are analysed
#' separately. For each block, the environmental space is defined by a
#' principal component analysis (PCA) fitted to the environment available in
#' the combined calibration area of all taxa (the union of each taxon's minimum
#' convex polygon, buffered by `buffer_km`). Occurrence records are projected
#' onto this PCA, and niche overlap is measured in the plane of the first two
#' axes with Schoener's D, following the PCA-env framework implemented in
#' \pkg{ecospat}. For each pair, niche equivalency and niche similarity are
#' tested by permutation, and niche dynamics indices (expansion, stability and
#' unfilling) are computed.
#'
#' @details
#' \strong{Input.} `geodata` must be the data frame returned by
#' [geo_matrix_setting()], carrying the `"env_cols"` attribute. It must contain
#' the columns `taxon`, `decimalLatitude` and `decimalLongitude` (WGS84), and
#' the environmental columns listed in `attr(geodata, "env_cols")`. The raster
#' layers used to sample the background are taken from the attributes
#' `"clim_stack"` (climate block) and `"soil_stack"` (edaphic block) that
#' [geo_matrix_setting()] attaches, so the same rasters are used for the
#' occurrence values and for the background. The climate block (`"clim"`, which includes `"elevation"`) and the edaphic
#' block (`"edaphic"`) are analysed separately, as selected with `blocks`. All
#' taxa in `geodata` are compared; to restrict the analysis, use
#' `species_selected` in [geo_matrix_setting()].
#'
#' \strong{Environmental space.} The calibration area is built once: a minimum
#' convex polygon is drawn around the records of each taxon, buffered by
#' `buffer_km`, and all polygons are united. The same area is used for all
#' taxa and both blocks. For each block, 10,000 random cells are drawn from
#' the block's raster stack inside this area and form the background. Then:
#' \enumerate{
#'   \item Variables with zero variance in the background are dropped.
#'   \item Highly collinear variables (|r| > `cor_cutoff`) are removed from the
#'   background with [caret::findCorrelation()]. The variables removed are
#'   documented in `Removed_correlated_variables.xlsx`. With
#'   `cor_cutoff = 1` no variable is removed for collinearity.
#'   \item A PCA (centred and scaled) is fitted to the background.
#'   \item The occurrence records (with complete data for the block) are
#'   projected onto the background PCA. Records that fall outside the range of
#'   the background scores are dropped with a warning (at least 20 background
#'   cells are required).
#' }
#'
#' The niche analyses use the first two principal components (PC1 and PC2),
#' because the \pkg{ecospat} density grids are two-dimensional.
#'
#' \strong{Niche overlap.} For every pair of taxa with at least `min_occ`
#' records each, an occurrence density grid of `grid_size` x `grid_size` cells
#' is built for each taxon with [ecospat::ecospat.grid.clim.dyn()]; Schoener's
#' D is computed with [ecospat::ecospat.niche.overlap()] (D ranges from 0, no
#' overlap, to 1, identical niches); and the following are estimated with
#' `iterations` permutations:
#'
#' \itemize{
#'   \item the \emph{equivalency test}
#'   ([ecospat::ecospat.niche.equivalency.test()]), which asks whether the
#'   niches of the two taxa are identical. It is run with the alternative
#'   hypothesis of niche divergence (observed D lower than the null), so a
#'   small p-value rejects niche equivalency;
#'   \item the \emph{similarity test}
#'   ([ecospat::ecospat.niche.similarity.test()], `rand.type = 2`), which asks
#'   whether the niches are more similar than expected by chance given the
#'   environment available in the calibration area (alternative hypothesis of
#'   niche conservatism). The test is asymmetric, because only the second
#'   niche is shifted, so it is run in both directions
#'   (taxon1 -> taxon2 and taxon2 -> taxon1).
#' }
#'
#' Niche dynamics indices are computed with
#' [ecospat::ecospat.niche.dyn.index()] (`intersection = 0.1`): `expansion`,
#' `stability` and `unfilling`, taken from the weighted index
#' (`dynamic.index.w`). Tests are significant when p < `alpha`. Fewer than 999
#' permutations triggers a warning, as they are generally discouraged for
#' publication. The random seed (`seed`) is set at the start of each block
#' (background sampling) and of each pair (permutations) for reproducibility.
#' Permutation results obtained in parallel (`n_cores > 1`) are not guaranteed
#' to be reproducible, because the seed is not propagated to the workers; use
#' `n_cores = 1` for exact reproducibility.
#'
#' A pair that fails at any step produces a warning and is skipped, so one
#' problematic pair does not stop the whole run. Likewise, a block that fails
#' produces a warning and does not stop the other block. Taxa without any
#' analysed pair are omitted from the heatmap.
#'
#' \strong{Output.} When `save = TRUE`, files are written to a dated sub-folder
#' of `"Figs_NicheOverlap"` in the working directory, with one folder per block
#' (for example `"Figs_NicheOverlap/18Sep2026/climate"` and
#' `"Figs_NicheOverlap/18Sep2026/edaphic"`), created if needed. Each block
#' folder contains:
#'
#' \itemize{
#'   \item `EnvPCA_scree_combined`: cumulative variance explained by each PCA
#'   axis of the background;
#'   \item `Environmental_PCA_loadings.xlsx` and
#'   `Environmental_PCA_variance.xlsx`: PC1-PC2 loadings, and variance
#'   explained by each axis;
#'   \item `Removed_correlated_variables.xlsx`: variables dropped for
#'   collinearity (only if any were dropped);
#'   \item `NicheTest_<taxon1>vs<taxon2>`: null distributions of the
#'   equivalency and similarity tests against the observed D, for each pair;
#'   \item `NicheOverlap_heatmap`: matrix of pairwise D;
#'   \item `NicheSpace_combined`: PC1-PC2 space with the density of the
#'   background and the occurrences of each taxon;
#'   \item `NicheOverlap_all_results.xlsx`: the full results table.
#' }
#'
#' Characters other than letters, digits, `.`, `_` and `-` in taxon names are
#' replaced by `_` in file names. Plots are saved in the formats given by
#' `file_formats`; tables are always saved as `.xlsx`.
#'
#' @param geodata Data frame returned by [geo_matrix_setting()], carrying the
#' `"env_cols"` attribute.
#'
#' @param blocks Character vector, one or both of `"climate"` and `"edaphic"`.
#' Each block is analysed separately, with its own PCA and background space.
#' Default is both.
#'
#' @param cor_cutoff Numeric between 0 and 1. Environmental variables with
#' pairwise absolute correlation above this value in the background are
#' removed. Use `1` to keep all variables. Default is `0.8`.
#'
#' @param grid_size Integer. Resolution (number of cells per axis) of the
#' environmental density grid. Default is `100`.
#'
#' @param iterations Integer. Number of permutations for the equivalency and
#' similarity tests. Default is `1000`.
#'
#' @param alpha Numeric. Significance threshold for the tests. Default is
#' `0.05`.
#'
#' @param min_occ Integer. Minimum number of records per taxon required for a
#' pair to be analysed. Default is `3`.
#'
#' @param buffer_km Numeric. Distance, in km, by which the minimum convex
#' polygon of each taxon is buffered to define the calibration area. Default is
#' `1000`.
#'
#' @param n_cores Integer. Number of cores used by \pkg{ecospat} for the
#' permutation tests. Default is `1`.
#'
#' @param seed Integer or `NULL`. Random seed set before the background
#' sampling of each block and before each pair's permutation tests. Default is
#' `123`. If `NULL`, the random state is left untouched.
#'
#' @param save Logical. If `TRUE` (default), figures and tables are written to
#' disk. If `FALSE`, nothing is saved and results are only returned.
#'
#' @param file_formats Character vector specifying which image formats to
#' save. One or more of `"pdf"` and `"jpg"`. Default is
#' `c("pdf", "jpg")`. Ignored when `save = FALSE`.
#'
#' @param verbose Logical. If `TRUE` (default), prints progress messages,
#' including the variables removed, the PCA summary and, for each pair, the
#' overlap statistics.
#'
#' @return
#' Invisibly, a named list with one element per analysed block (`climate`
#' and/or `edaphic`), each a list with the elements:
#' \describe{
#'   \item{`results`}{A data frame with one row per analysed pair:
#'   `taxon1`, `taxon2`, `n1`, `n2` (records), `schoener_D`, `equiv_p`,
#'   `equiv_sig` (`TRUE` when niche equivalency is rejected),
#'   `equiv_null_mean`, `equiv_null_q025`, `equiv_null_q975`,
#'   `similarity_p_1to2`, `similarity_sig_1to2`, `sim_null_mean_1to2`,
#'   `similarity_p_2to1`, `similarity_sig_2to1`, `sim_null_mean_2to1`
#'   (`TRUE` when the niches are more similar than random, in that direction),
#'   `n_permutations`,
#'   `expansion`, `stability`, `unfilling`, plus `PC1_variance`,
#'   `PC2_variance`, `n_variables` and `variables_used`.}
#'   \item{`D_matrix`}{Symmetric matrix of Schoener's D between taxa (`NA` on
#'   the diagonal and for pairs not analysed).}
#'   \item{`pca`}{The [stats::prcomp()] object of the block's background PCA.}
#'   \item{`variables`}{Character vector of the environmental variables used
#'   in the PCA.}
#'   \item{`removed_variables`}{Character vector of the variables removed for
#'   zero variance or collinearity.}
#'   \item{`plots`}{A named list of [ggplot2::ggplot()] objects: `scree`,
#'   `heatmap`, `niche_space`, and `tests`, a list with one null-distribution
#'   plot per pair.}
#'   \item{`output_dir`}{Path of the folder where files were saved, or `NULL`
#'   if `save = FALSE`.}
#' }
#'
#' @references
#' Broennimann, O. et al. (2012). Measuring ecological niche overlap from
#' occurrence and spatial environmental data. *Global Ecology and
#' Biogeography* 21: 481-497. \doi{10.1111/j.1466-8238.2011.00698.x}
#'
#' Di Cola, V. et al. (2017). ecospat: an R package to support spatial
#' analyses and modeling of species niches and distributions. *Ecography* 40:
#' 774-787. \doi{10.1111/ecog.02671}
#'
#' Warren, D. L., Glor, R. E. & Turelli, M. (2008). Environmental niche
#' equivalency versus conservatism: quantitative approaches to niche
#' evolution. *Evolution* 62: 2868-2883.
#' \doi{10.1111/j.1558-5646.2008.00482.x}
#'
#' @seealso
#' [geo_matrix_setting()], [geo_enm()], [geo_bioclim_maps()]
#'
#' @examples
#' \dontrun{
#' geo <- geo_matrix_setting(
#'   xlsx_path = "occurrence_data.xlsx",
#'   taxon_col = "species",
#'   edaphic = TRUE
#' )
#'
#' # Default run: climate and edaphic analysed separately
#' nic <- geo_niche_overlap(geo)
#'
#' # Climate only, without removing correlated variables
#' nic <- geo_niche_overlap(geo, blocks = "climate", cor_cutoff = 1)
#'
#' # Results table and matrix of Schoener's D, per block
#' nic$climate$results
#' nic$edaphic$D_matrix
#'
#' # Quick exploratory run without saving files
#' nic <- geo_niche_overlap(geo, iterations = 100, save = FALSE)
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_line geom_point geom_vline
#' @importFrom ggplot2 geom_histogram geom_density geom_tile geom_text
#' @importFrom ggplot2 stat_density_2d after_stat facet_wrap labs theme
#' @importFrom ggplot2 theme_bw theme_minimal element_blank element_text
#' @importFrom ggplot2 scale_x_continuous scale_x_discrete scale_y_discrete
#' @importFrom ggplot2 scale_fill_gradient scale_fill_manual scale_fill_viridis_c
#' @importFrom ggplot2 scale_colour_identity coord_fixed
#' @importFrom cowplot save_plot
#' @importFrom openxlsx write.xlsx
#' @importFrom sf st_as_sf st_geometry st_union st_convex_hull st_buffer sf_use_s2
#' @importFrom terra vect project crs crop mask spatSample
#' @importFrom rlang .data
#' @importFrom stats complete.cases var cor prcomp predict na.omit quantile setNames
#' @importFrom utils combn
#'
#' @export

geo_niche_overlap <- function(geodata,
                              blocks = c("climate", "edaphic"),
                              cor_cutoff = 0.8,
                              grid_size = 100,
                              iterations = 1000,
                              alpha = 0.05,
                              min_occ = 3,
                              buffer_km = 1000,
                              n_cores = 1,
                              seed = 123,
                              save = TRUE,
                              file_formats = c("pdf", "jpg"),
                              verbose = TRUE) {

# ---- Validate input ---------------------------------------------------------

if (!is.data.frame(geodata)) {
stop("`geodata` must be the data frame returned by `geo_matrix_setting()`.")
}

if (!"taxon" %in% names(geodata)) {
stop("`geodata` must contain a `taxon` column.")
}

env_cols <- attr(geodata, "env_cols")

if (is.null(env_cols) || is.null(env_cols$clim)) {
stop(
  "`geodata` has no valid \"env_cols\" attribute. ",
  "Build it with `geo_matrix_setting()`."
)
}

if (!all(c("decimalLatitude", "decimalLongitude") %in% names(geodata))) {
stop("`geodata` must contain `decimalLatitude` and `decimalLongitude` columns.")
}

raster_sets <- list(
climate = attr(geodata, "clim_stack"),
edaphic = attr(geodata, "soil_stack")
)

if (!inherits(raster_sets$climate, "SpatRaster")) {
stop(
  "`geodata` has no valid \"clim_stack\" attribute (it is lost when ",
  "`geodata` is subset, copied or reloaded from disk). Rebuild it with ",
  "`geo_matrix_setting()`."
)
}

if (!is.numeric(cor_cutoff) || length(cor_cutoff) != 1L ||
  cor_cutoff <= 0 || cor_cutoff > 1) {
stop("`cor_cutoff` must be a single number in (0, 1].")
}

if (!is.numeric(grid_size) || length(grid_size) != 1L || grid_size < 10) {
stop("`grid_size` must be a single integer of at least 10.")
}

if (!is.numeric(iterations) || length(iterations) != 1L || iterations < 1) {
stop("`iterations` must be a single positive integer.")
}

if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) {
stop("`alpha` must be a single number between 0 and 1.")
}

if (!is.numeric(min_occ) || length(min_occ) != 1L || min_occ < 2) {
stop("`min_occ` must be a single integer of at least 2.")
}

if (!is.numeric(buffer_km) || length(buffer_km) != 1L || buffer_km < 0) {
stop("`buffer_km` must be a single non-negative number (km).")
}

if (!is.numeric(n_cores) || length(n_cores) != 1L || n_cores < 1) {
stop("`n_cores` must be a single positive integer.")
}

if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L)) {
stop("`seed` must be NULL or a single number.")
}

if (!is.logical(save) || length(save) != 1L) {
stop("`save` must be TRUE or FALSE.")
}

if (!is.character(file_formats) || length(file_formats) < 1L) {
stop("`file_formats` must be a character vector with at least one format.")
}

file_formats <- match.arg(
file_formats,
choices = c("pdf", "jpg"),
several.ok = TRUE
)

if (!is.logical(verbose) || length(verbose) != 1L) {
stop("`verbose` must be TRUE or FALSE.")
}

if (!is.character(blocks) || length(blocks) < 1L) {
stop("`blocks` must be \"climate\", \"edaphic\" or both.")
}

blocks <- match.arg(blocks, choices = c("climate", "edaphic"), several.ok = TRUE)

if (iterations < 999) {
warning(
  "Permutation tests with fewer than 999 iterations are generally ",
  "discouraged for publication."
)
}

.check_suggested(c("ecospat", "ggnewscale"), "geo_niche_overlap")

# ---- Calibration area (built once, shared by all taxa and blocks) ----------

coord_cols <- c(lon = "decimalLongitude", lat = "decimalLatitude")
calib <- .geo_calibration_area(geodata, coord_cols, buffer_km)

if (verbose) {
message("Calibration area: union of per-taxon minimum convex polygons, ",
        "buffered by ", buffer_km, " km.")
}

# ---- Run one analysis per block ---------------------------------------------

root_dir <- NULL
if (save) root_dir <- file.path("Figs_NicheOverlap", format(Sys.time(), "%d%b%Y"))

env_sets <- list(
climate = intersect(unique(env_cols$clim),    names(geodata)),
edaphic = intersect(unique(env_cols$edaphic), names(geodata))
)

out <- list()

for (b in blocks) {
vars <- env_sets[[b]]

if (length(vars) < 2) {
  warning("Skipping the ", b, " analysis: fewer than 2 variables available.",
          call. = FALSE)
  next
}

if (!inherits(raster_sets[[b]], "SpatRaster")) {
  warning("Skipping the ", b, " analysis: no raster stack in `geodata` ",
          "(attribute missing).", call. = FALSE)
  next
}

if (verbose) message("\n===== Niche overlap: ", b, " =====")

out_dir_b <- NULL
if (save) {
  out_dir_b <- file.path(root_dir, b)
  dir.create(out_dir_b, recursive = TRUE, showWarnings = FALSE)
}

out[[b]] <- tryCatch(
  .geo_niche_overlap_one(
    geodata = geodata, env_all_vars = vars, env_source = b,
    calib = calib, env_rasters = raster_sets[[b]],
    output_dir = out_dir_b, cor_cutoff = cor_cutoff,
    grid_size = grid_size, iterations = iterations, alpha = alpha,
    min_occ = min_occ, n_cores = n_cores, seed = seed, save = save,
    file_formats = file_formats, verbose = verbose
  ),
  error = function(e) {
    warning("The ", b, " analysis failed: ", conditionMessage(e), call. = FALSE)
    NULL
  }
)
}

out <- out[!vapply(out, is.null, logical(1))]
if (length(out) == 0) stop("No environmental block produced valid niche overlap results.")

invisible(out)
}

#' Niche overlap for one environmental block (internal worker)
#'
#' @keywords internal
#' @noRd
.geo_niche_overlap_one <- function(geodata, env_all_vars, env_source,
                               calib, env_rasters, output_dir,
                               cor_cutoff, grid_size, iterations, alpha,
                               min_occ, n_cores, seed, save,
                               file_formats, verbose) {

min_background <- 20   # minimum background cells for the PCA
n_background <- 10000  # background cells sampled in the calibration area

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

if ("jpg" %in% file_formats) {
  cowplot::save_plot(
    file.path(output_dir, paste0(filename_stub, ".jpg")),
    plot_obj,
    ncol = 1,
    nrow = nrow,
    base_height = base_height,
    base_aspect_ratio = base_aspect_ratio,
    base_width = NULL
  )
}
}

# ENVIRONMENTAL PCA SPACE (one block, fitted on the background)

missing_layers <- setdiff(env_all_vars, names(env_rasters))
if (length(missing_layers) > 0) {
stop("The raster stack in `geodata` has no layer named: ",
     paste(missing_layers, collapse = ", "))
}

if (!is.null(seed)) set.seed(seed)

bg_env <- .geo_sample_background(calib, env_rasters, env_all_vars, n_background)

if (nrow(bg_env) < min_background) {
stop("Fewer than ", min_background,
     " background cells available in the calibration area.")
}

if (verbose) {
message("  Background: ", nrow(bg_env), " cells sampled in the calibration area.")
}

# ---- Drop zero-variance variables ----------------------------------------------
keep_var <- vapply(bg_env, function(x) stats::var(x, na.rm = TRUE) > 0, logical(1))
zero_var <- names(bg_env)[!keep_var]
bg_env <- bg_env[, keep_var, drop = FALSE]

if (ncol(bg_env) < 2) {
stop("Fewer than 2 variables with variation remain in the background.")
}

# ---- Drop highly correlated variables (|r| > cor_cutoff) --------------------------
high_cor <- character(0)

if (cor_cutoff < 1) {
cor_mat <- stats::cor(bg_env)
.check_suggested("caret", "geo_niche_overlap")
high_cor <- caret::findCorrelation(cor_mat, cutoff = cor_cutoff, names = TRUE)
}

removed_variables <- unique(c(zero_var, high_cor))

if (length(high_cor) > 0) {

if (verbose) {
  message("  Dropping ", length(high_cor), " collinear variable(s): ",
          paste(high_cor, collapse = ", "))
}

bg_env <- bg_env[, setdiff(names(bg_env), high_cor), drop = FALSE]

# Document exactly which predictors were excluded due to collinearity
if (save) {
  openxlsx::write.xlsx(
    data.frame(Removed = high_cor),
    file.path(output_dir, "Removed_correlated_variables.xlsx"),
    overwrite = TRUE
  )
}
}

if (ncol(bg_env) < 2) {
stop("Fewer than 2 variables remain after collinearity filtering.")
}

# ---- PCA on the background of this block -------------------------------------------
pca_res <- stats::prcomp(bg_env, scale. = TRUE)

var_exp <- summary(pca_res)$importance[2, ]
cum_var <- cumsum(var_exp)

if (verbose) {
message("  Environmental source: ", env_source,
        " (", ncol(bg_env), " variables)")
message(sprintf(
  "  PC1 = %.1f%% | PC2 = %.1f%% | PC1 + PC2 = %.1f%%",
  var_exp[1] * 100, var_exp[2] * 100, (var_exp[1] + var_exp[2]) * 100
))
}

# PCA loadings and variance-explained tables
loadings <- data.frame(
Variable = rownames(pca_res$rotation),
PC1 = pca_res$rotation[, 1],
PC2 = pca_res$rotation[, 2]
)

eig <- data.frame(
PC = paste0("PC", seq_along(var_exp)),
Variance = round(var_exp, 4),
Cumulative = round(cum_var, 4)
)

if (save) {
openxlsx::write.xlsx(
  loadings, file.path(output_dir, "Environmental_PCA_loadings.xlsx"),
  overwrite = TRUE
)
openxlsx::write.xlsx(
  eig, file.path(output_dir, "Environmental_PCA_variance.xlsx"),
  overwrite = TRUE
)
}

# Scree plot
scree_df <- data.frame(axis = seq_along(cum_var), cum_var = cum_var)

p_scree <- ggplot2::ggplot(scree_df, ggplot2::aes(x = .data$axis, y = .data$cum_var)) +
ggplot2::geom_line() +
ggplot2::geom_point(size = 2) +
ggplot2::geom_vline(xintercept = 2, linetype = "dashed", color = "blue") +
ggplot2::scale_x_continuous(breaks = seq_along(cum_var)) +
ggplot2::labs(
  x = "PCA axis", y = "Cumulative variance explained",
  title = paste0("Environmental PCA (", env_source, ") \u2014 cumulative variance"),
  subtitle = "Blue line: axes used for niche overlap (PC1+PC2)"
) +
ggplot2::theme_bw()

if (save) {
save_outputs(
  "EnvPCA_scree_combined", p_scree,
  base_height = 5, base_aspect_ratio = 1.4
)
}

# Background scores in PC1-PC2 space: the environmental space used by ecospat
glob_scores <- as.data.frame(pca_res$x[, 1:2, drop = FALSE])
names(glob_scores) <- c("PC1", "PC2")

# ---- Project occurrence records onto the background PCA ------------------------
occ_env <- geodata[, colnames(bg_env), drop = FALSE]
occ_env[] <- lapply(occ_env, as.numeric)
ok <- stats::complete.cases(occ_env) & !is.na(geodata$taxon)

occ_scores <- as.data.frame(
stats::predict(pca_res, newdata = occ_env[ok, , drop = FALSE])[, 1:2, drop = FALSE]
)
names(occ_scores) <- c("PC1", "PC2")
taxon_vec <- geodata$taxon[ok]

# ecospat grids span the background range: drop records outside it
rng1 <- range(glob_scores$PC1)
rng2 <- range(glob_scores$PC2)
inside <- occ_scores$PC1 >= rng1[1] & occ_scores$PC1 <= rng1[2] &
occ_scores$PC2 >= rng2[1] & occ_scores$PC2 <= rng2[2]

if (any(!inside)) {
warning(sum(!inside), " record(s) fall outside the background ",
        "environmental space (", env_source, ") and were dropped.",
        call. = FALSE)
occ_scores <- occ_scores[inside, , drop = FALSE]
taxon_vec <- taxon_vec[inside]
}

# RESOLVE TAXA

run_taxa <- sort(unique(stats::na.omit(taxon_vec)))
run_taxa <- run_taxa[nzchar(trimws(run_taxa))]

if (length(run_taxa) < 2) {
stop("Need at least 2 taxa with complete environmental data to compare niche overlap.")
}

taxon_pairs <- utils::combn(run_taxa, 2, simplify = FALSE)

if (verbose) {
message("  Taxa: ", paste(run_taxa, collapse = ", "))
message("  Pairwise comparisons: ", length(taxon_pairs))
}

# NICHE OVERLAP

results_list <- list()
test_plots <- list()

for (pair in taxon_pairs) {

t1 <- pair[1]
t2 <- pair[2]

if (verbose) message("\n  --- ", t1, " vs ", t2, " ---")

if (!is.null(seed)) set.seed(seed)

occ1 <- occ_scores[taxon_vec == t1, , drop = FALSE]
occ2 <- occ_scores[taxon_vec == t2, , drop = FALSE]

if (nrow(occ1) < min_occ || nrow(occ2) < min_occ) {
  warning("Skipping ", t1, " vs ", t2, ": fewer than ", min_occ,
          " occurrences (n1 = ", nrow(occ1), ", n2 = ", nrow(occ2), ").",
          call. = FALSE)
  next
}

z1 <- .try_warn(
  ecospat::ecospat.grid.clim.dyn(
    glob = glob_scores, glob1 = glob_scores, sp = occ1, R = grid_size
  ),
  paste0("Grid construction failed for ", t1)
)

z2 <- .try_warn(
  ecospat::ecospat.grid.clim.dyn(
    glob = glob_scores, glob1 = glob_scores, sp = occ2, R = grid_size
  ),
  paste0("Grid construction failed for ", t2)
)

if (is.null(z1) || is.null(z2)) next

ov <- ecospat::ecospat.niche.overlap(z1, z2, cor = TRUE)
D <- unname(ov$D)

# Equivalency: H1 = niches are LESS equivalent than random (divergence),
# so a small p rejects niche equivalency.
eq_test <- .try_warn(
  do.call(
    ecospat::ecospat.niche.equivalency.test,
    c(list(z1, z2, rep = iterations, ncores = n_cores),
      .alt_arg(ecospat::ecospat.niche.equivalency.test, "lower"))
  ),
  "Equivalency test failed"
)

# Similarity: H1 = niches are MORE similar than random (conservatism).
# The test is asymmetric (rand.type = 2 shifts only the second niche
# within its available space), so it is run in both directions.
sim_12 <- .try_warn(
  do.call(
    ecospat::ecospat.niche.similarity.test,
    c(list(z1, z2, rep = iterations, rand.type = 2, ncores = n_cores),
      .alt_arg(ecospat::ecospat.niche.similarity.test, "higher"))
  ),
  paste0("Similarity test (", t1, " -> ", t2, ") failed")
)

sim_21 <- .try_warn(
  do.call(
    ecospat::ecospat.niche.similarity.test,
    c(list(z2, z1, rep = iterations, rand.type = 2, ncores = n_cores),
      .alt_arg(ecospat::ecospat.niche.similarity.test, "higher"))
  ),
  paste0("Similarity test (", t2, " -> ", t1, ") failed")
)

if (is.null(eq_test) || is.null(sim_12) || is.null(sim_21)) next

# Niche dynamics indices (expansion/stability/unfilling), Guisan et al. 2014
dyn <- tryCatch(
  ecospat::ecospat.niche.dyn.index(z1, z2, intersection = 0.1),
  error = function(e) NULL
)

dyn_val <- function(name) {
  if (is.null(dyn)) NA_real_ else round(unname(dyn$dynamic.index.w[name]), 4)
}

if (verbose) {
  message("  D             : ", round(D, 4))
  message("  Equivalency p (divergence)        : ", round(eq_test$p.D, 4))
  message("  Similarity p (", t1, " -> ", t2, ") : ", round(sim_12$p.D, 4))
  message("  Similarity p (", t2, " -> ", t1, ") : ", round(sim_21$p.D, 4))
  if (!is.null(dyn)) {
    message("  Expansion     : ", dyn_val("expansion"))
    message("  Stability     : ", dyn_val("stability"))
    message("  Unfilling     : ", dyn_val("unfilling"))
  }
}

# ---- Null distribution plot --------------------------------------------------
eq_sim <- eq_test$sim[, "D"]
sim_sim_12 <- sim_12$sim[, "D"]
sim_sim_21 <- sim_21$sim[, "D"]

test_lev <- c("Equivalency",
              paste0("Similarity (", t1, " \u2192 ", t2, ")"),
              paste0("Similarity (", t2, " \u2192 ", t1, ")"))

null_df <- data.frame(
  D = c(eq_sim, sim_sim_12, sim_sim_21),
  test = factor(
    rep(test_lev, c(length(eq_sim), length(sim_sim_12), length(sim_sim_21))),
    levels = test_lev
  )
)
obs_df <- data.frame(D = rep(D, 3), test = factor(test_lev, levels = test_lev))

p_null <- ggplot2::ggplot(null_df, ggplot2::aes(x = .data$D)) +
  ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(.data$density)),
                          bins = 30, fill = "gray80", color = "white") +
  ggplot2::geom_density(fill = "gray70", alpha = 0.4) +
  ggplot2::geom_vline(data = obs_df, ggplot2::aes(xintercept = .data$D),
                      color = "red", linewidth = 0.8) +
  ggplot2::facet_wrap(~ test, scales = "free_y") +
  ggplot2::labs(
    x = "Schoener's D", y = "Density",
    title = paste0(t1, " vs ", t2, " \u2014 ", env_source, " environmental space"),
    subtitle = paste0("Observed D = ", round(D, 4),
                      " | Eq. p = ", round(eq_test$p.D, 4),
                      " | Sim. p = ", round(sim_12$p.D, 4), " / ",
                      round(sim_21$p.D, 4))
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(panel.grid = ggplot2::element_blank())

pair_name <- paste0(t1, "vs", t2)
test_plots[[pair_name]] <- p_null

if (save) {
  file_stub <- gsub("[^[:alnum:]._-]+", "_", pair_name)
  save_outputs(
    paste0("NicheTest_", file_stub), p_null,
    base_height = 4.5, base_aspect_ratio = 2.6
  )
}

results_list[[pair_name]] <- data.frame(
  taxon1 = t1,
  taxon2 = t2,
  n1 = nrow(occ1),
  n2 = nrow(occ2),
  schoener_D = round(D, 4),
  equiv_p = round(eq_test$p.D, 4),
  equiv_sig = eq_test$p.D < alpha,
  equiv_null_mean = round(mean(eq_sim), 4),
  equiv_null_q025 = round(unname(stats::quantile(eq_sim, 0.025)), 4),
  equiv_null_q975 = round(unname(stats::quantile(eq_sim, 0.975)), 4),
  similarity_p_1to2 = round(sim_12$p.D, 4),
  similarity_sig_1to2 = sim_12$p.D < alpha,
  sim_null_mean_1to2 = round(mean(sim_sim_12), 4),
  similarity_p_2to1 = round(sim_21$p.D, 4),
  similarity_sig_2to1 = sim_21$p.D < alpha,
  sim_null_mean_2to1 = round(mean(sim_sim_21), 4),
  n_permutations = iterations,
  expansion = dyn_val("expansion"),
  stability = dyn_val("stability"),
  unfilling = dyn_val("unfilling")
)
}

if (length(results_list) == 0) {
stop("No taxon pairs produced valid niche overlap results.")
}

results_df <- do.call(rbind, results_list)
rownames(results_df) <- NULL

# PCA/variable metadata added to the results table
results_df$PC1_variance <- round(unname(var_exp[1]), 4)
results_df$PC2_variance <- round(unname(var_exp[2]), 4)
results_df$n_variables <- ncol(bg_env)
results_df$variables_used <- paste(colnames(bg_env), collapse = ", ")

# PAIRWISE D HEATMAP

mat <- matrix(NA_real_, length(run_taxa), length(run_taxa),
            dimnames = list(run_taxa, run_taxa))

for (i in seq_len(nrow(results_df))) {
mat[results_df$taxon1[i], results_df$taxon2[i]] <- results_df$schoener_D[i]
mat[results_df$taxon2[i], results_df$taxon1[i]] <- results_df$schoener_D[i]
}

# Only taxa that produced at least one result
plot_taxa <- run_taxa[run_taxa %in% c(results_df$taxon1, results_df$taxon2)]

if (verbose && length(plot_taxa) < length(run_taxa)) {
message("  Taxa without any analysed pair (omitted from heatmap): ",
        paste(setdiff(run_taxa, plot_taxa), collapse = ", "))
}

mat_plot <- mat[plot_taxa, plot_taxa, drop = FALSE]

heat_df <- as.data.frame(as.table(mat_plot), stringsAsFactors = FALSE)
names(heat_df) <- c("taxon1", "taxon2", "D")
heat_df$taxon1 <- factor(heat_df$taxon1, levels = plot_taxa)
heat_df$taxon2 <- factor(heat_df$taxon2, levels = rev(plot_taxa))

# Keep the lower triangle only (each pair shown once, no diagonal)
heat_df <- heat_df[as.integer(heat_df$taxon1) <
                   length(plot_taxa) + 1 - as.integer(heat_df$taxon2), ]
heat_df <- heat_df[!is.na(heat_df$D), ]
heat_df$label_col <- ifelse(heat_df$D > 0.5, "white", "black")

p_heat <- ggplot2::ggplot(
heat_df, ggplot2::aes(x = .data$taxon1, y = .data$taxon2, fill = .data$D)
) +
ggplot2::geom_tile(color = "white", linewidth = 0.8) +
ggplot2::geom_text(
  ggplot2::aes(label = sprintf("%.2f", .data$D), colour = .data$label_col),
  size = 4, show.legend = FALSE
) +
ggplot2::scale_colour_identity() +
ggplot2::scale_fill_viridis_c(
  option = "mako", direction = -1, limits = c(0, 1),
  name = "Schoener's D"
) +
ggplot2::scale_x_discrete(drop = FALSE) +
ggplot2::scale_y_discrete(drop = FALSE) +
ggplot2::coord_fixed() +
ggplot2::labs(x = NULL, y = NULL,
              title = paste0("Niche overlap (", env_source, " space)")) +
ggplot2::theme_minimal(base_size = 12) +
ggplot2::theme(
  axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, face = "italic"),
  axis.text.y = ggplot2::element_text(face = "italic"),
  panel.grid = ggplot2::element_blank(),
  plot.title = ggplot2::element_text(hjust = 0.5)
)

if (save) {
save_outputs(
  "NicheOverlap_heatmap", p_heat,
  base_height = 5, base_aspect_ratio = 1
)
}

# PCA DENSITY PLOT: background space + occurrences by taxon

in_run <- !is.na(taxon_vec) & taxon_vec %in% run_taxa
occ_df <- cbind(occ_scores[in_run, , drop = FALSE], taxon = taxon_vec[in_run])

color_vector <- stats::setNames(viridisLite::viridis(length(run_taxa)), run_taxa)

p_pca <- ggplot2::ggplot() +
ggplot2::stat_density_2d(
  data = glob_scores,
  ggplot2::aes(x = .data$PC1, y = .data$PC2, fill = ggplot2::after_stat(.data$level)),
  geom = "polygon", alpha = 0.3, show.legend = FALSE
) +
ggplot2::scale_fill_gradient(low = "white", high = "gray40") +
ggnewscale::new_scale_fill() +
ggplot2::geom_point(
  data = occ_df,
  ggplot2::aes(x = .data$PC1, y = .data$PC2, fill = .data$taxon),
  shape = 21, size = 2, colour = "white", alpha = 0.8
) +
ggplot2::scale_fill_manual(values = color_vector) +
ggplot2::labs(
  x = paste0("PC1 (", round(var_exp[1] * 100, 1), "%)"),
  y = paste0("PC2 (", round(var_exp[2] * 100, 1), "%)"),
  fill = "taxon",
  title = paste0("Environmental space (", env_source, ")")
) +
ggplot2::theme_bw() +
ggplot2::theme(
  panel.grid = ggplot2::element_blank(),
  legend.text = ggplot2::element_text(face = "italic")
)

if (save) {
save_outputs(
  "NicheSpace_combined", p_pca,
  base_height = 6, base_aspect_ratio = 1.3
)
}

# SAVE RESULTS

if (save) {
openxlsx::write.xlsx(
  results_df, file.path(output_dir, "NicheOverlap_all_results.xlsx"),
  overwrite = TRUE
)
}

if (verbose) {
if (save) {
  message("\nDone (", env_source, "). Outputs saved in: ", output_dir)
} else {
  message("\nDone (", env_source, "). Outputs were not saved (`save = FALSE`).")
}
}

invisible(list(
results = results_df,
D_matrix = mat,
pca = pca_res,
variables = colnames(bg_env),
removed_variables = removed_variables,
plots = list(scree = p_scree, heatmap = p_heat,
             niche_space = p_pca, tests = test_plots),
output_dir = output_dir
))
}

#' Combined calibration area of all taxa
#'
#' @description
#' Draws a minimum convex polygon around the records of each taxon, buffers it
#' by `buffer_km` and unites all polygons.
#'
#' @param geodata Data frame with a `taxon` column and coordinates.
#' @param coord_cols Named vector with the `lon` and `lat` column names.
#' @param buffer_km Buffer distance in km.
#'
#' @return An `sfc` geometry (WGS84).
#'
#' @keywords internal
#' @noRd
.geo_calibration_area <- function(geodata, coord_cols, buffer_km) {

d <- data.frame(
  lon = as.numeric(geodata[[coord_cols[["lon"]]]]),
  lat = as.numeric(geodata[[coord_cols[["lat"]]]]),
  taxon = as.character(geodata$taxon),
  stringsAsFactors = FALSE
)
d <- d[stats::complete.cases(d), , drop = FALSE]
d <- d[nzchar(trimws(d$taxon)), , drop = FALSE]

if (nrow(d) < 1) stop("No records with valid coordinates and taxon.")

# Buffer distances in metres require the spherical (s2) engine
old_s2 <- sf::sf_use_s2(TRUE)
on.exit(sf::sf_use_s2(old_s2), add = TRUE)

pts <- sf::st_as_sf(d, coords = c("lon", "lat"), crs = 4326)

polys <- lapply(split(pts, pts$taxon), function(p) {
  sf::st_buffer(
    sf::st_convex_hull(sf::st_union(sf::st_geometry(p))),
    dist = buffer_km * 1000
  )
})

sf::st_union(do.call(c, polys))
}

#' Sample the background environment inside the calibration area
#'
#' @param calib Calibration area returned by `.geo_calibration_area()`.
#' @param env_rasters SpatRaster with the environmental layers.
#' @param vars Names of the layers to use.
#' @param n Number of cells to sample.
#'
#' @return A data frame of environmental values (complete cases only).
#'
#' @keywords internal
#' @noRd
.geo_sample_background <- function(calib, env_rasters, vars, n) {

  calib_v <- terra::project(terra::vect(calib), terra::crs(env_rasters))

  r <- terra::mask(terra::crop(env_rasters[[vars]], calib_v), calib_v)

  bg <- terra::spatSample(r, size = n, method = "random", na.rm = TRUE)
  bg <- as.data.frame(bg)
  bg[] <- lapply(bg, as.numeric)

  stats::na.omit(bg)
}

#' Alternative-hypothesis argument of an ecospat test, across versions
#'
#' @description
#' Recent \pkg{ecospat} versions use `overlap.alternative` (`"higher"` or
#' `"lower"`); older ones use `alternative` (`"greater"` or `"lower"`). This
#' returns the right argument as a list, for use with [do.call()].
#'
#' @param fun An ecospat test function.
#' @param direction `"higher"` (more equivalent/similar than random) or
#' `"lower"` (less equivalent/similar than random).
#'
#' @return A named list with one element, or an empty list if neither
#' argument exists.
#'
#' @keywords internal
#' @noRd
.alt_arg <- function(fun, direction) {
  fm <- names(formals(fun))

  if ("overlap.alternative" %in% fm) {
    list(overlap.alternative = direction)
  } else if ("alternative" %in% fm) {
    list(alternative = if (direction == "higher") "greater" else "lower")
  } else {
    warning("This ecospat version has no argument to set the alternative ",
            "hypothesis; the default (higher overlap) is used.", call. = FALSE)
    list()
  }
}

#' Evaluate an expression, turning errors into warnings
#'
#' @description
#' Internal helper. Evaluates `expr`; if it fails, a warning with `fail_msg`
#' and the original error message is issued and `NULL` is returned.
#'
#' @param expr Expression to evaluate.
#' @param fail_msg Character. Message prefix used in the warning.
#'
#' @return The value of `expr`, or `NULL` on error.
#'
#' @keywords internal
#'
#' @noRd
.try_warn <- function(expr, fail_msg) {
  tryCatch(expr, error = function(e) {
    warning(fail_msg, ": ", conditionMessage(e), call. = FALSE)
    NULL
  })
}
