#' Ensemble species distribution models (ENM) for each taxon
#'
#' @description
#' Fits ensemble species distribution models (ecological niche models, ENM)
#' for every taxon in the geographical/environmental matrix produced by
#' [geo_matrix_setting()], using the \pkg{flexsdm} framework. For each taxon,
#' the function delimits a calibration area, samples pseudo-absences, fits up
#' to five algorithms (GLM, GAM, GBM, neural network and random forest),
#' combines them into a weighted ensemble, predicts habitat suitability across
#' the study region, estimates the importance and the direction of the effect
#' of each predictor, and produces a suitability map with a locator inset.
#' A heat map summarising the response of all taxa to the predictors is also
#' produced.
#'
#' Predictors are principal component (PC) axes derived from the raster
#' stacks stored as attributes of `geodata`: the climate stack
#' (`"clim_stack"`) and, when available, the edaphic stack (`"soil_stack"`).
#' The study region and the locator inset are derived automatically from the
#' geographical distribution of the records.
#'
#' @details
#' \strong{Input.} `geodata` must be the data frame returned by
#' [geo_matrix_setting()], carrying the `"clim_stack"` attribute and,
#' optionally, the `"soil_stack"` attribute. It must contain the columns
#' `taxon`, `decimalLatitude` and `decimalLongitude`. All taxa present in
#' `geodata` are modelled; to restrict the analysis to some taxa, use
#' `species_selected` in [geo_matrix_setting()].
#'
#' \strong{Study region.} The predictor stacks are cropped to the bounding box
#' of all occurrence records, expanded by `buffer_km` (converted to degrees at
#' about 111 km per degree) plus a 2-degree safety margin. This avoids
#' predicting over the whole globe and reduces memory use. Memory fraction of
#' \pkg{terra} is lowered to 0.2 during the run and restored on exit.
#'
#' \strong{Predictors (PCA).} Multicollinearity is handled by principal
#' component analysis, applied separately to the climatic and to the edaphic
#' variables (the edaphic group exists only if `"soil_stack"` is present, in
#' which case `env_source = "clim_edaphic"`; otherwise `env_source = "clim"`).
#' The soil stack is resampled (bilinear) to the climate raster grid only if
#' their geometries differ. For each group, a PCA on standardised variables
#' (mean 0, variance 1) is fitted on a random sample of 5000 cells of the
#' cropped study region, and the first axes that cumulatively explain at least
#' `pca_var` of the variance (default 95\%) are retained. Variables with no
#' variation in the sample are dropped before the PCA. The retained axes are
#' projected onto the whole study region (named `clim_PC1`, `clim_PC2`, ...,
#' `soil_PC1`, ...) and used as predictors for all taxa. Because the axes are
#' orthogonal, predictors are uncorrelated by construction.
#'
#' The contribution of each original variable to each retained PC is
#' returned (and saved) as loadings and as percentage contributions
#' (squared loading x 100, so each PC sums to 100). An overall contribution of
#' each variable to the retained axes, weighted by the variance explained by
#' each axis, is also provided. The sign of a PC is arbitrary, but it is fixed
#' within a run, so the direction of a response to a PC must be read together
#' with the loadings of that PC.
#'
#' \strong{Workflow per taxon.}
#' \enumerate{
#'   \item Occurrence records are selected. Taxa with fewer than `min_occ`
#'   records are skipped with a warning.
#'   \item A calibration area is built with [flexsdm::calib_area()]
#'   (`"bmcp"` method: buffered minimum convex polygon of width `buffer_km`),
#'   and predictors are cropped and masked to it.
#'   \item Pseudo-absences are sampled with [flexsdm::sample_pseudoabs()]
#'   (`"env_const"` method: environmentally constrained), at `pa_ratio`
#'   pseudo-absences per presence.
#'   \item Predictor values are extracted at presences and pseudo-absences,
#'   incomplete rows are removed, and data are split into `folds`
#'   cross-validation partitions ([flexsdm::part_random()], `"kfold"`).
#'   \item The five algorithms are fitted. GBM, neural network and random
#'   forest are tuned over a small hyperparameter grid
#'   ([flexsdm::tune_gbm()], [flexsdm::tune_net()], [flexsdm::tune_raf()],
#'   Sorensen metric); all are thresholded at the maximum sensitivity +
#'   specificity (`"max_sens_spec"`). The number of folds is capped at the
#'   number of presences, and the GAM is skipped when there are too few
#'   records for its coefficients. An algorithm that fails to converge is
#'   dropped; if fewer than two algorithms converge, the taxon is skipped.
#'   \item Models are combined with [flexsdm::fit_ensemble()], using the
#'   Sorensen index as the performance metric, and habitat suitability (0-1) is
#'   predicted across the study region with [flexsdm::sdm_predict()].
#'   \item Predictor (PC) importance is estimated, separately for each
#'   algorithm, by permutation with [flexsdm::sdm_varimp()], repeated
#'   `importance_perm` times and averaged (drop in the Sorensen index; negative
#'   values are set to 0). The direction of the effect of each PC is estimated
#'   from a partial dependence curve: the PC is varied over its 5-95\% range
#'   in the training data, the other PCs are held at their mean, and the
#'   Spearman correlation between the PC values and the predicted suitability
#'   is computed (positive: suitability increases with the PC; negative: it
#'   decreases; values near zero indicate no monotonic response, which may
#'   reflect a non-linear one; a flat curve is set to 0). Per-algorithm values
#'   are summarised for the taxon as a weighted mean, with weights
#'   proportional to the Sorensen index of each algorithm.
#'   \item A suitability map with the occurrence points, optional state
#'   borders and a locator inset is built.
#' }
#'
#' A failure at any step for one taxon produces a warning and moves on to the
#' next taxon, so a single problematic taxon does not stop the whole run. The
#' number of records must be at least `folds` for cross-validation partitions
#' to be created. If the direction cannot be computed for an algorithm (for
#' example, because its predictions fail), it is returned as `NA` with a
#' warning and ignored in the weighted mean.
#'
#' \strong{Output.} When `save = TRUE`, files are written to a dated sub-folder
#' of `"Figs_ENM"` in the working directory (for example
#' `"Figs_ENM/18Sep2026"`), created if needed. Common to all taxa:
#'
#' \itemize{
#'   \item `ENM_PCA.xlsx`: variance explained per axis, loadings and
#'   percentage contributions of each variable to each retained PC (one sheet
#'   per environmental group), and overall variable contributions;
#'   \item `ENM_PCA_loadings.pdf` and/or `.jpg`: heat map of the loadings;
#'   \item `ENM_response_heatmap.pdf` and/or `.jpg`: heat map of the response
#'   of each taxon (columns) to each PC (rows); colour is the direction of the
#'   effect and the number in each cell is the weighted importance;
#'   \item `ENM_response.xlsx`: importance and direction per taxon and PC
#'   (ensemble summary) and per algorithm;
#'   \item `ENM_summary.xlsx`: one row per modelled taxon.
#' }
#'
#' For each successfully modelled taxon:
#'
#' \itemize{
#'   \item `ENM_map_<taxon>.pdf` and/or `.jpg`: suitability map;
#'   \item `ENM_suitability_<taxon>.tif`: suitability raster (GeoTIFF), for
#'   use in downstream niche-overlap analyses;
#'   \item `ENM_importance_<taxon>.pdf` and/or `.jpg`: PC importance plot
#'   (weighted across algorithms);
#'   \item `ENM_<taxon>.xlsx`: ensemble performance, PC importance, and
#'   importance, direction and weight per algorithm.
#' }
#'
#' Characters other than letters, digits, `.`, `_` and `-` in taxon names are
#' replaced by `_` in file names.
#'
#' @param geodata Data frame returned by [geo_matrix_setting()], carrying the
#' `"clim_stack"` attribute and, optionally, the `"soil_stack"` attribute.
#'
#' @param buffer_km Numeric. Width, in kilometres, of the buffer used to
#' build each taxon's calibration area and to expand the study region.
#' Default is `100`.
#'
#' @param pa_ratio Numeric. Number of pseudo-absences sampled per presence.
#' Default is `2`.
#'
#' @param folds Integer. Number of cross-validation folds. Default is `5`.
#'
#' @param min_occ Integer. Minimum number of occurrence records required to
#' model a taxon. Default is `10`. Note that `folds` also needs to be
#' satisfiable by the number of records.
#'
#' @param importance_perm Integer. Number of permutations used to estimate
#' predictor importance. Default is `10`.
#'
#' @param pca_var Numeric between 0 and 1. Cumulative proportion of variance
#' that the retained PC axes must explain, separately for the climatic and the
#' edaphic variables. Default is `0.95`.
#'
#' @param seed Integer or `NULL`. Random seed set at the start of each
#' taxon's model (pseudo-absence sampling, cross-validation partitions,
#' algorithm fitting and permutation importance), so results for a taxon do
#' not depend on the other taxa in `geodata`. Default is `123`. If `NULL`,
#' the random state is left untouched. The PCA sampling uses the same seed
#' (when not `NULL`) so the axes are reproducible.
#'
#' @param show_country_states Character string with a country name (e.g.
#' `"brazil"`) whose sub-national borders are drawn on the maps, passed to
#' `rnaturalearth::ne_states()` (requires the \pkg{rnaturalearthhires}
#' package). If `NULL` (default), no sub-national borders are drawn.
#'
#' @param inset Logical. If `TRUE` (default), a small locator map is added to
#' each suitability map, with a red rectangle marking the study region.
#'
#' @param save Logical. If `TRUE` (default), maps, rasters, plots and tables
#' are written to disk. If `FALSE`, nothing is saved and results are only
#' returned.
#'
#' @param file_formats Character vector specifying which image formats to
#' save. One or more of `"pdf"` and `"jpg"`. Default is
#' `c("pdf", "jpg")`. Ignored when `save = FALSE`.
#'
#' @param verbose Logical. If `TRUE` (default), prints progress messages,
#' including the PCA summary, taxa modelled, algorithms fitted and
#' ensemble performance.
#'
#' @return
#' Invisibly, a named list with the elements:
#' \describe{
#'   \item{`summary`}{A data frame with one row per modelled taxon:
#'   `taxon`, `n_occ` (records used), `n_algos` (algorithms in the ensemble),
#'   `algos` (algorithm names separated by `"|"`), `env_source`
#'   (`"clim"` or `"clim_edaphic"`) and `sorensen` (ensemble Sorensen index).
#'   `NULL` if no taxon could be modelled.}
#'   \item{`suitability`}{A named list of [terra::SpatRaster] objects with
#'   the predicted habitat suitability (0-1) of each modelled taxon.}
#'   \item{`maps`}{A named list of suitability maps ([ggplot2::ggplot()] or
#'   \pkg{cowplot} objects), one per modelled taxon.}
#'   \item{`predictors`}{Character vector with the names of the PC axes used
#'   as predictors.}
#'   \item{`pca`}{A named list (`clim` and, if present, `soil`). Each element
#'   has `model` (the [stats::prcomp()] object), `variance` (standard
#'   deviation, proportion and cumulative proportion of variance per axis,
#'   and whether the axis was retained), `loadings` (variables x retained PCs),
#'   `contribution` (percentage contribution of each variable to each retained
#'   PC), `overall` (variance-weighted contribution of each variable to all
#'   retained PCs) and `dropped` (variables removed for having no variation).}
#'   \item{`response`}{A data frame with one row per taxon and PC: `taxon`,
#'   `predictor`, `importance` (weighted permutation importance, drop in the
#'   Sorensen index) and `direction` (weighted Spearman correlation between
#'   the PC and the predicted suitability, from partial dependence curves).
#'   `NULL` if no importance could be computed.}
#'   \item{`response_algorithm`}{The same as `response`, but per algorithm,
#'   with the columns `taxon`, `predictor`, `importance`, `direction`,
#'   `algorithm` and `weight` (Sorensen-based weight of the algorithm within
#'   the taxon, summing to 1).}
#'   \item{`response_heatmap`}{A [ggplot2::ggplot()] heat map of `response`
#'   (PCs x taxa), or `NULL`.}
#'   \item{`output_dir`}{Path of the folder where files were saved, or `NULL`
#'   if `save = FALSE`.}
#' }
#'
#' @references
#' Araújo, M. B. & New, M. (2007). Ensemble forecasting of species
#' distributions. *Trends in Ecology & Evolution* 22: 42-47.
#' \doi{10.1016/j.tree.2006.09.010}
#'
#' Velazco, S. J. E., Rose, M. B., Andrade, A. F. A., Minoli, I. & Franklin,
#' J. (2022). flexsdm: an R package for supporting a comprehensive and
#' flexible species distribution modelling workflow. *Methods in Ecology and
#' Evolution* 13: 1661-1669. \doi{10.1111/2041-210X.13874}
#'
#' @seealso
#' [geo_matrix_setting()], [geo_bioclim_maps()]
#'
#' @examples
#' \dontrun{
#' geo <- geo_matrix_setting(
#'   xlsx_path = "occurrence_data.xlsx",
#'   taxon_col = "species",
#'   edaphic = TRUE
#' )
#'
#' # Default run: PCA of climate and soil, axes up to 95% of the variance
#' enm <- geo_enm(geo)
#'
#' # Custom settings, with state borders
#' enm <- geo_enm(
#'   geo,
#'   buffer_km = 100,
#'   pa_ratio = 2,
#'   folds = 5,
#'   min_occ = 10,
#'   importance_perm = 10,
#'   pca_var = 0.95,
#'   show_country_states = "brazil"
#' )
#'
#' # Summary table and a suitability raster
#' enm$summary
#' terra::plot(enm$suitability[["Species A"]])
#'
#' # Which variables contribute to each PC?
#' enm$pca$clim$contribution
#' enm$pca$soil$overall
#'
#' # Which PCs matter for each taxon, and in which direction?
#' enm$response
#' enm$response_heatmap
#'
#' # Same, per algorithm (do the algorithms agree?)
#' enm$response_algorithm
#'
#' # Climate-only models, without saving files
#' geo_clim <- geo_matrix_setting("occurrence_data.xlsx",
#'                                taxon_col = "species", edaphic = FALSE)
#' enm <- geo_enm(geo_clim, save = FALSE)
#'
#' # Save PDF maps only
#' enm <- geo_enm(geo, file_formats = "pdf")
#' }
#'
#' @importFrom ggplot2 ggplot aes geom_raster geom_sf geom_point geom_col
#' @importFrom ggplot2 geom_tile geom_text facet_grid scale_fill_gradient2
#' @importFrom ggplot2 coord_sf coord_flip labs theme theme_bw theme_void
#' @importFrom ggplot2 element_blank element_rect element_text
#' @importFrom ggplot2 scale_fill_viridis_c
#' @importFrom cowplot ggdraw draw_plot save_plot plot_grid
#' @importFrom terra terraOptions spatSample nlyr ext crop mask extract
#' @importFrom terra resample compareGeom writeRaster rast
#' @importFrom sf st_sfc st_polygon
#' @importFrom openxlsx write.xlsx
#' @importFrom rlang .data
#' @importFrom stats complete.cases na.omit aggregate as.formula sd prcomp
#' @importFrom stats quantile cor weighted.mean predict
#'
#' @export

geo_enm <- function(geodata,
                    buffer_km = 100,
                    pa_ratio = 2,
                    folds = 5,
                    min_occ = 10,
                    importance_perm = 10,
                    pca_var = 0.95,
                    seed = 123,
                    show_country_states = NULL,
                    inset = TRUE,
                    save = TRUE,
                    file_formats = c("pdf", "jpg"),
                    verbose = TRUE) {

# ---- Validate input ---------------------------------------------------------

if (!is.data.frame(geodata)) {
stop("`geodata` must be the data frame returned by `geo_matrix_setting()`.")
}

if (!all(c("taxon", "decimalLatitude", "decimalLongitude") %in% names(geodata))) {
stop("`geodata` must contain `taxon`, `decimalLatitude` and `decimalLongitude` columns.")
}

clim_stack <- attr(geodata, "clim_stack")
soil_stack <- attr(geodata, "soil_stack")

if (is.null(clim_stack) || !inherits(clim_stack, "SpatRaster")) {
stop(
  "`geodata` has no valid \"clim_stack\" attribute. ",
  "Build it with `geo_matrix_setting()`."
)
}

if (!is.numeric(buffer_km) || length(buffer_km) != 1L || buffer_km <= 0) {
stop("`buffer_km` must be a single positive number.")
}

if (!is.numeric(pa_ratio) || length(pa_ratio) != 1L || pa_ratio <= 0) {
stop("`pa_ratio` must be a single positive number.")
}

if (!is.numeric(folds) || length(folds) != 1L || folds < 2) {
stop("`folds` must be a single integer of at least 2.")
}

if (!is.numeric(min_occ) || length(min_occ) != 1L || min_occ < 2) {
stop("`min_occ` must be a single integer of at least 2.")
}

if (!is.numeric(importance_perm) || length(importance_perm) != 1L || importance_perm < 1) {
stop("`importance_perm` must be a single positive integer.")
}

if (!is.numeric(pca_var) || length(pca_var) != 1L || pca_var <= 0 || pca_var > 1) {
stop("`pca_var` must be a single number in (0, 1].")
}

if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L)) {
stop("`seed` must be NULL or a single number.")
}

if (!is.null(show_country_states) &&
  (!is.character(show_country_states) || length(show_country_states) != 1L)) {
stop("`show_country_states` must be a single country name or NULL.")
}

if (!is.logical(inset) || length(inset) != 1L) {
stop("`inset` must be TRUE or FALSE.")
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

# ---- Internal settings (not user arguments) -----------------------------------

base_dir <- "Figs_ENM"   # parent folder for saved outputs
n_sample <- 5000         # cells sampled to fit each PCA

if (verbose) message("Running Ensemble Species Distribution Models...")

# Lower memory usage to avoid allocation failures during prediction;
# the previous setting is restored on exit
old_opts <- tryCatch(terra::terraOptions(print = FALSE), error = function(e) NULL)
terra::terraOptions(memfrac = 0.2)
on.exit(
if (is.list(old_opts) && !is.null(old_opts$memfrac)) {
  terra::terraOptions(memfrac = old_opts$memfrac)
},
add = TRUE
)

.check_suggested("flexsdm", "geo_enm")
if (inset || !is.null(show_country_states)) {
  .check_suggested(c("rnaturalearth", "rnaturalearthdata"), "geo_enm")
}

# ---- Output folder -------------------------------------------------------------

output_dir <- NULL

if (save) {
output_dir <- file.path(base_dir, format(Sys.time(), "%d%b%Y"))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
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

# ---- Environmental stack (climate + edaphic if available) -------------------------

use_soil <- !is.null(soil_stack) && inherits(soil_stack, "SpatRaster")
env_source <- if (use_soil) "clim_edaphic" else "clim"

n_clim <- terra::nlyr(clim_stack)

if (use_soil) {
if (!terra::compareGeom(soil_stack, clim_stack, stopOnError = FALSE)) {
  soil_stack <- terra::resample(soil_stack, clim_stack, method = "bilinear")
}
env_stack_full <- c(clim_stack, soil_stack)
} else {
env_stack_full <- clim_stack
}

# ---- Crop to the study region (automatic) -----------------------------------------

margin_deg <- (buffer_km / 111) + 2   # ~111 km per degree + 2 degrees safety margin

lon_rng <- range(geodata$decimalLongitude, na.rm = TRUE)
lat_rng <- range(geodata$decimalLatitude,  na.rm = TRUE)

study_bbox <- c(
xmin = max(lon_rng[1] - margin_deg, -180),
xmax = min(lon_rng[2] + margin_deg,  180),
ymin = max(lat_rng[1] - margin_deg,  -90),
ymax = min(lat_rng[2] + margin_deg,   90)
)

study_extent <- terra::ext(
study_bbox[["xmin"]], study_bbox[["xmax"]],
study_bbox[["ymin"]], study_bbox[["ymax"]]
)

env_stack_full <- terra::crop(env_stack_full, study_extent)

if (verbose) {
message("  Study extent (margin = ", round(margin_deg, 1), " deg): ",
        paste(round(study_bbox, 2), collapse = ", "))
}

# ---- PCA of climatic and edaphic variables (separately) ---------------------------

env_groups <- list(clim = env_stack_full[[seq_len(n_clim)]])

if (use_soil) {
env_groups$soil <- env_stack_full[[(n_clim + 1):terra::nlyr(env_stack_full)]]
}

pca_res <- lapply(names(env_groups), function(g) {
.enm_pca_group(
  stack = env_groups[[g]],
  label = g,
  n_sample = n_sample,
  var_threshold = pca_var,
  seed = seed
)
})
names(pca_res) <- names(env_groups)

pred_stack <- terra::rast(unname(lapply(pca_res, function(x) x$pcs)))

if (terra::nlyr(pred_stack) < 2) {
stop("Fewer than 2 PCA axes were retained; lower `pca_var` is not an option. ",
     "Check the environmental stacks.")
}

if (verbose) {
for (g in names(pca_res)) {
  v <- pca_res[[g]]$variance
  message("  PCA [", g, "]: ", nrow(pca_res[[g]]$loadings), " variables -> ",
          sum(v$retained), " axes (",
          round(100 * v$cum_prop[sum(v$retained)], 1), "% of the variance)")
  if (length(pca_res[[g]]$dropped) > 0) {
    message("    Dropped (no variation): ",
            paste(pca_res[[g]]$dropped, collapse = ", "))
  }
}
message("  Environmental source: ", env_source)
message("  Predictors (", terra::nlyr(pred_stack), "): ",
        paste(names(pred_stack), collapse = ", "))
}

rm(env_stack_full, env_groups)
gc(verbose = FALSE)

# ---- Save PCA tables and loadings figure --------------------------------------------

if (save) {

sheets <- list(
  variance = do.call(rbind, lapply(pca_res, function(x) x$variance))
)

for (g in names(pca_res)) {
  ld <- pca_res[[g]]$loadings
  ct <- pca_res[[g]]$contribution
  sheets[[paste0("loadings_", g)]] <-
    cbind(variable = rownames(ld), as.data.frame(ld), row.names = NULL)
  sheets[[paste0("contribution_", g)]] <-
    cbind(variable = rownames(ct), as.data.frame(round(ct, 2)), row.names = NULL)
}

sheets$variable_overall <- do.call(rbind, lapply(pca_res, function(x) x$overall))

openxlsx::write.xlsx(sheets, file.path(output_dir, "ENM_PCA.xlsx"))

# Long table of loadings (group, variable, PC, loading) for the heat maps
load_long <- do.call(rbind, lapply(names(pca_res), function(g) {
  ld <- pca_res[[g]]$loadings
  data.frame(
    group    = g,
    variable = rep(rownames(ld), times = ncol(ld)),
    pc       = rep(colnames(ld), each = nrow(ld)),
    loading  = as.vector(ld),
    stringsAsFactors = FALSE
  )
}))

# One heat map per environmental group (each with its own axes, so there are
# no empty cells), stacked with aligned panels
group_labels <- c(clim = "Climate", soil = "Soil")
n_vars <- vapply(pca_res, function(x) nrow(x$loadings), integer(1))

load_plots <- lapply(names(pca_res), function(g) {

  d <- load_long[load_long$group == g, ]
  d$pc <- factor(d$pc, levels = unique(d$pc))
  d$variable <- factor(d$variable, levels = rev(unique(d$variable)))

  ggplot2::ggplot(
    d,
    ggplot2::aes(x = .data$pc, y = .data$variable, fill = .data$loading)
  ) +
    ggplot2::geom_tile(colour = "white") +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", .data$loading)),
                       size = 2.6) +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b",
                                  midpoint = 0, limits = c(-1, 1),
                                  name = "Loading") +
    ggplot2::labs(x = NULL, y = NULL,
                  title = paste0("PCA loadings \u2014 ", group_labels[[g]])) +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
})

p_load <- cowplot::plot_grid(
  plotlist = load_plots, ncol = 1,
  align = "v", axis = "lr",
  rel_heights = n_vars + 3     # panel height proportional to number of variables
)

save_outputs(
  "ENM_PCA_loadings", p_load,
  base_height = max(5, 0.28 * length(unique(load_long$variable)) + 2),
  base_aspect_ratio = 1.2
)
}

# ---- Reusable locator inset (same for every taxon) --------------------------------

p_inset <- NULL

if (inset) {

inset_lim <- .enm_inset_limits(study_bbox)

world_sf <- rnaturalearth::ne_countries(scale = "small", returnclass = "sf")

bbox_ring <- matrix(
  c(study_bbox[["xmin"]], study_bbox[["ymin"]],
    study_bbox[["xmax"]], study_bbox[["ymin"]],
    study_bbox[["xmax"]], study_bbox[["ymax"]],
    study_bbox[["xmin"]], study_bbox[["ymax"]],
    study_bbox[["xmin"]], study_bbox[["ymin"]]),   # close ring
  ncol = 2, byrow = TRUE
)

bbox_poly <- sf::st_sfc(sf::st_polygon(list(bbox_ring)), crs = 4326)

p_inset <- ggplot2::ggplot() +
  ggplot2::geom_sf(data = world_sf, fill = "grey85", colour = "grey60",
                   linewidth = 0.15) +
  ggplot2::geom_sf(data = bbox_poly, fill = NA, colour = "red",
                   linewidth = 0.9) +
  ggplot2::coord_sf(
    xlim = c(inset_lim[["xmin"]], inset_lim[["xmax"]]),
    ylim = c(inset_lim[["ymin"]], inset_lim[["ymax"]]),
    expand = FALSE
  ) +
  ggplot2::theme_void() +
  ggplot2::theme(
    panel.background = ggplot2::element_rect(fill = "white", colour = "grey40",
                                             linewidth = 0.4)
  )
}

# ---- Sub-national borders (downloaded once) ------------------------------------------

borders <- if (!is.null(show_country_states)) {
rnaturalearth::ne_states(country = show_country_states, returnclass = "sf")
} else {
NULL
}

# ---- Taxa to model (all taxa present in geodata) -------------------------------------

run_taxa <- sort(unique(stats::na.omit(geodata$taxon)))
run_taxa <- run_taxa[nzchar(trimws(run_taxa))]

if (length(run_taxa) == 0) {
stop("No valid taxa found in geodata$taxon.")
}

if (verbose) {
message("  Taxa to model: ", paste(run_taxa, collapse = ", "))
}

# ---- Helper: run ENM for one taxon ------------------------------------------------------

run_enm_taxon <- function(taxon_name) {

if (verbose) message("\n  --- Taxon: ", taxon_name, " ---")

if (!is.null(seed)) set.seed(seed)

file_stub <- gsub("[^[:alnum:]._-]+", "_", taxon_name)

occ <- geodata[geodata$taxon == taxon_name, ]
occ <- occ[stats::complete.cases(occ[, c("decimalLongitude", "decimalLatitude")]), ]

if (nrow(occ) < min_occ) {
  warning("Skipping '", taxon_name, "': fewer than ", min_occ,
          " occurrence records (n = ", nrow(occ), ").")
  return(NULL)
}

occ_pts <- data.frame(
  id = seq_len(nrow(occ)),
  x = occ$decimalLongitude,
  y = occ$decimalLatitude,
  pr_ab = 1
)

# -- Calibration area
ca <- .safe_run(
  flexsdm::calib_area(
    data = occ_pts,
    x = "x", y = "y",
    method = c("bmcp", width = buffer_km * 1000),
    crs = "EPSG:4326"
  ),
  paste0("Calibration area failed for '", taxon_name, "'")
)

if (is.null(ca)) return(NULL)

pred_stack_ca <- terra::crop(pred_stack, ca)
pred_stack_ca <- terra::mask(pred_stack_ca, ca)

# -- Pseudo-absences
pa <- .safe_run(
  flexsdm::sample_pseudoabs(
    data = occ_pts,
    x = "x", y = "y",
    n = nrow(occ_pts) * pa_ratio,
    method = c("env_const", env = pred_stack_ca),
    rlayer = pred_stack_ca[[1]],
    calibarea = ca
  ),
  paste0("Pseudo-absence sampling failed for '", taxon_name, "'")
)

if (is.null(pa)) return(NULL)
pa$pr_ab <- 0

# -- Modelling data
full_data <- .bind_rows_fill(occ_pts, pa)

env_vals  <- terra::extract(pred_stack, full_data[, c("x", "y")])[, -1, drop = FALSE]
full_data <- cbind(full_data, env_vals)
full_data <- full_data[stats::complete.cases(full_data[, names(env_vals)]), ]

if (sum(full_data$pr_ab == 1) < min_occ) {
  warning("Skipping '", taxon_name, "': fewer than ", min_occ,
          " presences remain after extracting predictor values.")
  return(NULL)
}

# Folds cannot exceed the number of presences, or some partitions would
# contain no presences and the models could not be evaluated
n_pres  <- sum(full_data$pr_ab == 1)
folds_t <- min(folds, n_pres)

if (folds_t < 2) {
  warning("Skipping '", taxon_name, "': too few presences (n = ", n_pres,
          ") for cross-validation.")
  return(NULL)
}

if (verbose && folds_t < folds) {
  message("  Folds reduced from ", folds, " to ", folds_t,
          " (only ", n_pres, " presences)")
}

full_data <- .safe_run(
  flexsdm::part_random(
    data   = full_data,
    pr_ab  = "pr_ab",
    method = c(method = "kfold", folds = folds_t)
  ),
  paste0("Data partitioning failed for '", taxon_name, "' (too few records for ",
         folds_t, " folds?)")
)

if (is.null(full_data)) return(NULL)

preds <- names(env_vals)

# -- Algorithms
# A GAM with k = 3 needs 1 + 2 coefficients per predictor; skip it when the
# training rows of a fold cannot support that
gam_ok <- nrow(full_data) * (1 - 1 / folds_t) > (1 + 2 * length(preds))

if (!gam_ok && verbose) {
  message("  GAM skipped: too few records for ", length(preds), " predictors")
}

fits <- list(
  glm = .try_fit(
    flexsdm::fit_glm(data = full_data, response = "pr_ab",
                     predictors = preds, partition = ".part",
                     thr = "max_sens_spec", poly = 1),
    "glm"
  ),
  gam = if (gam_ok) .try_fit(
    flexsdm::fit_gam(data = full_data, response = "pr_ab",
                     predictors = preds, partition = ".part",
                     thr = "max_sens_spec", k = 3),
    "gam"
  ) else NULL,
  gbm = .try_fit(
    flexsdm::tune_gbm(data = full_data, response = "pr_ab",
                      predictors = preds, partition = ".part",
                      thr = "max_sens_spec", metric = "SORENSEN",
                      grid = expand.grid(n.trees = c(50, 100, 250, 500),
                                         shrinkage = c(0.1, 0.5, 1),
                                         n.minobsinnode = c(1, 3, 5, 7, 9))),
    "gbm"
  ),
  net = .try_fit(
    flexsdm::tune_net(data = full_data, response = "pr_ab",
                      predictors = preds, partition = ".part",
                      thr = "max_sens_spec", metric = "SORENSEN",
                      grid = expand.grid(size = c(2, 4, 6, 8, 10),
                                         decay = c(0.001, 0.05, 0.1, 0.5, 1, 3))),
    "net"
  ),
  raf = .try_fit(
    flexsdm::tune_raf(data = full_data, response = "pr_ab",
                      predictors = preds, partition = ".part",
                      thr = "max_sens_spec", metric = "SORENSEN",
                      grid = expand.grid(mtry = c(1, 3, 5))),
    "raf"
  )
)

failed <- names(fits)[vapply(fits, is.null, logical(1))]
fits <- Filter(Negate(is.null), fits)

if (length(fits) < 2) {
  warning("Fewer than 2 algorithms converged for '", taxon_name, "'. Skipping ensemble.")
  return(NULL)
}

if (verbose) {
  message("  Algorithms fitted: ", paste(names(fits), collapse = ", "))
  if (length(failed) > 0) {
    message("  Algorithms that failed: ", paste(failed, collapse = ", "))
  }
}

# -- Ensemble
# NOTE: check ?flexsdm::fit_ensemble for the `ens_method` argument. If the
# default is a simple mean, the ensemble is not weighted by performance and
# the weights used below for the importance/direction summary
# (.algo_weights()) will not match the ensemble that produced the map.
ens <- .safe_run(
  flexsdm::fit_ensemble(
    models    = fits,
    thr       = "max_sens_spec",
    thr_model = "max_sens_spec",
    metric    = "SORENSEN"
  ),
  paste0("Ensemble fitting failed for '", taxon_name, "'")
)

if (is.null(ens)) return(NULL)

sorensen_col <- grep("sorensen", names(ens$performance),
                     ignore.case = TRUE, value = TRUE)[1]

if (is.na(sorensen_col)) {
  warning("No SORENSEN-like column found in ens$performance for '", taxon_name,
          "'. Columns available: ", paste(names(ens$performance), collapse = ", "))
  sorensen_val <- NA_real_
} else {
  sorensen_val <- ens$performance[[sorensen_col]][1]
}

if (verbose) message("  Ensemble Sorensen : ", round(sorensen_val, 3))

gc(verbose = FALSE)

# -- Prediction
suit_map <- .safe_run(
  flexsdm::sdm_predict(models = ens, pred = pred_stack, con_thr = FALSE)[[1]],
  paste0("Prediction failed for '", taxon_name, "'")
)

if (is.null(suit_map)) return(NULL)

suit_df <- as.data.frame(suit_map, xy = TRUE, na.rm = TRUE)
names(suit_df)[3] <- "suitability"

# -- Suitability map
p_map <- ggplot2::ggplot() +
  ggplot2::geom_raster(
    data = suit_df,
    ggplot2::aes(x = .data$x, y = .data$y, fill = .data$suitability)
  )

if (!is.null(borders)) {
  p_map <- p_map +
    ggplot2::geom_sf(data = borders, fill = NA, colour = "white",
                     linewidth = 0.3, inherit.aes = FALSE)
}

p_map <- p_map +
  ggplot2::geom_point(
    data = occ,
    ggplot2::aes(x = .data$decimalLongitude, y = .data$decimalLatitude),
    shape = 21, size = 1.5, fill = "white", color = "black", stroke = 0.3
  ) +
  ggplot2::scale_fill_viridis_c(option = "turbo", limits = c(0, 1),
                                name = "Habitat\nsuitability") +
  ggplot2::coord_sf(xlim = range(suit_df$x), ylim = range(suit_df$y)) +
  ggplot2::labs(
    title = paste0("ENM \u2014 ", taxon_name, " (", env_source, ")"),
    x = "Longitude", y = "Latitude"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(panel.grid = ggplot2::element_blank())

if (!is.null(p_inset)) {
  p_map <- cowplot::ggdraw(p_map) +
    cowplot::draw_plot(p_inset, x = 0.68, y = 0.02, width = 0.28, height = 0.28)
}

if (save) {
  save_outputs(
    paste0("ENM_map_", file_stub), p_map,
    base_height = 7, base_aspect_ratio = 1.1
  )

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  .safe_run(
    terra::writeRaster(
      suit_map,
      file.path(output_dir, paste0("ENM_suitability_", file_stub, ".tif")),
      overwrite = TRUE
    ),
    paste0("Saving suitability raster failed for '", taxon_name, "'")
  )
}

# -- Predictor (PC) importance and direction, per algorithm
w_algo <- .algo_weights(fits)   # Sorensen weights (sum to 1)

resp_algo <- do.call(rbind, lapply(names(fits), function(a) {

  imp <- .compute_variable_importance(fits[a], full_data, preds, importance_perm)

  if (is.null(imp) || !all(c("predictors", "SORENSEN") %in% names(imp))) {
    return(NULL)
  }

  imp <- stats::aggregate(imp["SORENSEN"], by = list(predictor = imp$predictors),
                          FUN = mean, na.rm = TRUE)
  names(imp)[2] <- "importance"
  imp$importance <- pmax(imp$importance, 0)   # permutation noise below 0 = no importance

  imp$direction <- vapply(imp$predictor, function(p) {
    .pdp_direction(fits[[a]], a, full_data, preds, p)
  }, numeric(1))

  imp$algorithm <- a
  imp$weight    <- unname(w_algo[a])
  imp$taxon     <- taxon_name
  imp[, c("taxon", "predictor", "importance", "direction", "algorithm", "weight")]
}))

# Ensemble-level summary: weighted mean across algorithms
resp_taxon <- NULL

if (!is.null(resp_algo) && nrow(resp_algo) > 0) {
  resp_taxon <- do.call(rbind, lapply(split(resp_algo, resp_algo$predictor), function(d) {
    data.frame(
      taxon      = taxon_name,
      predictor  = d$predictor[1],
      importance = .wmean(d$importance, d$weight),
      direction  = .wmean(d$direction,  d$weight),
      stringsAsFactors = FALSE
    )
  }))
  rownames(resp_taxon) <- NULL
}

importance_df <- NULL

if (!is.null(resp_taxon)) {

  importance_df <- resp_taxon[order(resp_taxon$importance, decreasing = TRUE),
                              c("predictor", "importance", "taxon")]
  importance_df$predictor <- factor(importance_df$predictor,
                                    levels = rev(importance_df$predictor))

  p_imp <- ggplot2::ggplot(
    importance_df,
    ggplot2::aes(x = .data$predictor, y = .data$importance)
  ) +
    ggplot2::geom_col(fill = "#2166ac") +
    ggplot2::coord_flip() +
    ggplot2::labs(
      x = NULL, y = "Weighted permutation importance (Sorensen)",
      title = paste0("PC importance \u2014 ", taxon_name)
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())

  if (save) {
    save_outputs(
      paste0("ENM_importance_", file_stub), p_imp,
      base_height = max(4, nrow(importance_df) * 0.3), base_aspect_ratio = 1.5
    )
  }
} else {
  warning("Permutation importance could not be computed for '", taxon_name, "'.")
}

if (save) {
  openxlsx::write.xlsx(
    list(
      ensemble_performance  = ens$performance,
      predictor_importance  = if (!is.null(importance_df)) importance_df else data.frame(),
      response_by_algorithm = if (!is.null(resp_algo)) resp_algo else data.frame()
    ),
    file.path(output_dir, paste0("ENM_", file_stub, ".xlsx"))
  )
}

result <- data.frame(
  taxon = taxon_name,
  n_occ = nrow(occ),
  n_algos = length(fits),
  algos = paste(names(fits), collapse = "|"),
  env_source = env_source,
  sorensen = round(sorensen_val, 4)
)

rm(fits, ens, full_data, env_vals, importance_df)
gc(verbose = FALSE)

list(row = result, suit_map = suit_map, map = p_map,
     resp = resp_taxon, resp_algo = resp_algo)
}

# ---- Run all taxa -------------------------------------------------------------------------

all_results <- Filter(Negate(is.null), lapply(run_taxa, run_enm_taxon))

resp_df <- NULL
resp_algo_df <- NULL
p_resp <- NULL

if (length(all_results) == 0) {
warning("No taxon could be modelled.")
summary_df <- NULL
suitability <- list()
maps <- list()
} else {
summary_df  <- do.call(rbind, lapply(all_results, `[[`, "row"))
suitability <- stats::setNames(lapply(all_results, `[[`, "suit_map"), summary_df$taxon)
maps <- stats::setNames(lapply(all_results, `[[`, "map"),      summary_df$taxon)

resp_df      <- do.call(rbind, lapply(all_results, `[[`, "resp"))
resp_algo_df <- do.call(rbind, lapply(all_results, `[[`, "resp_algo"))

# Response heat map: PCs x taxa (colour = direction, number = importance)
if (!is.null(resp_df) && nrow(resp_df) > 0) {

  p_resp <- .enm_response_heatmap(resp_df, predictors = names(pred_stack))

  if (save) {
    n_tax <- length(unique(resp_df$taxon))

    save_outputs(
      "ENM_response_heatmap", p_resp,
      base_height = max(4, 0.35 * terra::nlyr(pred_stack) + 2),
      base_aspect_ratio = max(1, 0.25 * n_tax + 0.6)
    )

    openxlsx::write.xlsx(
      list(response_ensemble = resp_df, response_by_algorithm = resp_algo_df),
      file.path(output_dir, "ENM_response.xlsx")
    )
  }
}

if (save) {
  openxlsx::write.xlsx(summary_df, file.path(output_dir, "ENM_summary.xlsx"))
}
}

if (verbose) {
if (save) {
  message("\nDone. Outputs saved in: ", output_dir)
  message("Suitability rasters (ENM_suitability_*.tif) can be reused in niche-overlap analyses.")
  message("PCA loadings and contributions: ENM_PCA.xlsx")
  message("Response of each taxon to the PCs: ENM_response.xlsx, ENM_response_heatmap")
} else {
  message("\nDone. Outputs were not saved (`save = FALSE`).")
}
}

pca_out <- lapply(pca_res, function(x) x[setdiff(names(x), "pcs")])

invisible(list(
summary = summary_df,
suitability = suitability,
maps = maps,
predictors = names(pred_stack),
pca = pca_out,
response = resp_df,
response_algorithm = resp_algo_df,
response_heatmap = p_resp,
output_dir = output_dir
))
}

#' PCA of one group of environmental layers, projected onto the raster
#'
#' @description
#' Internal helper. Fits a PCA (standardised variables) on a random sample of
#' cells of `stack`, keeps the first axes that cumulatively explain at least
#' `var_threshold` of the variance, and projects them onto the whole raster.
#' Also returns variance explained, loadings, percentage contributions of each
#' variable to each retained axis, and a variance-weighted overall contribution.
#'
#' @param stack [terra::SpatRaster] with the layers of one group.
#' @param label Character. Group label (`"clim"` or `"soil"`), used to name
#' the axes (`<label>_PC1`, ...).
#' @param n_sample Integer. Number of cells sampled to fit the PCA.
#' @param var_threshold Numeric. Cumulative variance to be reached.
#' @param seed Integer or `NULL`. Random seed for the cell sample.
#'
#' @return A list with `pcs` (SpatRaster of retained axes), `model`
#' ([stats::prcomp()]), `variance`, `loadings`, `contribution`, `overall` and
#' `dropped`.
#'
#' @keywords internal
#'
#' @noRd
.enm_pca_group <- function(stack, label, n_sample, var_threshold, seed = NULL) {

if (!is.null(seed)) set.seed(seed)

vals <- terra::spatSample(stack, n_sample, na.rm = TRUE)
vals <- vals[stats::complete.cases(vals), , drop = FALSE]

if (nrow(vals) < 10) {
  stop("Too few valid cells (", nrow(vals), ") to fit the PCA of the '",
       label, "' variables within the study region.")
}

# Variables with no variation cannot be standardised
sds <- vapply(vals, stats::sd, numeric(1))
dropped <- names(sds)[is.na(sds) | sds == 0]
keep_vars <- setdiff(names(vals), dropped)

if (length(keep_vars) < 1) {
  stop("No variable with variation in the '", label, "' group.")
}

vals <- vals[, keep_vars, drop = FALSE]

pc <- stats::prcomp(vals, center = TRUE, scale. = TRUE)

prop <- pc$sdev^2 / sum(pc$sdev^2)
cum_prop <- cumsum(prop)

n_keep <- which(cum_prop >= var_threshold - 1e-8)[1]
if (is.na(n_keep)) n_keep <- length(prop)

pc_names <- paste0(label, "_PC", seq_along(prop))

variance_df <- data.frame(
  group = label,
  pc = pc_names,
  sdev = round(pc$sdev, 4),
  prop_var = round(prop, 4),
  cum_prop = round(cum_prop, 4),
  retained = seq_along(prop) <= n_keep,
  stringsAsFactors = FALSE
)

loadings <- pc$rotation[, seq_len(n_keep), drop = FALSE]
colnames(loadings) <- pc_names[seq_len(n_keep)]

# Percentage contribution of each variable to each PC (columns sum to 100)
contribution <- 100 * loadings^2

# Overall contribution to the retained axes, weighted by variance explained
w <- prop[seq_len(n_keep)]
overall <- data.frame(
  group = label,
  variable = rownames(contribution),
  overall_contribution_pct = round(as.vector(contribution %*% w) / sum(w), 2),
  main_pc = colnames(contribution)[apply(contribution, 1, which.max)],
  stringsAsFactors = FALSE
)
overall <- overall[order(overall$overall_contribution_pct, decreasing = TRUE), ]
rownames(overall) <- NULL

# Project the retained axes onto the whole raster, layer by layer:
# PC_k = sum_j ((x_j - mean_j) / sd_j) * loading_jk
scaled <- lapply(keep_vars, function(v) {
  (stack[[v]] - pc$center[[v]]) / pc$scale[[v]]
})

pcs <- lapply(seq_len(n_keep), function(k) {
  r <- Reduce(`+`, Map(function(layer, w_j) layer * w_j, scaled, loadings[, k]))
  names(r) <- pc_names[k]
  r
})

list(
  pcs = terra::rast(unname(pcs)),
  model = pc,
  variance = variance_df,
  loadings = loadings,
  contribution = contribution,
  overall = overall,
  dropped = dropped
)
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
.safe_run <- function(expr, fail_msg) {
  tryCatch(expr, error = function(e) {
    warning(fail_msg, ": ", conditionMessage(e), call. = FALSE)
    NULL
  })
}

#' Fit an algorithm silently
#'
#' @description
#' Internal helper. Evaluates a model-fitting expression and returns `NULL`
#' if it fails, so that a non-converging algorithm is simply left out of the
#' ensemble. The error message is printed so that the cause of a failure is
#' not hidden.
#'
#' @param expr Expression fitting a \pkg{flexsdm} model.
#' @param label Character. Algorithm name, used in the printed error message.
#'
#' @return The fitted model, or `NULL` on error.
#'
#' @keywords internal
#'
#' @noRd
.try_fit <- function(expr, label = "") {
  tryCatch(expr, error = function(e) {
    message("    fit error [", label, "]: ", conditionMessage(e))
    NULL
  })
}

#' Variable importance via flexsdm::sdm_varimp()
#'
#' @description
#' Internal helper computing permutation-based variable importance for the
#' fitted models passed in `fits` (one algorithm at a time when called from
#' `geo_enm()`). Returns `NULL` (with a warning) if the computation fails.
#'
#' @param fits List of fitted \pkg{flexsdm} models.
#' @param full_data Data frame with the response, predictors and partitions.
#' @param preds Character vector of predictor names.
#' @param n_sim Integer. Number of permutations.
#'
#' @return A data frame with importance values, or `NULL`.
#'
#' @keywords internal
#'
#' @noRd
.compute_variable_importance <- function(fits, full_data, preds, n_sim) {
vi <- tryCatch(flexsdm::sdm_varimp(models = unname(fits),
                                    data = full_data,
                                    response = "pr_ab",
                                    predictors = preds,
                                    thr = "max_sens_spec",
                                    n_sim = n_sim,
                                    n_cores = 1),
  error = function(e) {
    warning("sdm_varimp failed: ", conditionMessage(e), call. = FALSE)
    NULL
  }
)
if (is.null(vi) || NROW(vi) == 0) return(NULL)
as.data.frame(vi)
}

#' Sorensen-based weight of each algorithm
#'
#' @description
#' Internal helper. Reads the mean Sorensen index from the `performance` table
#' of each fitted model and rescales the values to sum to 1. Missing or
#' negative values get weight 0; if all weights are 0, they are set equal.
#'
#' @param fits Named list of fitted \pkg{flexsdm} models.
#'
#' @return A named numeric vector of weights summing to 1.
#'
#' @keywords internal
#'
#' @noRd
.algo_weights <- function(fits) {
  w <- vapply(fits, function(f) {
    perf <- f$performance
    col <- grep("^sorensen_mean$", names(perf), ignore.case = TRUE, value = TRUE)
    if (length(col) == 0) {
      col <- grep("sorensen", names(perf), ignore.case = TRUE, value = TRUE)
    }
    if (length(col) == 0) return(NA_real_)
    as.numeric(perf[[col[1]]][1])
  }, numeric(1))
  w[is.na(w) | w < 0] <- 0
  if (sum(w) == 0) w[] <- 1
  w / sum(w)
}

#' Weighted mean ignoring missing values
#'
#' @param x Numeric vector.
#' @param w Numeric vector of weights, same length as `x`.
#'
#' @return A single number; `NA` if all values are missing; the unweighted
#' mean if the weights sum to 0.
#'
#' @keywords internal
#'
#' @noRd
.wmean <- function(x, w) {
  ok <- !is.na(x) & !is.na(w)
  if (!any(ok)) return(NA_real_)
  if (sum(w[ok]) == 0) return(mean(x[ok]))
  stats::weighted.mean(x[ok], w[ok])
}

#' Predict suitability of one fitted algorithm on a data frame
#'
#' @description
#' Internal helper. Calls the `predict()` method that matches the model object
#' stored in `fit$model` for each algorithm and returns suitability (0-1).
#'
#' @param fit A model returned by a \pkg{flexsdm} `fit_*()` or `tune_*()`
#' function.
#' @param algo Character. One of `"glm"`, `"gam"`, `"gbm"`, `"net"`, `"raf"`.
#' @param newdata Data frame with the predictor columns.
#'
#' @return Numeric vector of predicted suitability.
#'
#' @keywords internal
#'
#' @noRd
.predict_algo <- function(fit, algo, newdata) {
  m <- fit$model
  p <- switch(
    algo,
    glm = stats::predict(m, newdata = newdata, type = "response"),
    gam = stats::predict(m, newdata = newdata, type = "response"),
    gbm = stats::predict(m, newdata = newdata, n.trees = m$n.trees, type = "response"),
    net = stats::predict(m, newdata = newdata, type = "raw"),
    raf = {
      pr <- stats::predict(m, newdata = newdata, type = "prob")
      pr[, ncol(pr)]
    },
    stop("unknown algorithm: ", algo)
  )
  as.numeric(p)
}

#' Direction of a predictor's effect from a partial dependence curve
#'
#' @description
#' Internal helper. Varies the predictor `focal` over a grid between its 5th
#' and 95th percentiles in the training data, holds the other predictors at
#' their mean, predicts suitability with the given algorithm and returns the
#' Spearman correlation between the grid values and the predictions. A flat
#' curve returns 0; a failure returns `NA` with a warning.
#'
#' @param fit A model returned by a \pkg{flexsdm} `fit_*()` or `tune_*()`
#' function.
#' @param algo Character. Algorithm name (see `.predict_algo()`).
#' @param data Data frame with the predictors used to fit the model.
#' @param preds Character vector of predictor names.
#' @param focal Character. Predictor to vary.
#' @param n_grid Integer. Number of grid points. Default is `25`.
#'
#' @return A single number in `[-1, 1]`, or `NA`.
#'
#' @keywords internal
#'
#' @noRd
.pdp_direction <- function(fit, algo, data, preds, focal, n_grid = 25) {
tryCatch({
  x <- data[[focal]]
  q <- unname(stats::quantile(x, c(0.05, 0.95), na.rm = TRUE))
  grid <- seq(q[1], q[2], length.out = n_grid)

  nd <- as.data.frame(lapply(as.data.frame(data)[preds],
                             function(v) rep(mean(v, na.rm = TRUE), n_grid)))
  nd[[focal]] <- grid

  pred <- .predict_algo(fit, algo, nd)

  if (length(unique(round(pred, 8))) < 2) return(0)   # flat curve: no direction
  suppressWarnings(stats::cor(grid, pred, method = "spearman"))
}, error = function(e) {
  warning("Direction failed for '", focal, "' (", algo, "): ",
          conditionMessage(e), call. = FALSE)
  NA_real_
})
}

#' Heat map of the response of each taxon to each PC
#'
#' @description
#' Internal helper. Builds a heat map with PCs in rows and taxa in columns.
#' Cell colour is the direction of the effect (blue: negative, red: positive,
#' grey: not available) and the number in each cell is the weighted
#' permutation importance.
#'
#' @param resp Data frame with `taxon`, `predictor`, `importance` and
#' `direction`.
#' @param predictors Character vector with the PC names, in the order they
#' should appear (top to bottom).
#'
#' @return A [ggplot2::ggplot()] object.
#'
#' @keywords internal
#'
#' @noRd
.enm_response_heatmap <- function(resp, predictors) {

resp$predictor <- factor(resp$predictor, levels = rev(predictors))
resp$label <- sprintf("%.2f", resp$importance)

ggplot2::ggplot(
  resp,
  ggplot2::aes(x = .data$taxon, y = .data$predictor, fill = .data$direction)
) +
  ggplot2::geom_tile(colour = "white") +
  ggplot2::geom_text(ggplot2::aes(label = .data$label), size = 2.8) +
  ggplot2::scale_fill_gradient2(
    low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
    limits = c(-1, 1), na.value = "grey90", name = "Direction\n(Spearman)"
  ) +
  ggplot2::labs(
    x = NULL, y = NULL,
    title = "Response of each taxon to the PC axes",
    subtitle = paste0("Colour: direction of the response. ",
                      "Number: weighted permutation importance (Sorensen)")
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    panel.grid = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)
  )
}

#' Compute the locator-inset extent from the study region
#'
#' @description
#' Internal helper. Extends the study-region bounding box by its own width and
#' height (at least 15 degrees) in each direction, clamped to valid
#' coordinates, so the inset shows the study region in its wider context.
#'
#' @param bbox Named numeric vector with `xmin`, `xmax`, `ymin` and `ymax`.
#'
#' @return A named numeric vector with `xmin`, `xmax`, `ymin` and `ymax`.
#'
#' @keywords internal
#'
#' @noRd
.enm_inset_limits <- function(bbox) {

w <- bbox[["xmax"]] - bbox[["xmin"]]
h <- bbox[["ymax"]] - bbox[["ymin"]]

ix <- max(w, 15)
iy <- max(h, 15)

c(xmin = max(bbox[["xmin"]] - ix, -180),
  xmax = min(bbox[["xmax"]] + ix,  180),
  ymin = max(bbox[["ymin"]] - iy, -90),
  ymax = min(bbox[["ymax"]] + iy,  90)
)
}
