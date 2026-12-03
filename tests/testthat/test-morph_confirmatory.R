# Tests for confirmatory and discriminant functions:
# morph_anova(), morph_kruskal(), morph_permanova(), morph_lda(),
# morph_cva(), morph_dapc()

# Matrix with an extra grouping column (e.g. a region) besides `taxon`
with_region <- function(m = make_morph_matrix()) {
  m$region <- rep(c("north", "south"), length.out = nrow(m))
  m
}

#_______________________________________________________________________________
# morph_anova() ####

test_that("morph_anova tests every trait by group and block", {
  local_test_dir()
  m <- with_region()
  expect_message(
    res <- morph_anova(m, anova_groups = c("taxon", "region"),
                       file_formats = c("pdf", "jpeg")),
    "ANOVA analysis done"
  )
  expect_s3_class(res, "data.frame")
  expect_true(all(c("trait", "F_statistic", "p_value", "p_adjusted",
                    "significant", "block", "group") %in% names(res)))
  expect_setequal(unique(res$group), c("taxon", "region"))
  expect_equal(length(unique(res$block)), 7)
  # Taxa are well separated in the synthetic data
  expect_true(all(res$significant[res$group == "taxon" & res$block == "veg"]))

  od <- out_dir("Figs.ANOVA")
  expect_true(file.exists(file.path(od, "ANOVA_all_results.xlsx")))
  expect_true(file.exists(file.path(od, "ANOVA_veg_taxon.pdf")))
  expect_true(file.exists(file.path(od, "ANOVA_veg_region.jpeg")))
  expect_true(file.exists(file.path(od, "ANOVA_veg_taxon.xlsx")))
})

test_that("morph_anova skips unusable blocks and can skip Excel output", {
  local_test_dir()
  m <- make_morph_matrix()
  m$single <- "one"
  expect_warning(
    expect_warning(
      res <- morph_anova(m, anova_blocks = "veg", anova_groups = "single",
                         file_formats = "pdf", verbose = FALSE),
      "fewer than 2 group levels"
    ),
    "No block x group combination could be analyzed"
  )
  expect_null(res)

  m2 <- make_morph_matrix()
  m2[, attr(m2, "base_cols")$flo] <- NA
  m2[1:2, attr(m2, "base_cols")$flo] <- 1
  w <- testthat::capture_warnings(
    res2 <- morph_anova(m2, anova_blocks = c("veg", "flo"), save_xlsx = FALSE,
                        anova_p_adjust = "bonferroni", file_formats = "pdf",
                        verbose = FALSE)
  )
  expect_true(any(grepl("no trait had enough data", w)))
  expect_equal(unique(res2$block), "veg")
  expect_false(file.exists(file.path(out_dir("Figs.ANOVA"), "ANOVA_all_results.xlsx")))
})

test_that("morph_anova validates its arguments", {
  skip_if_not_installed("dunn.test")
  local_test_dir()
  m <- make_morph_matrix()
  expect_error(morph_anova(m, anova_groups = 1), "anova_groups")
  expect_error(morph_anova(m, anova_groups = "nope"), "not found in `analysis_data`: nope")
  expect_error(morph_anova(m, anova_p_adjust = "nope"))
  expect_error(morph_anova(m, anova_alpha = 1), "anova_alpha")
  expect_error(morph_anova(m, save_xlsx = "yes"), "save_xlsx")
})

#_______________________________________________________________________________
# morph_kruskal() ####

test_that("morph_kruskal runs Kruskal-Wallis with Dunn post-hoc tests", {
  skip_if_not_installed("dunn.test")
  local_test_dir()
  m <- with_region()
  expect_message(
    res <- morph_kruskal(m, kw_groups = c("taxon", "region"),
                         file_formats = c("pdf", "jpeg")),
    "Kruskal-Wallis analysis done"
  )
  expect_named(res, c("kw", "posthoc"))
  expect_true(all(c("trait", "H_stat", "df", "p_value", "p_adjusted",
                    "significant", "block", "group") %in% names(res$kw)))
  expect_true(all(c("comparison", "Z", "p_adjusted", "trait") %in%
                    names(res$posthoc)))
  # Three taxa -> three pairwise comparisons per significant trait
  veg_ph <- res$posthoc[res$posthoc$block == "veg" & res$posthoc$group == "taxon", ]
  expect_equal(nrow(veg_ph), 3 * 4)

  od <- out_dir("Figs.KruskalWallis")
  expect_true(file.exists(file.path(od, "KW_all_results.xlsx")))
  expect_true(file.exists(file.path(od, "KW_posthoc_all_results.xlsx")))
  ph_dir <- file.path(od, "posthoc_veg_taxon")
  expect_true(file.exists(file.path(ph_dir, "Dunn_all_results.xlsx")))
  expect_true(any(grepl("^Dunn_.*\\.jpeg$", list.files(ph_dir))))
})

test_that("morph_kruskal can skip post-hoc tests and Excel output", {
  skip_if_not_installed("dunn.test")
  local_test_dir()
  m <- make_morph_matrix()
  res <- morph_kruskal(m, kw_blocks = "veg", kw_posthoc = FALSE,
                       kw_p_adjust = "hommel", save_xlsx = FALSE,
                       file_formats = "pdf", verbose = FALSE)
  expect_null(res$posthoc)
  expect_false(dir.exists(file.path(out_dir("Figs.KruskalWallis"),
                                    "posthoc_veg_taxon")))
  expect_false(file.exists(file.path(out_dir("Figs.KruskalWallis"),
                                     "KW_all_results.xlsx")))
})

test_that("morph_kruskal reports Dunn failures and unusable blocks", {
  skip_if_not_installed("dunn.test")
  local_test_dir()
  m <- make_morph_matrix()
  local_mocked_bindings(
    dunn.test = function(...) stop("dunn exploded"),
    .package = "dunn.test"
  )
  w <- testthat::capture_warnings(
    res <- morph_kruskal(m, kw_blocks = "veg", file_formats = "pdf",
                         verbose = FALSE)
  )
  expect_true(any(grepl("Dunn post-hoc failed.*dunn exploded", w)))
  expect_null(res$posthoc)

  m$single <- "one"
  expect_warning(
    expect_warning(
      res2 <- morph_kruskal(m, kw_blocks = "veg", kw_groups = "single",
                            file_formats = "pdf", verbose = FALSE),
      "fewer than 2 group levels"
    ),
    "No block x group combination"
  )
  expect_null(res2)

  m3 <- make_morph_matrix()
  m3[, attr(m3, "base_cols")$flo] <- NA
  w3 <- testthat::capture_warnings(
    morph_kruskal(m3, kw_blocks = c("veg", "flo"), kw_posthoc = FALSE,
                  file_formats = "pdf", verbose = FALSE)
  )
  expect_true(any(grepl("no trait had enough data", w3)))
})

test_that("morph_kruskal validates its arguments", {
  skip_if_not_installed("dunn.test")
  local_test_dir()
  m <- make_morph_matrix()
  expect_error(morph_kruskal(m, kw_groups = 1), "kw_groups")
  expect_error(morph_kruskal(m, kw_groups = "nope"), "not found")
  expect_error(morph_kruskal(m, kw_p_adjust = "nope"))
  expect_error(morph_kruskal(m, kw_posthoc = "yes"), "kw_posthoc")
  expect_error(morph_kruskal(m, kw_p_adjust = "hommel"), "no equivalent method")
  expect_error(morph_kruskal(m, kw_alpha = 0), "kw_alpha")
  expect_error(morph_kruskal(m, save_xlsx = "yes"), "save_xlsx")
})

#_______________________________________________________________________________
# morph_permanova() ####

test_that("morph_permanova runs PERMANOVA and PERMDISP for each block", {
  local_test_dir()
  m <- make_morph_matrix()
  expect_message(
    res <- morph_permanova(m, permutations = 99, file_formats = c("pdf", "jpeg")),
    "PERMANOVA \\+ PERMDISP analysis done"
  )
  expect_s3_class(res, "data.frame")
  expect_named(res, c("block", "n", "n_groups", "permanova_F", "permanova_R2",
                      "permanova_p", "permdisp_F", "permdisp_p"))
  expect_equal(nrow(res), 7)
  expect_true(all(res$n_groups == 3))
  expect_true(all(res$permanova_p <= 0.05))

  od <- out_dir("Figs_PERMANOVA")
  expect_true(file.exists(file.path(od, "PERMANOVA_summary.xlsx")))
  sheets <- openxlsx::getSheetNames(file.path(od, "PERMANOVA_veg.xlsx"))
  expect_equal(sheets, c("permanova", "permdisp", "pairwise_permanova",
                         "pairwise_permdisp", "distances_to_centroid"))
  expect_true(file.exists(file.path(od, "PERMDISP_boxplot_veg.jpeg")))
  expect_true(file.exists(file.path(od, "PERMANOVA_ordination_veg.pdf")))
})

test_that("morph_permanova supports other distances, two groups and small groups", {
  local_test_dir()
  m <- make_morph_matrix(colors = FALSE)
  eu <- morph_permanova(m, permanova_blocks = "veg", dist_method = "euclidean",
                        permutations = 99, seed = NULL, save_xlsx = FALSE,
                        file_formats = "pdf", verbose = FALSE)
  expect_equal(eu$block, "veg")
  expect_false(file.exists(file.path(out_dir("Figs_PERMANOVA"),
                                     "PERMANOVA_summary.xlsx")))

  br <- morph_permanova(m, permanova_blocks = "flo", dist_method = "bray",
                        permutations = 99, file_formats = "pdf", verbose = FALSE)
  expect_equal(br$block, "flo")

  # Drop most "gamma" specimens: they fall below min_n and are removed
  m2 <- subset_rows(make_morph_matrix(), 1:26)
  attr(m2, "taxon_colors") <- c(alpha = "red")
  msgs <- NULL
  expect_warning(
    msgs <- testthat::capture_messages(
      res <- morph_permanova(m2, permanova_blocks = "veg", min_n = 5,
                             permutations = 99, file_formats = "pdf")
    ),
    "No stored colour found for: beta"
  )
  expect_true(any(grepl("Removing small groups: gamma", msgs)))
  expect_equal(res$n_groups, 2)
})

test_that("morph_permanova skips blocks it cannot analyse", {
  local_test_dir()
  m <- make_morph_matrix()
  neg <- m
  neg[1, "petiole_length/PETIlng"] <- -5
  expect_warning(
    res <- morph_permanova(neg, permanova_blocks = "veg", dist_method = "bray",
                           permutations = 99, file_formats = "pdf",
                           verbose = FALSE),
    "Bray-Curtis distance requires non-negative"
  )
  expect_null(res)

  sparse <- make_morph_matrix()
  sparse[2:36, "fruit_stipe_length/FRSTlng"] <- NA
  expect_warning(
    morph_permanova(sparse, permanova_blocks = "fru", permutations = 99,
                    file_formats = "pdf", verbose = FALSE),
    "fewer than 2 specimens with complete data"
  )

  expect_warning(
    morph_permanova(make_morph_matrix(), permanova_blocks = "veg", min_n = 20,
                    permutations = 99, file_formats = "pdf", verbose = FALSE),
    "not enough data"
  )
})

test_that("morph_permanova reports failures from vegan", {
  local_test_dir()
  m <- make_morph_matrix()
  local_mocked_bindings(adonis2 = function(...) stop("boom"), .package = "vegan")
  expect_warning(
    res <- morph_permanova(m, permanova_blocks = "veg", permutations = 99,
                           file_formats = "pdf", verbose = FALSE),
    "PERMANOVA failed for 'veg': boom"
  )
  expect_null(res)
})

test_that("morph_permanova reports PERMDISP failures", {
  local_test_dir()
  m <- make_morph_matrix()
  local_mocked_bindings(betadisper = function(...) stop("no disp"), .package = "vegan")
  expect_warning(
    morph_permanova(m, permanova_blocks = "veg", permutations = 99,
                    file_formats = "pdf", verbose = FALSE),
    "PERMDISP failed for 'veg': no disp"
  )
})

test_that("morph_permanova reports PERMDISP permutation-test failures", {
  local_test_dir()
  m <- make_morph_matrix()
  # Fail only for the PERMDISP call; adonis2() also calls permutest()
  # internally in recent vegan versions and must keep working.
  real_permutest <- vegan::permutest
  local_mocked_bindings(
    permutest = function(x, ...) {
      if (inherits(x, "betadisper")) stop("no perm")
      real_permutest(x, ...)
    },
    .package = "vegan"
  )
  expect_warning(
    morph_permanova(m, permanova_blocks = "veg", permutations = 99,
                    file_formats = "pdf", verbose = FALSE),
    "PERMDISP permutation test failed for 'veg': no perm"
  )
})

test_that("morph_permanova validates its arguments", {
  local_test_dir()
  m <- make_morph_matrix()
  expect_error(morph_permanova(m, dist_method = "jaccard"))
  expect_error(morph_permanova(m, permutations = 10), "permutations")
  expect_error(morph_permanova(m, min_n = 1), "min_n")
  expect_error(morph_permanova(m, p_adjust = "nope"), "p_adjust")
  expect_error(morph_permanova(m, ellipse_level = 0), "ellipse_level")
  expect_error(morph_permanova(m, seed = "a"), "seed")
  expect_error(morph_permanova(m, save_xlsx = "a"), "save_xlsx")
})

#_______________________________________________________________________________
# morph_lda() ####

test_that("morph_lda fits discriminant functions and saves scores", {
  local_test_dir()
  m <- make_morph_matrix()
  expect_message(
    res <- morph_lda(m, lda_perm = 19, file_formats = c("pdf", "jpeg")),
    "LDA analysis done"
  )
  expect_s3_class(res, "data.frame")
  expect_named(res, c("block", "n", "n_traits", "n_groups", "n_lds", "ld1_var",
                      "n_imputed", "acc_resub", "cv_scheme", "acc_cv",
                      "bal_acc_cv", "p_perm", "n_misclassified", "n_uncertain",
                      "n_cc", "acc_cv_cc", "bal_acc_cv_cc"))
  expect_equal(nrow(res), 7)
  expect_true(all(res$n_lds == 2))

  od <- out_dir("Figs.LDA")
  expect_true(file.exists(file.path(od, "LDA_summary.xlsx")))
  scores <- openxlsx::read.xlsx(file.path(od, "LDA_scores_veg_taxon.xlsx"))
  expect_true(all(c("id", "taxon", "LD1", "LD2") %in% names(scores)))
  expect_true(file.exists(file.path(od, "LDA_plot_veg_taxon.jpeg")))
  expect_true(file.exists(file.path(od, "LDA_loadings_veg_taxon.pdf")))
  expect_true(file.exists(file.path(od, "LDA_cv_veg_taxon.xlsx")))
  expect_true(file.exists(file.path(od, "LDA_membership_veg_taxon.jpeg")))
  expect_true(all(res$acc_cv >= 0 & res$acc_cv <= 1))
  expect_true(all(res$p_perm >= 1 / 20 & res$p_perm <= 1))
  post <- attr(res, "details")[["veg"]]$posteriors
  expect_true(all(c("id", "taxon", "predicted_cv", "max_posterior", "uncertain") %in%
                    names(post)))
  expect_equal(nrow(post), res$n[res$block == "veg"])
})

test_that("morph_lda handles two groups, other grouping columns and group-mean imputation", {
  local_test_dir()
  # Grouping chosen in morph_matrix_setting(taxon_col = "region"), renamed to taxon
  m <- with_region()
  m$taxon <- m$region
  attr(m, "taxon_colors") <- NULL
  msgs <- testthat::capture_messages(
    res <- morph_lda(m, lda_blocks = "veg", lda_impute = "group_mean",
                     lda_perm = 9, save_xlsx = FALSE, file_formats = "pdf")
  )
  # Only one discriminant axis exists for two groups
  expect_true(any(grepl("Requested LD\\(s\\) not available: LD2", msgs)))
  expect_equal(res$n_lds, 1)
  expect_true(file.exists(file.path(out_dir("Figs.LDA"), "LDA_plot_veg_taxon.pdf")))
  expect_false(file.exists(file.path(out_dir("Figs.LDA"), "LDA_summary.xlsx")))

  res1 <- morph_lda(make_morph_matrix(), lda_blocks = "flo", lda_lds = "LD1",
                    file_formats = "pdf", verbose = FALSE)
  expect_equal(res1$block, "flo")
})

test_that("morph_lda falls back to the overall mean for groups without data", {
  local_test_dir()
  m <- make_morph_matrix()
  m[m$taxon == "gamma", "leaf_length/LEAFlng"] <- NA
  expect_warning(
    morph_lda(m, lda_blocks = "veg", lda_impute = "group_mean",
              file_formats = "pdf", verbose = FALSE),
    "Group 'gamma' has no non-missing values"
  )
})

test_that("morph_lda removes small groups and skips unusable blocks", {
  local_test_dir()
  m <- subset_rows(make_morph_matrix(), 1:26)
  attr(m, "taxon_colors") <- c(alpha = "red")
  w <- NULL
  msgs <- testthat::capture_messages(
    w <- testthat::capture_warnings(
      res <- morph_lda(m, lda_blocks = "veg", lda_min_n = 5, file_formats = "pdf")
    )
  )
  expect_true(any(grepl("Removing groups with fewer than 5 specimens: gamma", msgs)))
  expect_true(any(grepl("No stored colour found for: beta", w)))
  expect_equal(res$n_groups, 2)

  expect_warning(
    expect_warning(
      morph_lda(make_morph_matrix(), lda_blocks = "veg", lda_min_n = 50,
                file_formats = "pdf", verbose = FALSE),
      "fewer than 2 groups remaining"
    ),
    "No trait block could be analyzed"
  )

  const <- make_morph_matrix()
  const[, attr(const, "base_cols")$flo] <- 1
  expect_warning(
    expect_warning(
      morph_lda(const, lda_blocks = "flo", file_formats = "pdf", verbose = FALSE),
      "no variable traits after filtering"
    ),
    "No trait block"
  )
})

test_that("morph_lda reports MASS::lda failures", {
  local_test_dir()
  m <- make_morph_matrix()
  local_mocked_bindings(lda = function(...) stop("singular"), .package = "MASS")
  expect_warning(
    expect_warning(
      morph_lda(m, lda_blocks = "veg", file_formats = "pdf", verbose = FALSE),
      "LDA failed for 'veg': singular"
    ),
    "No trait block"
  )
})

test_that("morph_lda validates its arguments", {
  local_test_dir()
  m <- make_morph_matrix()
  expect_error(morph_lda(m, lda_cv = "yes"), "lda_cv")
  expect_error(morph_lda(m, lda_perm = -1), "lda_perm")
  expect_error(morph_lda(m, lda_lds = c("LD1", "LD2", "LD3")), "lda_lds")
  expect_error(morph_lda(m, lda_ellipse = 2), "lda_ellipse")
  expect_error(morph_lda(m, lda_min_n = 1), "lda_min_n")
  expect_error(morph_lda(m, lda_impute = "median"))
  expect_error(morph_lda(m, save_xlsx = 1), "save_xlsx")
})

test_that("morph_lda points to morph_dapc when traits approach specimens", {
  local_test_dir()
  m <- subset_rows(make_morph_matrix(with_na = FALSE), c(1:4, 13:16, 25:28))
  attr(m, "base_cols") <- list(all = unlist(attr(m, "base_cols"), use.names = FALSE))
  w <- testthat::capture_warnings(
    morph_lda(m, lda_perm = 0, file_formats = "pdf", verbose = FALSE)
  )
  expect_true(any(grepl("dapc_use_taxon = TRUE", w)))
})

#_______________________________________________________________________________
# morph_cva() ####

test_that("morph_cva computes canonical variates, MANOVA and pairwise distances", {
  local_test_dir()
  m <- make_morph_matrix()
  expect_message(
    expect_output(
      res <- morph_cva(m, file_formats = c("pdf", "jpeg")),
      "MANOVA \\(Pillai\\)"
    ),
    "CVA analysis done"
  )
  expect_s3_class(res, "data.frame")
  expect_named(res, c("block", "n", "n_groups", "can1_pct", "can1_r",
                      "manova_test", "manova_stat", "manova_F", "manova_df1",
                      "manova_df2", "manova_p", "n_pairs", "n_pairs_sig"))
  expect_equal(nrow(res), 7)
  # Percentages of explained variance (not x100)
  expect_true(all(res$can1_pct > 0 & res$can1_pct <= 100))
  expect_true(all(res$can1_r > 0 & res$can1_r <= 1))
  expect_true(all(res$manova_test == "Pillai"))
  expect_true(all(res$manova_p < 0.001))
  expect_true(all(res$n_pairs == 3))

  det <- attr(res, "details")[["veg"]]
  expect_equal(det$manova$test, c("Pillai", "Wilks", "Hotelling-Lawley", "Roy"))
  expect_equal(nrow(det$pairwise), 3)
  expect_false("p_perm" %in% names(det$pairwise))
  expect_equal(dim(det$distances), c(3, 3))
  expect_equal(unname(diag(det$distances)), c(0, 0, 0))

  od <- out_dir("Figs_CVA")
  expect_true(file.exists(file.path(od, "CVA_summary.xlsx")))
  expect_equal(openxlsx::getSheetNames(file.path(od, "CVA_veg.xlsx")),
               c("summary", "manova", "mahalanobis_pairs", "mahalanobis_D",
                 "scores", "std_coefficients", "structure_coefs"))
  expect_true(all(c("CVA_scatter_veg.jpeg", "CVA_coefficients_veg.pdf",
                    "CVA_structure_veg.pdf") %in% list.files(od)))
})

test_that("morph_cva supports other MANOVA tests, permutations and no Excel output", {
  local_test_dir()
  set.seed(2)
  res <- morph_cva(make_morph_matrix(), cva_blocks = "veg", cva_test = "Wilks",
                   cva_perm = 19, cva_p_adjust = "bonferroni", save_xlsx = FALSE,
                   file_formats = "pdf", verbose = FALSE)
  expect_equal(res$manova_test, "Wilks")
  expect_true(res$manova_stat > 0 && res$manova_stat < 1)
  pw <- attr(res, "details")[["veg"]]$pairwise
  expect_true(all(c("p_perm", "p_perm_adj") %in% names(pw)))
  expect_true(all(pw$p_perm >= 1 / 20 & pw$p_perm <= 1))
  expect_equal(pw$p_adj, pmin(1, pw$p_value * 3))
  expect_false(any(grepl("xlsx$", list.files(out_dir("Figs_CVA")))))
})

test_that("morph_cva handles two groups, small groups and missing colours", {
  local_test_dir()
  m <- subset_rows(make_morph_matrix(), 1:26)
  attr(m, "taxon_colors") <- c(alpha = "red")
  w <- NULL
  msgs <- testthat::capture_messages(
    w <- testthat::capture_warnings(
      res <- morph_cva(m, cva_blocks = "veg", cva_min_n = 5, file_formats = "pdf",
                       verbose = TRUE) |>
        utils::capture.output()
    )
  )
  expect_true(any(grepl("Removing small groups: gamma", msgs)))
  expect_true(any(grepl("No stored colour found for: beta", w)))

  res2 <- morph_cva(make_morph_matrix(colors = FALSE), cva_blocks = "flo",
                    file_formats = "pdf", verbose = FALSE)
  expect_equal(res2$n_groups, 3)

  # Two groups: a single canonical axis and one pair
  res3 <- morph_cva(subset_rows(make_morph_matrix(), 1:24), cva_blocks = "flo",
                    file_formats = "pdf", verbose = FALSE)
  expect_equal(res3$n_pairs, 1)
  expect_true(file.exists(file.path(out_dir("Figs_CVA"), "CVA_scatter_flo.pdf")))
})

test_that("morph_cva reports untestable MANOVA and singular distances", {
  local_test_dir()
  # 4 specimens per taxon and 10 traits: more traits than error df
  m <- subset_rows(make_morph_matrix(), c(1:4, 13:16, 25:28))
  attr(m, "base_cols") <- list(all = unlist(attr(m, "base_cols"), use.names = FALSE))
  w <- testthat::capture_warnings(
    res <- morph_cva(m, file_formats = "pdf", verbose = FALSE)
  )
  expect_true(any(grepl("MANOVA test could not be computed", w)))
  expect_true(any(grepl("Mahalanobis distances could not be computed", w)))
  expect_true(is.na(res$manova_p))
  expect_true(is.na(res$n_pairs_sig))
})

test_that("morph_cva skips blocks it cannot analyse", {
  local_test_dir()
  expect_warning(
    res <- morph_cva(make_morph_matrix(), cva_blocks = "veg", cva_min_n = 50,
                     file_formats = "pdf", verbose = FALSE),
    "fewer than 2 groups"
  )
  expect_null(res)

  m <- make_morph_matrix()
  attr(m, "base_cols") <- list(veg = attr(m, "base_cols")$veg[1])
  expect_warning(
    morph_cva(m, file_formats = "pdf", verbose = FALSE),
    "Skipping 'veg': not enough data"
  )

  local_mocked_bindings(.candisc_fit = function(...) stop("no cva"))
  expect_warning(
    morph_cva(make_morph_matrix(), cva_blocks = "veg", file_formats = "pdf",
              verbose = FALSE),
    "CVA failed for 'veg': no cva"
  )
})

test_that("morph_cva reports MANOVA failures", {
  local_test_dir()
  local_mocked_bindings(manova = function(...) stop("no manova"), .package = "stats")
  expect_warning(
    morph_cva(make_morph_matrix(), cva_blocks = "veg", file_formats = "pdf",
              verbose = FALSE),
    "MANOVA failed for 'veg': no manova"
  )
})

test_that(".candisc_fit returns canonical variates of a one-way MANOVA", {
  m <- make_morph_matrix(with_na = FALSE)
  X <- as.data.frame(scale(m[, -1]))
  X$group <- factor(m$taxon)
  fit <- stats::manova(as.matrix(X[, 1:10]) ~ group, data = X)
  cv <- .candisc_fit(fit)

  # 3 groups -> 2 canonical axes
  expect_equal(cv$rank, 2)
  expect_equal(colnames(cv$coeffs.std), c("Can1", "Can2"))
  expect_equal(sum(cv$pct), 100)
  expect_true(all(cv$canrsq > 0 & cv$canrsq < 1))
  expect_equal(dim(cv$structure), c(10, 2))
  expect_true(all(abs(cv$structure) <= 1))
  expect_equal(names(cv$scores), c("group", "Can1", "Can2"))
  expect_equal(rownames(cv$scores), rownames(m))
  # Canonical scores are uncorrelated and centred
  expect_equal(unname(colMeans(cv$scores[, -1])), c(0, 0), tolerance = 1e-10)
  expect_lt(abs(stats::cor(cv$scores$Can1, cv$scores$Can2)), 1e-8)
  # Pooled within-group variance of every axis is 1 (used for the
  # confidence regions of the means)
  for (ax in c("Can1", "Can2")) {
    ss <- sum(tapply(cv$scores[[ax]], X$group, function(z) sum((z - mean(z))^2)))
    expect_equal(ss / (nrow(X) - 3), 1, tolerance = 1e-8)
  }
  # Can1 separates the taxa: squared canonical correlation = eta^2 of Can1
  a <- summary(stats::aov(cv$scores$Can1 ~ X$group))[[1]]
  expect_equal(cv$canrsq[1], a[["Sum Sq"]][1] / sum(a[["Sum Sq"]]), tolerance = 1e-8)

  # Two groups -> a single axis
  two <- X[X$group != "gamma", ]
  two$group <- droplevels(two$group)
  fit2 <- stats::manova(as.matrix(two[, 1:10]) ~ group, data = two)
  expect_equal(.candisc_fit(fit2)$rank, 1)
})

test_that("morph_cva distances match a direct computation and the two-group MANOVA", {
  local_test_dir()
  iris_matrix <- function(keep) {
    d <- iris[keep, 1:4]
    names(d) <- c("sepal_length/SEPLlng", "sepal_width/SEPLwid",
                  "petal_length/PETLlng", "petal_width/PETLwid")
    d <- data.frame(taxon = as.character(iris$Species[keep]), d,
                    check.names = FALSE, stringsAsFactors = FALSE)
    rownames(d) <- sprintf("ID%03d", seq_len(nrow(d)))
    attr(d, "base_cols") <- list(flo = names(d)[-1])
    d
  }
  X <- scale(iris[, 1:4])
  g <- iris$Species

  res <- morph_cva(iris_matrix(1:150), save_xlsx = FALSE, file_formats = "pdf",
                   verbose = FALSE)
  pw <- attr(res, "details")[["flo"]]$pairwise
  S <- Reduce(`+`, lapply(split(as.data.frame(X), g), function(d) {
    crossprod(scale(as.matrix(d), scale = FALSE))
  })) / (150 - 3)
  mu <- rowsum(X, g) / 50
  d <- mu["setosa", ] - mu["versicolor", ]
  expect_equal(pw$D2[1], drop(t(d) %*% solve(S) %*% d))

  # With two groups the Hotelling F equals the MANOVA F
  res2 <- morph_cva(iris_matrix(51:150), save_xlsx = FALSE, file_formats = "pdf",
                    verbose = FALSE)
  pw2 <- attr(res2, "details")[["flo"]]$pairwise
  g2 <- droplevels(g[51:150])
  st <- summary(stats::manova(X[51:150, ] ~ g2), test = "Hotelling-Lawley")$stats
  expect_equal(pw2$F, st[1, 3])
  expect_equal(pw2$p_value, st[1, 6])
})

test_that("morph_cva validates its arguments", {
  local_test_dir()
  m <- make_morph_matrix()
  expect_error(morph_cva(m, cva_ellipse = 1), "cva_ellipse")
  expect_error(morph_cva(m, cva_min_n = 0), "cva_min_n")
  expect_error(morph_cva(m, cva_test = "Bartlett"), "should be one of")
  expect_error(morph_cva(m, cva_perm = -1), "cva_perm")
  expect_error(morph_cva(m, cva_p_adjust = "none_such"), "cva_p_adjust")
  expect_error(morph_cva(m, save_xlsx = NA), "save_xlsx")
})

#_______________________________________________________________________________
# morph_dapc() ####

test_that("morph_dapc finds groups and compares them with the taxa", {
  skip_if_not_installed("adegenet")
  local_test_dir()
  set.seed(1)
  m <- make_morph_matrix()
  expect_message(
    expect_output(
      res <- morph_dapc(m, dapc_xval_rep = 5, file_formats = c("pdf", "jpeg")),
      "Adjusted Rand index"
    ),
    "DAPC analysis done"
  )
  expect_s3_class(res, "data.frame")
  expect_named(res, c("block", "mode", "n", "n_taxa", "n_groups", "n_pca",
                      "n_da", "xval_success", "ari"))
  expect_equal(nrow(res), 7)
  expect_true(all(res$mode == "find"))
  # The three simulated taxa are recovered
  veg <- res[res$block == "veg", ]
  expect_equal(veg$n_groups, 3)
  expect_equal(veg$ari, 1)
  expect_true(all(res$xval_success >= 0 & res$xval_success <= 1))

  det <- attr(res, "details")[["veg"]]
  expect_equal(dim(det$taxon_vs_groups), c(3, 3))
  # Groups are numbered following the taxa
  expect_equal(unname(diag(unclass(det$taxon_vs_groups))), c(12, 12, 12))
  expect_equal(sum(det$bic$chosen), 1)
  expect_true(all(c("id", "taxon", "group", "assigned", "max_posterior") %in%
                    names(det$membership)))

  od <- out_dir("Figs_DAPC")
  expect_true(file.exists(file.path(od, "DAPC_summary.xlsx")))
  expect_equal(openxlsx::getSheetNames(file.path(od, "DAPC_veg.xlsx")),
               c("membership", "da_scores", "xval", "bic", "taxon_vs_groups"))
  expect_true(all(c("DAPC_scatter_veg.jpeg", "DAPC_membership_veg.pdf",
                    "DAPC_xval_veg.pdf", "DAPC_BIC_veg.pdf",
                    "DAPC_taxon_vs_groups_veg.pdf") %in% list.files(od)))
})

test_that("morph_dapc uses the taxa as a priori groups when asked", {
  skip_if_not_installed("adegenet")
  local_test_dir()
  set.seed(1)
  m <- make_morph_matrix(colors = FALSE)
  res <- morph_dapc(m, dapc_blocks = "veg", dapc_use_taxon = TRUE,
                    dapc_xval_rep = 5, file_formats = "pdf", verbose = FALSE)
  expect_equal(res$mode, "taxon")
  expect_equal(res$n_groups, 3)
  expect_true(is.na(res$ari))
  expect_true(res$xval_success > 0.9)
  od <- out_dir("Figs_DAPC")
  expect_false(file.exists(file.path(od, "DAPC_BIC_veg.pdf")))
  expect_equal(openxlsx::getSheetNames(file.path(od, "DAPC_veg.xlsx")),
               c("membership", "da_scores", "xval"))

  # Small taxa and missing colours
  m2 <- subset_rows(make_morph_matrix(), 1:26)
  attr(m2, "taxon_colors") <- c(alpha = "red")
  w <- NULL
  msgs <- testthat::capture_messages(
    w <- testthat::capture_warnings(
      res2 <- morph_dapc(m2, dapc_blocks = "flo", dapc_use_taxon = TRUE,
                         dapc_min_n = 5, dapc_xval_rep = 5,
                         file_formats = "pdf") |>
        utils::capture.output()
    )
  )
  expect_true(any(grepl("Removing small groups: gamma", msgs)))
  expect_true(any(grepl("No stored colour found for: beta", w)))
})

test_that("morph_dapc honours user-set groups, PCs and DAs", {
  skip_if_not_installed("adegenet")
  local_test_dir()
  set.seed(3)
  m <- make_morph_matrix()
  m$taxon[1:2] <- NA
  res <- morph_dapc(m, dapc_blocks = "veg", dapc_n_clust = 4, dapc_n_pca = 3,
                    dapc_n_da = 1, dapc_xval_rep = 5, save_xlsx = FALSE,
                    file_formats = "pdf", verbose = FALSE)
  expect_equal(res$n_groups, 4)
  expect_equal(res$n_pca, 3)
  expect_equal(res$n_da, 1)
  # Specimens without a taxon are kept when groups are found from the data
  expect_equal(res$n, 36)
  det <- attr(res, "details")[["veg"]]
  expect_true("(no taxon)" %in% rownames(det$taxon_vs_groups))
  expect_null(det$bic)
  expect_false(any(grepl("xlsx$", list.files(out_dir("Figs_DAPC")))))
})

test_that("morph_dapc skips blocks it cannot analyse", {
  skip_if_not_installed("adegenet")
  local_test_dir()
  expect_warning(
    res <- morph_dapc(make_morph_matrix(), dapc_blocks = "veg",
                      dapc_use_taxon = TRUE, dapc_min_n = 50,
                      file_formats = "pdf", verbose = FALSE),
    "fewer than 2 groups"
  )
  expect_null(res)

  m <- make_morph_matrix()
  attr(m, "base_cols") <- list(veg = attr(m, "base_cols")$veg[1])
  expect_warning(
    morph_dapc(m, file_formats = "pdf", verbose = FALSE),
    "Skipping 'veg': not enough data"
  )

  local_mocked_bindings(
    find.clusters = function(...) list(grp = factor(rep(1, 36)), size = 36, Kstat = NULL),
    .package = "adegenet"
  )
  expect_warning(
    morph_dapc(make_morph_matrix(), dapc_blocks = "veg", file_formats = "pdf",
               verbose = FALSE),
    "found a single group"
  )
})

test_that("morph_dapc reports adegenet failures", {
  skip_if_not_installed("adegenet")
  local_test_dir()
  local_mocked_bindings(find.clusters = function(...) stop("no clusters"),
                        .package = "adegenet")
  expect_warning(
    morph_dapc(make_morph_matrix(), dapc_blocks = "veg", file_formats = "pdf",
               verbose = FALSE),
    "find.clusters failed for 'veg': no clusters"
  )

  local_mocked_bindings(xvalDapc = function(...) stop("no xval"),
                        dapc = function(...) stop("no dapc"),
                        .package = "adegenet")
  w <- testthat::capture_warnings(
    morph_dapc(make_morph_matrix(), dapc_blocks = "veg", dapc_use_taxon = TRUE,
               file_formats = "pdf", verbose = FALSE)
  )
  expect_true(any(grepl("Cross-validation failed for 'veg': no xval", w)))
  expect_true(any(grepl("DAPC failed for 'veg': no dapc", w)))
})

test_that("morph_dapc adjusted Rand index matches mclust", {
  skip_if_not_installed("adegenet")
  skip_if_not_installed("mclust")
  local_test_dir()
  set.seed(4)
  m <- make_morph_matrix()
  res <- morph_dapc(m, dapc_blocks = "flo", dapc_n_clust = 4, dapc_n_pca = 2,
                    dapc_xval_rep = 5, save_xlsx = FALSE, file_formats = "pdf",
                    verbose = FALSE)
  mem <- attr(res, "details")[["flo"]]$membership
  expect_equal(res$ari, round(mclust::adjustedRandIndex(mem$taxon, mem$group), 4))
})

test_that("morph_dapc validates its arguments", {
  skip_if_not_installed("adegenet")
  local_test_dir()
  m <- make_morph_matrix()
  expect_error(morph_dapc(m, dapc_use_taxon = NA), "dapc_use_taxon")
  expect_error(morph_dapc(m, dapc_max_k = 1), "dapc_max_k")
  expect_error(morph_dapc(m, dapc_n_clust = 1), "dapc_n_clust")
  expect_error(morph_dapc(m, dapc_n_pca = 0), "dapc_n_pca")
  expect_error(morph_dapc(m, dapc_n_da = 0), "dapc_n_da")
  expect_error(morph_dapc(m, dapc_xval_rep = 0), "dapc_xval_rep")
  expect_error(morph_dapc(m, dapc_min_n = 0), "dapc_min_n")
  expect_error(morph_dapc(m, dapc_ellipse = 1), "dapc_ellipse")
  expect_error(morph_dapc(m, save_xlsx = "yes"), "save_xlsx")
})
