# moRphoTaxa 1.0.0.9000

## Lighter installation

* Required dependencies (`Imports`) were cut from 29 to 10 packages:
  cluster, cowplot, ggplot2, MASS, openxlsx, rlang, sf, terra, vegan and
  viridisLite.
* reshape2, tidyr, tidyselect and dplyr are no longer used; the few lines
  that needed them now use base R and give identical results.
* viridis was replaced by viridisLite, which ggplot2 already installs.
* Packages needed by only one or two functions moved to `Suggests`:
  adegenet, ape, caret, dendextend, dunn.test, ecospat, factoextra, flexsdm,
  geodata, ggnewscale, ggside, ggspatial, mclust, rnaturalearth and
  rnaturalearthdata (newly declared; rnaturalearth needs it for the maps).
  A function that needs one of them says which is missing and, in an
  interactive session, offers to install it. The README lists which function
  needs which package.

## Documentation

* Every analysis function now has a References section citing the origin of
  its main method and, where one exists, the paper of the package that does
  the calculation. DOIs link directly from the help pages.

## morph_lda()

* New cross-validated classification (`lda_cv = TRUE` by default):
  leave-one-out confusion matrix, accuracy and balanced accuracy, a
  permutation test (`lda_perm`, default 999) and the cross-validated
  posterior probability of every specimen, with misclassified or
  low-confidence specimens flagged as `uncertain`. Results are added to the
  summary table, saved in `LDA_cv_*.xlsx` and kept in the `"details"`
  attribute of the returned object.
* When values were imputed, the cross-validation is repeated on complete
  cases only to show whether imputation affects the result.
* Breaking change: the `lda_group` argument was removed. The groups are
  always those of the `taxon` column set by `morph_matrix_setting()`.
* New membership plot (`LDA_membership_*`) of the cross-validated posterior
  probabilities, one bar per specimen and one panel per group.
* The warning given when the number of traits approaches the number of
  specimens now suggests `morph_dapc(dapc_use_taxon = TRUE)`.

## morph_lda(), morph_cva() and morph_dapc(): one question each

The three discriminant functions used to fit the same model to the same
groups. Each now answers a different question.

* `morph_lda()`: can a specimen be assigned to the right taxon? It always
  uses all traits (see above).
* `morph_cva()`: do the taxa differ, and which pairs differ?
  * Reports the MANOVA test (new `cva_test`, Pillai by default; the four
    classical statistics are saved).
  * Pairwise Mahalanobis distances between taxon means, with a Hotelling
    T^2 test based on the pooled covariance, an optional permutation test
    (new `cva_perm`, default 0) and adjusted p-values (new `cva_p_adjust`,
    default `"holm"`).
  * The canonical plot shows the taxon means with their confidence regions
    and the MANOVA result in the subtitle.
  * New `save_xlsx` argument. The returned summary gains the MANOVA and
    pairwise columns, and the tables are kept in the `"details"` attribute.
* `morph_dapc()`: which groups do the data form?
  * Breaking change: by default (new `dapc_use_taxon = FALSE`) the groups
    are found from the traits with `adegenet::find.clusters()` (number of
    groups by BIC, or fixed with the new `dapc_n_clust`; new `dapc_max_k`)
    and compared with the taxa in a table, a heat map and the adjusted Rand
    index. `dapc_use_taxon = TRUE` uses the taxa as a priori groups, as
    before, for data with many traits and few specimens.
  * Breaking change: when `dapc_n_pca = NULL`, the number of principal
    components is chosen by cross-validation with `adegenet::xvalDapc()`
    (new `dapc_xval_rep`) instead of the 80% cumulative-variance rule, and
    the cross-validated assignment success is reported.
  * The traits are no longer passed through a second PCA before
    `adegenet::dapc()`.
  * New BIC and cross-validation plots, new `save_xlsx` argument; the
    summary gains `mode`, `n_taxa`, `xval_success` and `ari`, and the
    membership tables are kept in the `"details"` attribute.

## Tests

* Tests of functions that use suggested packages are skipped when those
  packages are not installed.
* The PERMDISP failure test of `morph_permanova()` no longer breaks with
  vegan versions in which `adonis2()` calls `permutest()` internally.
