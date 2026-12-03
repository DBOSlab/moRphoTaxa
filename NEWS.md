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

## Tests

* Tests of functions that use suggested packages are skipped when those
  packages are not installed.
* The PERMDISP failure test of `morph_permanova()` no longer breaks with
  vegan versions in which `adonis2()` calls `permutest()` internally.
