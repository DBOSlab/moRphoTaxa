# Auxiliary functions for morphometrics pipeline
# Authors: João Dornelas & Domingos Cardoso


#_______________________________________________________________________________
# Quiet loading of plotting dependencies

# dendextend (also imported by factoextra) and vegan both register a rev()
# method for "hclust" objects, so R prints "Registered S3 method overwritten"
# when the second of them loads. factoextra and dendextend are therefore not
# imported into the moRphoTaxa namespace: they are loaded here, silently, by
# the functions that use them, and called with `pkg::fun()`.
.quiet_load_namespaces <- function(pkgs) {
  for (pkg in pkgs) {
    suppressPackageStartupMessages(requireNamespace(pkg, quietly = TRUE))
  }
  invisible(NULL)
}


#_______________________________________________________________________________
# Suggested packages

# Packages needed by only one or two functions are listed in Suggests rather
# than Imports, so installing moRphoTaxa does not pull them in. Functions that
# need them call this helper before using them: in an interactive session it
# offers to install whatever is missing, otherwise it stops with an
# informative error. It then loads the packages quietly (see above).
.check_suggested <- function(pkgs, fun) {
  rlang::check_installed(pkgs, reason = paste0("to use `", fun, "()`."))
  .quiet_load_namespaces(pkgs)
}


#_______________________________________________________________________________
# Row binding with column filling

# Binds two data frames by column name, filling columns missing from either
# one with NA (as dplyr::bind_rows() does).
.bind_rows_fill <- function(a, b) {
  a <- as.data.frame(a)
  b <- as.data.frame(b)
  cols <- union(names(a), names(b))
  for (nm in setdiff(cols, names(a))) a[[nm]] <- rep(NA, nrow(a))
  for (nm in setdiff(cols, names(b))) b[[nm]] <- rep(NA, nrow(b))
  rbind(a[cols], b[cols])
}
