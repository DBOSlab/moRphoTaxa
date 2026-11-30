#' Generate the morphological traits database
#'
#' @author
#' João Dornelas & Domingos Cardoso
#'
#' @description
#' Extracts and organizes the morphological trait definitions implemented
#' in [morph_add_traits()] into a standardized reference database.
#'
#' @details
#' The function retrieves the qualitative and quantitative morphological
#' trait definitions directly from the body of [morph_add_traits()], without
#' requiring the trait vectors to be manually redefined.
#'
#' Default traits are extracted separately from taxon-specific traits.
#' Taxon-specific traits are retrieved from the `quali_specific_list` and
#' `quanti_specific_list` objects defined within [morph_add_traits()].
#' Consequently, newly implemented taxonomic groups are automatically
#' incorporated into the database when they are registered in these lists.
#'
#' Each row represents one morphological trait and contains its type,
#' taxonomic scope, descriptive name, and abbreviated code.
#'
#' @return
#' A data frame with four columns:
#' \describe{
#'   \item{trait_type}{
#'     Character. Type of morphological trait: `"qualitative"` or
#'     `"quantitative"`.
#'   }
#'   \item{trait_scope}{
#'     Character. Morphological trait set to which the trait belongs.
#'     `"default"` identifies broadly applicable traits, whereas other
#'     values identify taxon-specific presets.
#'   }
#'   \item{trait_name}{
#'     Character. Full descriptive name of the morphological trait,
#'     using snake_case notation.
#'   }
#'   \item{trait_code}{
#'     Character. Abbreviated code used by \pkg{moRphoTaxa} to identify
#'     the morphological trait.
#'   }
#' }
#'
#' @seealso
#' [morph_add_traits()]
#'
#' @examples
#' # Generate the morphological traits database
#' traits_database <- morph_trait_data()
#'
#' # Inspect the database
#' head(traits_database)
#'
#' # Available taxonomic groups
#' sort(unique(traits_database$trait_scope))
#'
#' # Number of traits by type
#' table(traits_database$trait_type)
#'
#' # Number of traits by taxonomic scope and type
#' table(
#'   traits_database$trait_scope,
#'   traits_database$trait_type
#' )
#'
#' @export
morph_trait_data <- function() {

# 1. Create a temporary environment for trait extraction
e <- new.env(parent = environment(morph_add_traits))

# 2. Evaluate the trait definitions from morph_add_traits()
# Skip the opening `{` expression returned by as.list(body())
body_expressions <- as.list(body(morph_add_traits))[-1L]

for (expr in body_expressions) {

  eval(expr, envir = e)

  # Stop after both taxon-specific preset lists have been created
  if (
    exists("quali_specific_list", envir = e, inherits = FALSE) &&
    exists("quanti_specific_list", envir = e, inherits = FALSE)
  ) {
    break
  }
}

# 3. Verify that all required trait objects were extracted
required_objects <- c(
  "quali_default_traits",
  "quanti_default_traits",
  "quali_specific_list",
  "quanti_specific_list"
)

missing_objects <- required_objects[
  !vapply(
    required_objects,
    exists,
    logical(1),
    envir = e,
    inherits = FALSE
  )
]

if (length(missing_objects) > 0) {
  stop(
    "Could not extract the following objects from morph_add_traits(): ",
    paste(missing_objects, collapse = ", "),
    call. = FALSE
  )
}

# 4. Helper function to convert trait vectors into database rows
make_rows <- function(x, type, scope) {

  if (is.null(x) || length(x) == 0) {
    return(NULL)
  }

  if (is.null(names(x)) || anyNA(names(x)) ||
      any(names(x) == "")) {
    stop(
      "All traits must have valid descriptive names. Problem in scope: ",
      scope,
      call. = FALSE
    )
  }

  data.frame(
    trait_type = rep(type, length(x)),
    trait_scope = rep(scope, length(x)),
    trait_name = names(x),
    trait_code = as.character(unname(x)),
    stringsAsFactors = FALSE
  )
}

# 5. Extract default qualitative and quantitative traits
rows <- list(
  make_rows(
    e$quali_default_traits,
    type = "qualitative",
    scope = "default"
  ),
  make_rows(
    e$quanti_default_traits,
    type = "quantitative",
    scope = "default"
  )
)

# 6. Extract all taxon-specific qualitative traits
for (scope in names(e$quali_specific_list)) {

  rows[[length(rows) + 1L]] <- make_rows(
    e$quali_specific_list[[scope]],
    type = "qualitative",
    scope = scope
  )
}

# 7. Extract all taxon-specific quantitative traits
for (scope in names(e$quanti_specific_list)) {

  rows[[length(rows) + 1L]] <- make_rows(
    e$quanti_specific_list[[scope]],
    type = "quantitative",
    scope = scope
  )
}

# 8. Combine all extracted traits into a single database
rows <- Filter(Negate(is.null), rows)

if (length(rows) == 0) {
  stop(
    "No morphological traits were found in morph_add_traits().",
    call. = FALSE
  )
}

database <- do.call(rbind, rows)

# 9. Reset row names
rownames(database) <- NULL

database
}
