# Species lookup for functions that take a species key.
#
# The core engine holds no tolerance tables; species packages (oystermapR,
# musselmapR, ...) each export get_species_tolerances(). A few core functions
# accept a species key and resolve it through whichever species package the
# user has attached. Without one attached they stop with a clear message.

.lookup_species_tolerances <- function(species) {
  f <- get0("get_species_tolerances", envir = globalenv(),
            mode = "function", inherits = TRUE)
  if (is.null(f)) {
    cli::cli_abort(c(
      "Cannot look up species {.val {species}}: no species package is attached.",
      "i" = "Attach one first, for example {.code library(oystermapR)}."
    ))
  }
  f(species)
}

# A few functions take either a species key or a tolerance list. Returns the
# key (used to cache Bayesian updates) and the list, if one was given.
.resolve_species <- function(species) {
  if (is.list(species)) {
    nm  <- species$latin_name %||% "custom_species"
    key <- tolower(gsub("[^A-Za-z0-9]+", "_", trimws(nm)))
    return(list(key = key, tol = species))
  }
  list(key = species, tol = NULL)
}
