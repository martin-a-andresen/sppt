#' sppt: Spatial Point Pattern Test for Areal Data
#'
#' Compares spatial distributions of events aggregated to areal units.
#'
#' * [sppt()] compares two patterns (a base and a test) unit by unit, using
#'   exact permutation p-values (or, optionally, the bootstrap p-values of
#'   earlier versions) and, optionally, marginal confidence interval overlap.
#' * [sppt_clusters()] tests whether clusters of flagged units are larger
#'   than false positives alone produce; [sppt()] outlines the clusters
#'   beyond chance on its p-value map.
#' * [sppt_longitudinal()] compares every period of a time series against the
#'   first period and classifies unit-level trajectories.
#' * [sppt_sameness()] tests a robust S index against sameness.
#' * [sppt_similarity()] gives the degree of similarity, S_D: the smallest
#'   share of events that would have to move for the patterns to test as the
#'   same.
#' * [sppt_map()] redraws the maps from either analysis with a chosen layout.
#' * [sppt_concentration()] measures crime concentration with the standard
#'   metrics (the Gini and generalized Gini, 50-X, 25-X and 5-X with their
#'   generalized forms, and the rank envelope), each against random
#'   allocation, and draws the Lorenz curves.
#' * [sppt_gini_local()] finds the units driving concentration, and
#'   [sppt_gini_nested()] measures concentration within each higher-level
#'   unit (street segments within neighbourhoods, for example), both
#'   against random allocation and mappable.
#' * [sppt_gini()] and [sppt_lorenz()] give the Gini and the Lorenz curve of
#'   a single vector of counts.
#'
#' @references
#' Andresen, M.A. (2009). Testing for similarity in area-based spatial
#' patterns: A nonparametric Monte Carlo approach. *Applied Geography*,
#' 29(3), 333-345. \doi{10.1016/j.apgeog.2008.12.004}
#'
#' Andresen, M.A. (2016). An area-based nonparametric spatial point pattern
#' test: The test, its applications, and the future. *Methodological
#' Innovations*, 9, Article 12. \doi{10.1177/2059799116630659}
#'
#' Andresen, M.A. (2026). Testing longitudinal change in spatial
#' distributions and patterns: An extension of the spatial point pattern
#' test. *Annals of the American Association of Geographers*, in press.
#' \doi{10.1080/24694452.2026.2733304}
#'
#' Andresen, M.A. (2027). Properties of the spatial point pattern test:
#' Unit-level performance, error geography, and cluster-level inference
#' across scales. *Journal of Criminal Justice*, 108, Article 102802.
#' \doi{10.1016/j.jcrimjus.2026.102802}
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom rlang .data :=
NULL

# Write console output only when the caller asked for it.
say_if <- function(verbose) {
  force(verbose)
  function(...) if (isTRUE(verbose)) cat(...)
}

# Console layout. Every report line fits in 70 columns: a label padded to a
# fixed width, then the text wrapped with a hanging indent.
field_lines <- function(label, text, width = 70L, label_width = 14L) {
  pad   <- strrep(" ", label_width + 5L)
  first <- if (nzchar(label))
    sprintf("  %-*s : ", label_width, label) else pad
  # Keep comparisons such as "alpha = 0.05" on one line: the spaces around
  # them are swapped for a printable placeholder while wrapping.
  text  <- gsub(" (=|<=|>=|<|>) ", "~\\1~", as.character(text))
  body  <- gsub("~", " ", strwrap(text, width = width - nchar(pad)),
                fixed = TRUE)
  if (!length(body)) body <- ""
  paste0(c(first, rep(pad, length(body) - 1L)), body, "\n", collapse = "")
}

rule_line <- function(ch = "=", width = 66L) paste0(strrep(ch, width), "\n")

# Directory check shared by every export option. Nothing is ever written
# unless the user names a directory.
check_export_dir <- function(export_dir, what) {
  if (is.null(export_dir) || !is.character(export_dir) ||
      length(export_dir) != 1L || is.na(export_dir))
    stop("`export_dir` must be supplied when `", what, " = TRUE`.",
         call. = FALSE)
  if (!dir.exists(export_dir))
    dir.create(export_dir, recursive = TRUE)
  export_dir
}

# Write an sf result to disk in one of the supported formats.
write_result <- function(result, dir, stem, format) {
  fmt <- tolower(format)
  fp <- switch(fmt,
    gpkg = , shp = file.path(dir, paste0(stem, ".", fmt)),
    csv = , txt = file.path(dir, paste0(stem, ".", fmt)),
    rds = file.path(dir, paste0(stem, ".rds")),
    stop("Unsupported `export_format` '", format,
         "'. Use one of: gpkg, shp, csv, txt, rds.", call. = FALSE)
  )
  plain <- result
  class(plain) <- setdiff(class(plain), c("sppt_result", "sppt_long_result"))
  if (fmt %in% c("gpkg", "shp")) {
    sf::st_write(plain, fp, delete_dsn = TRUE, quiet = TRUE)
  } else if (fmt %in% c("csv", "txt")) {
    utils::write.csv(sf::st_drop_geometry(plain), fp, row.names = FALSE)
  } else {
    saveRDS(result, fp)
  }
  fp
}
