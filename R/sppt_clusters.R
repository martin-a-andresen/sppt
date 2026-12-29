#' Test whether clusters of flagged units exceed chance
#'
#' @description
#' At fine spatial scales unit-level power is low and the false discovery
#' rate is high, but chance cannot produce large clusters of false
#' positives. `sppt_clusters()` groups the flagged units of a [sppt()] result
#' into clusters and compares their sizes with the clusters that false
#' positives alone produce on the same map.
#'
#' The chance ceiling is simulated on the study area's own adjacency
#' structure: in each of `nsim` draws a share `alpha` of the eligible units,
#' the null flagging rate of the test, is flagged at random, and the
#' resulting clusters are recorded. For each number of
#' clusters \eqn{k = 1, 2, \ldots}, the ceiling is the smallest size such
#' that chance produces \eqn{k} clusters at least that large in no more than
#' a proportion `level` of draws. The observed map is then tested cluster by
#' cluster: the \eqn{k}-th largest observed cluster against the
#' \eqn{k}-th largest null cluster.
#'
#' [sppt()] runs this test by default (`clusters = TRUE`, with the defaults
#' below) and outlines the clusters beyond chance on its p-value map.
#'
#' @details
#' **Cluster rules.** Under `rule = "contiguous"` flagged units join a
#' cluster only if they share a border or a corner (queen contiguity), or,
#' for lines such as street segments, if they touch (at an intersection). Under
#' `rule = "one_gap"` they also join across a single intervening unit of any
#' kind, which suits fine units, where real spatial processes rarely produce
#' solid blocks. One-gap clusters are larger, so their ceilings are higher.
#'
#' **Direction.** With `direction = TRUE` (default) only flagged units with
#' the same sign of difference join, and the null assigns each chance flag a
#' random sign. Each cluster is then a directional pattern ("test > base" or
#' "base > test"); without this, the one-gap rule can merge neighbouring
#' areas of opposite difference into a single uninformative cluster. With
#' `direction = FALSE` units join regardless of sign, as in the simulation
#' that produced the published reference values; directional ceilings are
#' lower because chance flags of one sign are half as dense.
#'
#' **Number of chance flags.** With `null_count = "fixed"` (default) each
#' draw flags exactly `round(alpha * n)` of the `n` eligible units, the
#' design of the simulation behind the published reference values, which it
#' reproduces. With `null_count = "binomial"` each eligible unit is flagged
#' independently with probability `alpha`, so the number of chance flags
#' varies between draws. This is closer to the sampling behaviour of the
#' test and gives somewhat higher ceilings, most noticeably where units are
#' few (for Vancouver census tracts, a single-cluster ceiling of 7 rather
#' than 5 under the one-gap rule).
#'
#' **Reading the result.** A cluster above its ceiling is a pattern that
#' false positives are unlikely to produce, and can be read as such even
#' where its individual units have unreliable p-values. The tests for
#' different \eqn{k} are not adjusted for each other; requiring any one of
#' them to hold, as the published guidance does, is a union of rules each at
#' level `level`. The number of clusters is not limited: with more units
#' and more flags, more clusters can be found. The clusters beyond chance
#' are the \eqn{k} largest for the largest \eqn{k} whose tests for
#' \eqn{1, \ldots, k} all hold, so the count stops at the first number of
#' clusters that fails. Where chance seldom forms many clusters at all, the
#' ceiling for a large \eqn{k} falls to two units, the smallest cluster;
#' without the stop, a run of pairs could then count as clusters beyond
#' chance after smaller numbers of clusters had failed. A map with no cluster above its ceiling is not evidence of
#' no difference: power may be too low.
#'
#' **Corrections.** Under a multiple testing correction fewer units are
#' flagged by chance than `alpha` implies, so the ceiling, simulated at rate
#' `alpha`, is conservative and a warning is issued.
#'
#' **Reference values.** For Vancouver, `alpha = 0.05`, the one-gap rule
#' and undirected clusters (`direction = FALSE`), the published
#' single-cluster ceilings are about
#' 11 units at dissemination areas, 9 at 15 ha hexagons, 7 at 30 ha
#' hexagons and 5 at census tracts. Ceilings depend on the number of units
#' and on how they connect, which is why they are simulated here for each
#' map rather than taken from a table.
#'
#' @param result A result returned by [sppt()] with p-values.
#' @param rule `"one_gap"` (default) or `"contiguous"`. See Details.
#' @param direction Logical. Build clusters within each direction of
#'   difference only. Default `TRUE`.
#' @param level Numeric in (0, 1). Probability that chance reaches the
#'   ceiling. Default `0.05`.
#' @param null_count `"fixed"` (default) or `"binomial"`: how many units
#'   each null draw flags. See Details.
#' @param max_clusters `NULL` (default) or an integer. With `NULL` a
#'   ceiling is computed and tested for every number of clusters up to the
#'   number of observed clusters of two or more units (and at least 6), so
#'   the number of clusters beyond chance is not limited. An integer caps it (the
#'   published reference values go up to 6).
#' @param nsim Integer. Number of null draws. Default `999`.
#' @param seed Integer or `NULL`. Random seed for the null draws.
#'
#' @return An object of class `sppt_clusters`, a list with:
#' \describe{
#'   \item{`clusters`}{Data frame with one row per observed cluster, largest
#'     first: `cluster`, `size`, `direction` (`"test > base"`,
#'     `"base > test"` or `"mixed"`) and `exceeds`, whether the size reaches
#'     the single-cluster ceiling.}
#'   \item{`membership`}{Integer vector, one element per row of `result`,
#'     giving the cluster of each flagged unit (`NA` for other units).}
#'   \item{`significant`}{As `membership`, but only for units in clusters
#'     beyond chance: the \eqn{k} largest clusters for the largest \eqn{k}
#'     such that the tests for \eqn{1, \ldots, k} all hold. These are the clusters [sppt()] outlines on its
#'     p-value map.}
#'   \item{`ceiling`}{Data frame of the chance ceiling by number of clusters
#'     required.}
#'   \item{`tests`}{Data frame comparing the \eqn{k}-th largest observed
#'     cluster with its ceiling, with a Monte Carlo p-value
#'     \eqn{(1 + r)/(nsim + 1)}.}
#'   \item{`settings`}{List of the settings used.}
#' }
#'
#' @references
#' Andresen, M.A. (2027). Properties of the spatial point pattern test:
#' Unit-level performance, error geography, and cluster-level inference
#' across scales. *Journal of Criminal Justice*, 108, Article 102802.
#' \doi{10.1016/j.jcrimjus.2026.102802}
#'
#' @seealso [sppt()]
#' @examples
#' res <- sppt(vancouver_ct, group_col = "id",
#'             count_col = c("BNER2003", "BNER2025"),
#'             seed = 42, verbose = FALSE, create_maps = FALSE)
#' cl <- sppt_clusters(res, nsim = 199, seed = 1)
#' cl
#' cl$ceiling
#'
#' @export
sppt_clusters <- function(result, rule = c("one_gap", "contiguous"),
                          direction = TRUE, level = 0.05,
                          null_count = c("fixed", "binomial"),
                          max_clusters = NULL, nsim = 999L, seed = NULL) {
  if (!inherits(result, "sppt_result"))
    stop("`result` must be returned by sppt().", call. = FALSE)
  if (!"sig_pvalue_dir" %in% names(result))
    stop("`result` has no p-values; run sppt() with ",
         "calculate_pvalues = TRUE.", call. = FALSE)
  rule <- match.arg(rule)
  null_count <- match.arg(null_count)
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1)
    stop("`level` must be a single numeric value in (0, 1).", call. = FALSE)
  if (!is.numeric(nsim) || length(nsim) != 1L || nsim < 99)
    stop("`nsim` must be a single integer >= 99.", call. = FALSE)
  if (!is.null(max_clusters) &&
      (!is.numeric(max_clusters) || length(max_clusters) != 1L ||
       is.na(max_clusters) || max_clusters < 1))
    stop("`max_clusters` must be NULL or a positive integer.", call. = FALSE)

  s <- attr(result, "sppt_summary")
  if (!is.null(s$correction) && s$correction != "none")
    warning("Units were flagged under a multiple testing correction, so ",
            "their null flagging rate is below alpha and the ceiling, ",
            "simulated at rate alpha, is conservative.", call. = FALSE)

  cluster_test(result, result$sig_pvalue_dir, s$alpha, rule = rule,
               direction = direction, level = level, null_count = null_count,
               max_clusters = if (!is.null(max_clusters))
                 as.integer(max_clusters),
               nsim = as.integer(nsim), seed = seed,
               base_name = s$base_name, test_name = s$test_name)
}

# The cluster test on any map of flags: `dir_obs` is 1 or -1 for a flagged
# unit (its direction), 0 for an unflagged eligible unit and NA for a unit
# that is not eligible. Shared by sppt_clusters(), sppt() and the first
# against last comparison of sppt_longitudinal().
cluster_test <- function(x, dir_obs, alpha, rule = "one_gap",
                         direction = TRUE, level = 0.05,
                         null_count = "fixed", max_clusters = NULL,
                         nsim = 999L, seed = NULL, base_name = NULL,
                         test_name = NULL) {
  eligible <- !is.na(dir_obs)
  n        <- length(dir_obs)
  n_elig   <- sum(eligible)

  # Pairs of units that may join a cluster: queen neighbours, plus
  # neighbours of neighbours under the one-gap rule. Built once on the full
  # geometry, so a gap may be any unit, including one empty in both
  # patterns.
  edges <- cluster_edges(x, rule)

  # Observed clusters
  flag_obs <- eligible & dir_obs != 0L
  obs <- label_clusters(flag_obs, if (direction) dir_obs else NULL,
                        edges, n)
  # With no cap, every number of clusters up to the observed number of
  # clusters of two or more units is tested; ceilings are computed for at
  # least 6, the range of the published reference values
  if (is.null(max_clusters))
    max_clusters <- max(6L, sum(obs$sizes >= 2L))
  max_clusters <- as.integer(max_clusters)

  # Null clusters: a share alpha of eligible units flagged at random (a
  # fixed number, or each unit independently), with a random sign when
  # clusters are directional.
  if (!is.null(seed)) set.seed(seed)
  elig_idx <- which(eligible)
  n_fp <- round(alpha * n_elig)
  null_sizes <- matrix(0L, nrow = nsim, ncol = max_clusters)
  for (b in seq_len(nsim)) {
    f <- logical(n)
    if (null_count == "fixed") {
      f[elig_idx[sample.int(n_elig, n_fp)]] <- TRUE
    } else {
      f[elig_idx[stats::runif(n_elig) < alpha]] <- TRUE
    }
    sg <- if (direction) {
      v <- integer(n)
      v[f] <- sample(c(-1L, 1L), sum(f), replace = TRUE)
      v
    } else NULL
    sz <- label_clusters(f, sg, edges, n)$sizes
    k <- min(length(sz), max_clusters)
    if (k > 0L) null_sizes[b, seq_len(k)] <- sz[seq_len(k)]
  }

  # Ceiling: smallest size s with P(k-th largest chance cluster >= s) <= level
  ceiling_k <- vapply(seq_len(max_clusters), function(k) {
    v <- null_sizes[, k]
    for (sz in seq_len(max(v) + 1L))
      if (mean(v >= sz) <= level) return(as.integer(sz))
    as.integer(max(v) + 1L)
  }, integer(1))
  # A single unit is not a cluster: where chance rarely forms k clusters at
  # all, the ceiling would otherwise fall to one unit
  ceiling_k <- pmax(ceiling_k, 2L)
  ceiling_df <- data.frame(n_clusters = seq_len(max_clusters),
                           min_size = ceiling_k)

  # Observed clusters, largest first
  n_obs <- length(obs$sizes)
  cl_dir <- vapply(seq_len(n_obs), function(j) {
    d <- unique(dir_obs[which(obs$membership == j)])
    if (length(d) > 1L) "mixed" else if (d == 1L) "test > base"
    else "base > test"
  }, character(1))
  clusters <- data.frame(cluster = seq_len(n_obs), size = obs$sizes,
                         direction = cl_dir,
                         exceeds = obs$sizes >= ceiling_k[1L],
                         stringsAsFactors = FALSE)

  k_test <- seq_len(min(n_obs, max_clusters))
  tests <- data.frame(
    k = k_test,
    observed = obs$sizes[k_test],
    ceiling = ceiling_k[k_test],
    exceeds = obs$sizes[k_test] >= ceiling_k[k_test],
    p_value = vapply(k_test, function(k)
      (1 + sum(null_sizes[, k] >= obs$sizes[k])) / (nsim + 1), numeric(1)))

  # Units in clusters beyond chance: the k largest clusters, for the largest
  # k such that the tests for 1, ..., k all hold. Stopping at the first
  # failure keeps a run of small clusters from counting when the ceiling
  # for a large k drops to two units only because chance seldom forms that
  # many clusters at all.
  ex <- tests$exceeds
  k_sig <- if (length(ex) && ex[1L]) which(c(!ex, TRUE))[1L] - 1L else 0L
  significant <- obs$membership
  significant[!is.na(significant) & significant > k_sig] <- NA_integer_

  structure(list(
    clusters    = clusters,
    membership  = obs$membership,
    significant = significant,
    ceiling     = ceiling_df,
    tests       = tests,
    settings    = list(rule = rule, direction = direction, alpha = alpha,
                       null_count = null_count,
                       level = level, nsim = nsim, n_units = n,
                       n_eligible = n_elig, n_flagged = sum(flag_obs),
                       n_significant = k_sig,
                       base_name = base_name, test_name = test_name)),
    class = "sppt_clusters")
}

# Console line for the clusters found by sppt() and the first against last
# comparison of sppt_longitudinal().
cluster_lines <- function(cs, base_name = NULL, test_name = NULL,
                          labels = NULL, label = "Clusters") {
  if (is.null(cs)) return("")
  if (is.null(labels))
    labels <- c(up = paste(test_name, ">", base_name),
                down = paste(base_name, ">", test_name))
  rule <- if (cs$rule == "one_gap") "one-gap rule" else "contiguity"
  txt <- if (cs$n_clusters == 0L) {
    sprintf(paste("cluster significance not achieved: none beyond chance",
                  "(largest %d units; a single cluster needs %d; %s)"),
            cs$largest, cs$ceiling, rule)
  } else {
    sprintf(paste("cluster significance achieved: %d beyond chance (%s):",
                  "%d units %s, %d units %s"),
            cs$n_clusters, rule, cs$n_up, labels[["up"]], cs$n_down,
            labels[["down"]])
  }
  paste0(field_lines(label, txt),
         if (isTRUE(cs$corrected)) field_lines("", paste(
           "flags are corrected, so the chance ceiling, simulated at",
           "alpha, is conservative")) else "")
}

# Summary of a cluster test for the console and the result attributes.
cluster_summary <- function(cl, dir_obs, corrected = FALSE) {
  sig <- cl$significant
  list(rule = cl$settings$rule, nsim = cl$settings$nsim,
       n_clusters = cl$settings$n_significant,
       n_up = sum(!is.na(sig) & dir_obs == 1L, na.rm = TRUE),
       n_down = sum(!is.na(sig) & dir_obs == -1L, na.rm = TRUE),
       largest = if (nrow(cl$clusters)) cl$clusters$size[1L] else 0L,
       ceiling = cl$ceiling$min_size[1L], corrected = corrected,
       needed = cl$ceiling$min_size,
       observed = cl$clusters$size[seq_len(min(nrow(cl$clusters),
                                                nrow(cl$ceiling)))],
       level = cl$settings$level)
}

# Console table of the cluster ceilings: for k = 1, 2, ..., the size that the
# k-th largest cluster must reach (chance reaches it in no more than a share
# `level` of draws), against the clusters on the map.
cluster_table_lines <- function(cs) {
  if (is.null(cs) || is.null(cs$needed)) return("")
  # Shown up to one past the clusters beyond chance (at least 6), in rows
  # of 8 to fit 70 columns
  K <- min(length(cs$needed), max(6L, cs$n_clusters + 1L))
  needed <- cs$needed[seq_len(K)]
  obs <- c(cs$observed, rep(NA_integer_, K))[seq_len(K)]
  cell <- function(x) formatC(ifelse(is.na(x), "-", as.character(x)),
                              width = 4)
  mark <- ifelse(!is.na(obs) & obs >= needed, "*", " ")
  lvl <- sprintf("p < %s", format(cs$level))
  pad <- strrep(" ", 19L)
  blocks <- split(seq_len(K), ceiling(seq_len(K) / 8))
  paste0(
    paste(vapply(seq_along(blocks), function(b) {
      j <- blocks[[b]]
      paste0(
        sprintf(if (b == 1L) "  %-14s : %-18s%s\n" else "%s%-18s%s\n",
                if (b == 1L) "Cluster sizes" else pad, "k-th largest",
                paste(cell(j), collapse = "")),
        sprintf("%s%-18s%s\n", pad, sprintf("needed (%s)", lvl),
                paste(cell(needed[j]), collapse = "")),
        sprintf("%s%-18s%s\n", pad, "observed",
                paste0(cell(obs[j]), collapse = "")),
        if (any(mark[j] == "*"))
          sprintf("%s%-18s%s\n", pad, "", paste(formatC(mark[j], width = 4),
                                                   collapse = "")) else "")
    }, character(1)), collapse = ""),
    if (K < length(cs$needed))
      field_lines("", sprintf("(%d numbers of clusters tested; the count stops at the first without *)",
                              length(cs$needed))) else "",
    field_lines("", paste(
      "k clusters are beyond chance when the k largest reach their sizes",
      "(*) for every number of clusters up to k; the rows are not",
      "adjusted for each other")))
}

# Cluster and arrangement tests need neighbours: polygons (queen
# contiguity) or lines such as street segments (segments that touch, at an
# intersection, are neighbours).
is_polygon_layer <- function(x) {
  gt <- unique(as.character(sf::st_geometry_type(x, by_geometry = TRUE)))
  all(gt %in% c("POLYGON", "MULTIPOLYGON"))
}

is_line_layer <- function(x) {
  gt <- unique(as.character(sf::st_geometry_type(x, by_geometry = TRUE)))
  all(gt %in% c("LINESTRING", "MULTILINESTRING"))
}

has_contiguity <- function(x) is_polygon_layer(x) || is_line_layer(x)

# Neighbours as an spdep "nb" list: queen contiguity for polygons; for
# lines, units that touch or cross.
unit_nb <- function(x) {
  # spdep's methods for "nb" objects (subset() among them) are registered
  # only once its namespace is loaded
  loadNamespace("spdep")
  if (is_polygon_layer(x)) return(spdep::poly2nb(x, queen = TRUE))
  g <- sf::st_geometry(x)
  hits <- sf::st_intersects(g, g)
  n <- length(g)
  nb <- lapply(seq_len(n), function(i) {
    j <- sort(setdiff(as.integer(hits[[i]]), i))
    if (length(j)) j else 0L
  })
  structure(nb, class = "nb", region.id = as.character(seq_len(n)),
            type = "touching lines", sym = TRUE)
}

#' @rdname sppt_clusters
#' @param x An object of class `sppt_clusters`.
#' @param ... Ignored.
#' @export
print.sppt_clusters <- function(x, ...) {
  st <- x$settings
  cat("\n", rule_line("="), "SPPT Cluster Test\n", rule_line("="), sep = "")
  cat(field_lines("Rule", paste0(
    if (st$rule == "one_gap") "one gap" else "contiguous",
    if (st$direction) ", within direction" else ", either direction")))
  cat(field_lines("Flagged units", sprintf("%d of %d eligible (alpha = %.3f)",
                                           st$n_flagged, st$n_eligible,
                                           st$alpha)))
  cat(field_lines("Null draws", sprintf(
    "%d (%s); ceiling at level %.2f", st$nsim,
    if (st$null_count == "fixed") "fixed share flagged" else "binomial flags",
    st$level)))
  cat(rule_line("-"))
  if (nrow(x$tests) == 0L) {
    cat("  No flagged units form a cluster.\n")
  } else {
    n_show <- min(nrow(x$tests), max(6L, st$n_significant + 1L))
    cat("  k   k-th largest   ceiling   p-value\n")
    for (i in seq_len(n_show))
      cat(sprintf("  %-3d %12d %9d   %7.4f%s\n", x$tests$k[i],
                  x$tests$observed[i], x$tests$ceiling[i],
                  x$tests$p_value[i],
                  if (x$tests$exceeds[i]) "  *" else ""))
    if (n_show < nrow(x$tests))
      cat(sprintf("  ... %d more rows in x$tests\n", nrow(x$tests) - n_show))
    cat(field_lines("", paste(
      "* the k-th largest cluster reaches the ceiling, which chance",
      "does in no more than the stated share of draws; the clusters",
      "beyond chance are the k largest up to the first k without *")))
    cat(field_lines("Beyond chance", if (st$n_significant > 0L)
      sprintf("cluster significance achieved: %d clusters, %d units",
              st$n_significant, sum(!is.na(x$significant))) else
        "cluster significance not achieved"))
    big <- x$clusters[x$clusters$exceeds, , drop = FALSE]
    if (nrow(big) > 0L)
      cat(field_lines("Above ceiling", paste(
        sprintf("%d units (%s)", big$size, big$direction), collapse = "; ")))
  }
  cat(rule_line("="), "\n", sep = "")
  invisible(x)
}

# -- Internal helpers ---------------------------------------------------------

# Unit pairs (i < j) that may join a cluster under the given rule.
cluster_edges <- function(x, rule) {
  nb <- unit_nb(x)
  n  <- length(nb)
  from <- rep(seq_len(n), lengths(nb))
  to   <- unlist(nb, use.names = FALSE)
  ok   <- to > 0L
  A <- Matrix::sparseMatrix(i = from[ok], j = to[ok], x = 1, dims = c(n, n))
  A <- ((A + Matrix::t(A)) > 0) * 1
  R <- if (rule == "one_gap") ((A + A %*% A) > 0) * 1 else A
  R <- Matrix::triu(R, k = 1)
  R <- methods::as(R, "TsparseMatrix")
  list(i = R@i + 1L, j = R@j + 1L)
}

# Connected components of the flagged units (union-find over the edges
# whose two ends are both flagged, and of the same sign if `sgn` is given).
# Returns cluster sizes, largest first, and the cluster of each unit.
label_clusters <- function(flag, sgn, edges, n) {
  membership <- rep(NA_integer_, n)
  if (!any(flag)) return(list(sizes = integer(0), membership = membership))
  ok <- flag[edges$i] & flag[edges$j]
  if (!is.null(sgn)) ok <- ok & sgn[edges$i] == sgn[edges$j]
  ei <- edges$i[ok]
  ej <- edges$j[ok]
  parent <- seq_len(n)
  find <- function(v) {
    while (parent[v] != v) {
      parent[v] <<- parent[parent[v]]
      v <- parent[v]
    }
    v
  }
  for (k in seq_along(ei)) {
    a <- find(ei[k])
    b <- find(ej[k])
    if (a != b) parent[a] <- b
  }
  units <- which(flag)
  roots <- vapply(units, find, integer(1))
  sizes <- table(roots)
  ord   <- order(-as.integer(sizes), as.integer(names(sizes)))
  roots_sorted <- as.integer(names(sizes))[ord]
  membership[units] <- match(roots, roots_sorted)
  list(sizes = as.integer(sizes)[ord], membership = membership)
}
