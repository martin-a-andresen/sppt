#' Series SPPT: one exact test per unit over all periods
#'
#' @description
#' Tests, for each unit, whether its share of the study area's events stayed
#' constant across all `T` periods, with one test that uses every period at
#' once instead of `T - 1` comparisons with a base period. No period is
#' privileged, so an unusual first year does not enter every comparison.
#'
#' Given the unit's total over the series, \eqn{n_i}, and the study area's
#' totals by period, \eqn{N_1, \dots, N_T}, the unit's counts by period
#' follow a multivariate hypergeometric distribution under a constant
#' share: its \eqn{n_i} events are a random draw, without replacement, from
#' the study area's events labelled by period. This is the exact
#' conditional null of the unit-by-period 2 x T table (the unit against the
#' rest of the study area), and with `T = 2` it is the permutation test of
#' [sppt()] on shares (SPPT-p; Andresen 2027).
#'
#' With `compare = "counts"` the null is a constant count instead: given the
#' unit's total, its counts are multinomial with equal probability in every
#' period, whatever the study area's totals do. With `T = 2` this is the
#' count test of [sppt()] (`compare = "counts"`). A unit that follows a
#' study-area change, such as a crime drop, is classed by that change in
#' counts but not in shares, so running both shows where counts changed and
#' whether that change differed from the study area's. The statistics,
#' classes, cluster test, corrections and map are the same; the contrast
#' scores are then ordinary orthonormal polynomials in period.
#'
#' @details
#' **Statistics.** With expected counts \eqn{E_t = n_i q_t}, where
#' \eqn{q_t = N_t / N} and \eqn{N = \sum_t N_t}, the omnibus statistic is
#' \deqn{Q = \frac{N - 1}{n_i (N - n_i)} \sum_t \frac{(n_{it} - E_t)^2}{q_t},}
#' the Pearson statistic of the 2 x T table scaled by \eqn{(N - 1)/N}, on
#' \eqn{T - 1} degrees of freedom. It partitions exactly into a linear
#' contrast \eqn{Z_1} (1 df), a quadratic contrast \eqn{Z_2} (1 df) and a
#' residual \eqn{Q - Z_1^2 - Z_2^2} (\eqn{T - 3} df). The contrast scores
#' are orthonormal polynomials in period under the weights \eqn{q_t}
#' (Gram-Schmidt on 1, \eqn{t}, \eqn{t^2}), not under equal weights, so that
#' \eqn{Z_1} and \eqn{Z_2} are uncorrelated with unit variance under the
#' null whatever the study-area totals do. The linear contrast is the
#' Cochran-Armitage trend test of the 2 x T table. A fifth statistic, the
#' largest absolute standardized residual of any one period, \eqn{M}, gives
#' the simultaneous band for plotting a unit's series
#' ([plot.sppt_series()]).
#'
#' **Reported test.** The omnibus p-value (`p_omnibus`) is the test of
#' whether the unit's share changed at all. The linear contrast is the test
#' of a trend: it concentrates the evidence for a gradual change on one
#' degree of freedom, so it can be significant when the omnibus is not.
#' The band describes; it is not a second test of the unit.
#'
#' **p-values.** Linear and quadratic contrasts are two-sided (by
#' \eqn{|Z|}); \eqn{Q}, the residual and \eqn{M} are upper-tailed. The exact
#' p-value is the null probability of a statistic at least as large as
#' observed; the mid-p value counts arrangements with the same value of the
#' statistic as observed at half weight (Lancaster 1961). With
#' `pvalue_type = "auto"` (default), mid-p values are used without a
#' multiple testing correction and exact p-values with one, as in [sppt()].
#' Both are returned. Units with the same total share one null
#' distribution, which is computed once.
#'
#' **Routes.** With `route = "auto"` (default) the null is enumerated
#' exactly when its support, at most \eqn{\binom{n_i + T - 1}{T - 1}}
#' arrangements, has no more than `max_support` points. With few periods
#' every unit is enumerated; with 23 periods exact enumeration reaches
#' totals of about 5. Above that, the null is simulated by `R` multivariate
#' hypergeometric draws, with the bounded Monte Carlo p-values
#' \eqn{(1 + r_{\ge})/(R + 1)} (exact) and
#' \eqn{(0.5 + r_{>} + 0.5 r_{=})/(R + 1)} (mid), where \eqn{r_{\ge}},
#' \eqn{r_{>}} and \eqn{r_{=}} count the draws with a statistic at least
#' as large as, larger than and equal to the observed one. In busy units,
#' where the asymptotic distributions hold, they replace the simulation for
#' p-values: the normal distribution for the two contrasts from a total of
#' `asymptotic["contrast"]` events (default 50), and the chi-square
#' distribution for the omnibus (\eqn{T - 1} df) and the residual
#' (\eqn{T - 3} df) from `asymptotic["omnibus"]` (default 500), without a
#' correction only. The simultaneous band has no usable asymptotic form at
#' these totals and is always simulated. The defaults come from size
#' checks under the totals of Vancouver, where the chi-square is liberal
#' below a few hundred events when the totals decline steeply over the
#' series, and the normal holds from small totals. Steeply declining totals
#' are close to the worst case for the chi-square, so flatter totals should
#' be no worse; with unusual totals (a sharp one-period shock, for example),
#' `asymptotic = FALSE` keeps exact or simulated p-values throughout.
#' `route = "exact"` or
#' `"monte_carlo"` forces one route for every unit and statistic. The
#' route of each unit's omnibus p-value is recorded.
#'
#' **Multiple testing.** No correction is applied by default. `correction`
#' applies a method of [stats::p.adjust()] to one p-value per tested unit,
#' the combined p-value `p_combined` (reported with or without a
#' correction), in `p_combined_adj`. The combined statistic is the smaller of
#' the omnibus and the linear contrast p-values (read from the chi-square
#' and normal references), and its p-value is the null probability of a
#' combined statistic at least as extreme, from the same exact or simulated
#' null as the other statistics, so it is valid whatever the accuracy of
#' those references. The omnibus alone has little power against a falling
#' share when the study area's totals fall steeply, because a falling share
#' moves a unit's events into the busy early periods; the linear contrast
#' does not have this weakness, and the combined p-value keeps the power of
#' both at the cost of one test per unit. Under a correction, the Monte Carlo
#' floor \eqn{1/(R + 1)} can stop units from passing the smallest threshold
#' of the procedure (\eqn{\alpha/m} for `"BH"`, \eqn{\alpha/(m H_m)} for
#' `"BY"`, with \eqn{m} tests). Units at the floor are therefore simulated
#' again, with ten times as many draws at each step, until they leave the
#' floor or the floor is below that threshold (at most `R_max` draws).
#' The chi-square is not used under a correction, because its relative
#' error is largest in the far tail.
#'
#' **Classification.** Each tested unit gets the first class that applies:
#' \describe{
#'   \item{`"episode"`}{The omnibus and the band are significant and one
#'     period, `episode_period`, carries at least `episode_share` (default
#'     0.6) of the omnibus statistic (`max_share`). It is read first because
#'     a single unusual period also loads on the linear and quadratic
#'     contrasts.}
#'   \item{`"peak"`, `"dip"`}{The quadratic contrast is significant, the
#'     fitted curve (the linear and quadratic parts together, on the scale of
#'     the unit's share) turns at a period strictly inside the series,
#'     reported in `turning_period`. When the linear contrast is also
#'     significant, the share in the turning period must also be
#'     significantly above (peak) or below (dip) the shares in both the
#'     first and the last period, by the two-period test of [sppt()]. The
#'     turn need not be in the middle. Without the last condition a curved
#'     trend, such as a rise that flattens, would be read as a peak, because
#'     its fitted quadratic also turns inside the series.}
#'   \item{`"increasing"`, `"decreasing"`}{The unit's share rises or falls:
#'     a significant linear contrast, or a significant quadratic contrast
#'     that is not a peak or dip (its turn is outside the series, or the
#'     turn does not show in the data). With a significant quadratic contrast,
#'     `curve` is `"flattening"` (the change slows, as in a logarithmic or
#'     inverse shape) or `"steepening"` (the change speeds up); otherwise
#'     `"linear"`.}
#'   \item{`"volatile"`}{Stable but volatile: the omnibus is significant,
#'     but none of the above. The share moves more from period to period
#'     than chance allows, with no direction. Events that come in bunches
#'     (several reports of one incident, repeat victims) can also produce
#'     this.}
#'   \item{`"stable"`}{None of the above.}
#'   \item{`"no events"`}{Zero events in every period; not tested.}
#' }
#' Each part is read at `alpha`, uncorrected. Under a correction, only units
#' whose adjusted combined p-value is at most `alpha` are classified; other
#' units are `"stable"`. The classes describe the series; a quadratic fits
#' some shapes poorly, so check them against [plot.sppt_series()]. Known
#' misreadings: peaks and dips are missed when the first or last period
#' holds few of the unit's events, because the two-period test then has
#' little power (they are read as curved trends); a short bump followed by a
#' long flat stretch can be read as a trend; and the turning period of an
#' asymmetric peak or dip lies toward the middle of the series.
#' Because the classes are read from several uncorrected tests, about 15 per
#' cent of units with a constant share get a class other than `"stable"` at
#' `alpha = 0.05` in simulations under Vancouver's burglary totals.
#'
#' With `trend_type = "linear"`, only the linear contrast is read as a
#' trend: peaks, dips and curved trends are not classed, and units with a
#' significant omnibus and no linear trend or episode are stable but
#' volatile.
#'
#' **Clusters.** With `clusters = TRUE` and polygon or line geometry, the
#' cluster test of [sppt()] (Andresen 2027) is run on the map of classes:
#' increasing units against decreasing units, with every other tested unit
#' unflagged. Clusters of increasing units, and of decreasing units, larger
#' than chance would form are outlined on the map (solid and dashed) and
#' recorded in `trend_cluster`. The test's chance ceiling flags a share
#' `alpha` of units at random; in simulations under Vancouver's burglary
#' totals with a constant share, about that share of units was classed
#' increasing or decreasing. Under a correction fewer are, so the ceiling is
#' conservative.
#'
#' **Scope.** The test is on shares: a change shared proportionally by the
#' whole study area leaves every share unchanged and is not detected. The
#' study area's totals by period are returned with the result.
#'
#' @param data An `sf` object or data frame with one row per unit.
#' @param group_col Column with unit ids.
#' @param count_col At least two count columns, one per period, in time
#'   order.
#' @param alpha Significance level for the classification. Default 0.05.
#' @param pvalue_type `"auto"` (default), `"mid"` or `"exact"`: the p-values
#'   used for the classification and the correction. `"auto"` uses mid-p
#'   values without a correction and exact p-values with one.
#' @param correction Multiple testing correction of the combined p-values: a
#'   method of [stats::p.adjust()] (`"BY"`, `"BH"`, `"bonferroni"`,
#'   `"holm"`, `"hochberg"`, `"hommel"`) or `"none"` (default).
#' @param route `"auto"` (default), `"exact"` or `"monte_carlo"`. See
#'   Details.
#' @param asymptotic Unit totals from which `route = "auto"` uses the normal
#'   distribution for the contrasts and the chi-square for the omnibus and
#'   the residual: a vector `c(contrast = 50, omnibus = 500)` (default).
#'   `NULL` or `FALSE` turns the asymptotic p-values off.
#' @param max_support Largest null support enumerated exactly under
#'   `route = "auto"`. Default 2e5.
#' @param episode_share Smallest share of the omnibus statistic carried by
#'   the period of the largest standardized residual for a unit with a
#'   significant band to be called an episode. Default 0.6. `NULL` turns
#'   the step off.
#' @param R Monte Carlo draws per distinct unit total. Default 9999.
#' @param R_max Most draws per unit total when refining p-values at the
#'   Monte Carlo floor under a correction. Default 1e7.
#' @param jenks `"optimal"` (default) to choose the number of Jenks classes
#'   of the first period's count by the goodness of variance fit (GVF)
#'   stopping rule, or an integer of at least 2 to fix it, as in
#'   [sppt_longitudinal()].
#' @param jenks_gvf_threshold Numeric in (0, 1). With `jenks = "optimal"`,
#'   classes are added until the GVF improves by less than this. Default
#'   0.05.
#' @param seed Optional random seed for the Monte Carlo route.
#' @param prefix Prefix for the output columns. `NULL` (default) derives it
#'   from `count_col`, for example `"BNER_"`.
#' @param trend_type `"quadratic"` (default) or `"linear"`: the trends
#'   read in the classification, as in [sppt_longitudinal()]. With
#'   `"linear"` only the linear contrast gives a trend, so there are no
#'   curved trends, peaks or dips; the omnibus and band tests are unchanged.
#' @param clusters Logical. Run the cluster test of [sppt()] on the map of
#'   increasing and decreasing units (needs an `sf` object with polygons or
#'   lines). Default `TRUE`.
#' @param cluster_rule `"one_gap"` (default) or `"contiguous"`: which units
#'   can join a cluster, as in [sppt()].
#' @param cluster_nsim Integer. Null draws for the cluster test. Default
#'   `999`.
#' @param create_maps Logical. Draw and print the map of classes (an `sf`
#'   object only). Default `TRUE`. The map is stored in
#'   `attr(x, "sppt_maps")`; redraw it with [sppt_map()] or
#'   `plot(x, "class")`.
#' @param compare `"shares"` (default): test whether each unit's share of the
#'   study area's events stayed constant. `"counts"`: test whether its count
#'   stayed constant (equal probability in every period, given its total),
#'   as `compare` in [sppt()].
#' @param verbose Print the summary. Default `TRUE`.
#' @return The input with, for each unit (columns prefixed): `n` (events
#'   over the series), `route` (of the omnibus p-value: `"exact"`,
#'   `"monte_carlo"` or `"chisq"`), `Q`, `z_linear`, `z_quadratic`,
#'   `max_resid`, `max_period`, `max_share` (the share of the omnibus
#'   statistic in `max_period`), exact and mid p-values for the omnibus,
#'   linear, quadratic, residual and maximum statistics (`p_omnibus`,
#'   `p_omnibus_mid`, ...), the combined p-value (`p_combined`,
#'   `p_combined_mid`) and `p_combined_adj` (with a correction only), the
#'   simultaneous band critical value `band_crit` (the 1 - `alpha` quantile
#'   of \eqn{M} under the null), `category`, `curve`, `turning_period`,
#'   `episode_period`, and the Jenks class of the first period's count
#'   (`jenks_level`, `jenks_min`, `jenks_max`, `baseline_interval`), as in
#'   [sppt_longitudinal()], and, with the cluster test, `trend_cluster`
#'   (the cluster beyond chance a unit belongs to, `NA` otherwise). The
#'   table of classes by Jenks class is in the
#'   `"series"` attribute (`class_by_jenks`) and is printed.
#'   Attributes: `"series"` with the study-area totals, \eqn{q}, the
#'   contrast scores, the settings and the cluster test
#'   (`trend_clusters`), `"std_residuals"`, the units-by-periods matrix of
#'   standardized residuals, and, with `create_maps = TRUE`, `"sppt_maps"`.
#' @references
#' Andresen, M.A. (2027). Properties of the spatial point pattern test:
#' Unit-level performance, error geography, and cluster-level inference
#' across scales. *Journal of Criminal Justice*, 108, Article 102802.
#' \doi{10.1016/j.jcrimjus.2026.102802}
#'
#' Lancaster, H.O. (1961). Significance tests in discrete distributions.
#' *Journal of the American Statistical Association*, 56(294), 223-234.
#' @seealso [sppt_longitudinal()], [sppt()]
#' @examples
#' # Census tracts over ten years (fewer Monte Carlo draws to keep the
#' # example quick; keep the default R for real analyses)
#' o <- sppt_series(vancouver_ct, group_col = "id",
#'                   count_col = paste0("BNER", 2016:2025), R = 999, seed = 1,
#'                   create_maps = FALSE)
#' head(o[, c("id", "BNER_n", "BNER_category", "BNER_p_omnibus_mid")])
#' plot(o, max_units = 4)
#' plot(o, "class")
#' @export
sppt_series <- function(data, group_col = "group", count_col,
                         compare = c("shares", "counts"),
                         alpha = 0.05,
                         pvalue_type = c("auto", "mid", "exact"),
                         correction = "none",
                         route = c("auto", "exact", "monte_carlo"),
                         asymptotic = c(contrast = 50, omnibus = 500),
                         trend_type = c("quadratic", "linear"),
                         episode_share = 0.6,
                         max_support = 2e5, R = 9999L, R_max = 1e7,
                         jenks = "optimal", jenks_gvf_threshold = 0.05,
                         clusters = TRUE,
                         cluster_rule = c("one_gap", "contiguous"),
                         cluster_nsim = 999L, create_maps = TRUE,
                         seed = NULL, prefix = NULL, verbose = TRUE) {
  pvalue_type  <- match.arg(pvalue_type)
  route        <- match.arg(route)
  compare      <- match.arg(compare)
  trend_type   <- match.arg(trend_type)
  cluster_rule <- match.arg(cluster_rule)
  for (a in c("clusters", "create_maps")) {
    v <- get(a)
    if (!is.logical(v) || length(v) != 1L || is.na(v))
      stop("`", a, "` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(cluster_nsim) || length(cluster_nsim) != 1L ||
      cluster_nsim < 99L)
    stop("`cluster_nsim` must be a single integer >= 99.", call. = FALSE)
  cluster_nsim <- as.integer(cluster_nsim)
  if (!is.data.frame(data)) stop("`data` must be a data frame or sf object.",
                                 call. = FALSE)
  if (!group_col %in% names(data))
    stop("`group_col` '", group_col, "' not found.", call. = FALSE)
  if (length(count_col) < 2L)
    stop("`count_col` must name at least 2 periods.", call. = FALSE)
  miss <- setdiff(count_col, names(data))
  if (length(miss))
    stop("Count columns not found: ", paste(miss, collapse = ", "),
         call. = FALSE)
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1)
    stop("`alpha` must be a single number in (0, 1).", call. = FALSE)
  valid_corrections <- c("none", "BY", "BH", "bonferroni", "holm",
                         "hochberg", "hommel")
  if (!is.character(correction) || length(correction) != 1L ||
      !correction %in% valid_corrections)
    stop("`correction` must be one of: ",
         paste(valid_corrections, collapse = ", "), ".", call. = FALSE)
  if (!identical(jenks, "optimal") &&
      !(is.numeric(jenks) && length(jenks) == 1L && jenks >= 2 &&
        jenks == round(jenks)))
    stop("`jenks` must be \"optimal\" or an integer >= 2.", call. = FALSE)
  if (!is.numeric(jenks_gvf_threshold) || jenks_gvf_threshold <= 0 ||
      jenks_gvf_threshold >= 1)
    stop("`jenks_gvf_threshold` must be numeric in (0, 1).", call. = FALSE)
  R <- as.integer(R)
  if (is.na(R) || R < 99L) stop("`R` must be at least 99.", call. = FALSE)
  if (!is.numeric(R_max) || length(R_max) != 1L || is.na(R_max) || R_max < R)
    stop("`R_max` must be a single number at least `R`.", call. = FALSE)
  asym <- omnibus_asymptotic(asymptotic)
  if (!is.null(episode_share) &&
      (!is.numeric(episode_share) || length(episode_share) != 1L ||
       is.na(episode_share) || episode_share <= 0 || episode_share > 1))
    stop("`episode_share` must be NULL or a single number in (0, 1].",
         call. = FALSE)
  p_type <- if (pvalue_type == "auto")
    (if (correction == "none") "mid" else "exact") else pvalue_type
  if (correction != "none" && p_type == "mid")
    warning("Mid-p values are not guaranteed to be valid, so the ",
            "correction's error control is not guaranteed; use ",
            "pvalue_type = \"auto\" or \"exact\" with a correction.",
            call. = FALSE)

  df <- if (inherits(data, "sf")) sf::st_drop_geometry(data) else data
  C  <- as.matrix(df[, count_col, drop = FALSE])
  storage.mode(C) <- "double"
  if (anyNA(C) || any(C < 0) || any(abs(C - round(C)) > 1e-8))
    stop("Counts must be non-negative whole numbers with no missing values.",
         call. = FALSE)
  C <- round(C)
  Nt <- colSums(C)
  if (any(Nt == 0))
    stop("Period(s) with no events in the study area: ",
         paste(count_col[Nt == 0], collapse = ", "), ".", call. = FALSE)
  if (compare == "counts") attr(Nt, "counts") <- TRUE

  if (is.null(prefix)) {
    stem   <- gsub("[0-9]+$", "", count_col[1])
    prefix <- if (nchar(stem) > 0) paste0(stem, "_") else ""
  } else if (nchar(prefix) > 0 && !endsWith(prefix, "_")) {
    prefix <- paste0(prefix, "_")
  }

  if (!is.null(seed)) set.seed(seed)
  res <- omnibus_core(C, Nt, alpha = alpha, p_type = p_type,
                      correction = correction, route = route,
                      asymptotic = asym, episode_share = episode_share,
                      max_support = max_support, R = R,
                      R_max = R_max, quadratic = trend_type == "quadratic",
                      verbose = verbose)

  tab <- res$table
  names(tab) <- paste0(prefix, names(tab))
  tab[[paste0(prefix, "max_period")]] <-
    count_col[tab[[paste0(prefix, "max_period")]]]
  tab[[paste0(prefix, "episode_period")]] <-
    count_col[tab[[paste0(prefix, "episode_period")]]]
  tab[[paste0(prefix, "turning_period")]] <-
    count_col[tab[[paste0(prefix, "turning_period")]]]
  # Jenks classes of the first period's count, as in sppt_longitudinal():
  # the trajectories start there
  x1 <- C[, 1L]
  jk <- if (identical(jenks, "optimal"))
    compute_jenks_k(x1, k_max = 20, gvf_thresh = jenks_gvf_threshold)
  else as.integer(jenks)
  brks <- jenks_breaks(x1, jk)
  lvl  <- as.integer(cut(x1, breaks = brks, labels = seq_len(length(brks) - 1),
                         include.lowest = TRUE))
  labs <- sprintf("[%.0f, %.0f]", brks[-length(brks)], brks[-1])
  tab[[paste0(prefix, "jenks_level")]] <- lvl
  tab[[paste0(prefix, "jenks_min")]]   <- brks[lvl]
  tab[[paste0(prefix, "jenks_max")]]   <- brks[lvl + 1L]
  tab[[paste0(prefix, "baseline_interval")]] <-
    factor(lvl, levels = seq_len(length(brks) - 1L), labels = labs)
  jt <- class_by_jenks(tab[[paste0(prefix, "category")]],
                       tab[[paste0(prefix, "curve")]],
                       tab[[paste0(prefix, "baseline_interval")]], x1,
                       quadratic = trend_type == "quadratic")

  # Clusters of increasing and of decreasing units beyond chance, with the
  # one-gap cluster test of sppt()
  tc <- if (clusters)
    trend_clusters(data, tab[[paste0(prefix, "category")]], alpha,
                   rule = cluster_rule, nsim = cluster_nsim,
                   corrected = correction != "none")
  if (!is.null(tc$cluster_id))
    tab[[paste0(prefix, "trend_cluster")]] <- tc$cluster_id

  out <- data
  for (nm in names(tab)) out[[nm]] <- tab[[nm]]
  if (inherits(data, "sf")) out <- sf::st_sf(out)

  info <- res$info
  info$periods     <- count_col
  info$prefix      <- prefix
  info$group_col   <- group_col
  info$pvalue_type <- pvalue_type
  info$trend_type  <- trend_type
  info$compare     <- compare
  info$jenks_k <- jk
  info$jenks_breaks <- brks
  info$class_by_jenks <- jt
  info$trend_clusters <- if (!is.null(tc))
    tc[intersect(names(tc), c("summary", "note"))]
  attr(out, "series") <- info
  sr <- res$std_residuals
  dimnames(sr) <- list(as.character(df[[group_col]]), count_col)
  attr(out, "std_residuals") <- sr
  class(out) <- c("sppt_series", class(out))
  if (verbose) print(out)
  if (create_maps) {
    if (inherits(out, "sf")) {
      maps <- tryCatch(build_maps_series(out), error = function(e) {
        message("Could not create the map: ", conditionMessage(e))
        NULL
      })
      if (!is.null(maps)) {
        attr(out, "sppt_maps") <- maps
        for (m in maps) print(m)
      }
    } else if (verbose) {
      message("No map: `data` is not an sf object.")
    }
  }
  invisible(out)
}

# ---------------------------------------------------------------------------
# Core computations (base R only, so they can be checked on their own)
# ---------------------------------------------------------------------------

# Validated asymptotic cutoffs: c(contrast, omnibus); Inf turns a route off.
omnibus_asymptotic <- function(a) {
  if (is.null(a) || isFALSE(a)) return(c(contrast = Inf, omnibus = Inf))
  if (!is.numeric(a) || length(a) != 2L || anyNA(a) || any(a < 1))
    stop("`asymptotic` must be NULL, FALSE or two totals, ",
         "c(contrast = 50, omnibus = 500).", call. = FALSE)
  if (!is.null(names(a))) {
    if (!setequal(names(a), c("contrast", "omnibus")))
      stop("`asymptotic` names must be \"contrast\" and \"omnibus\".",
           call. = FALSE)
    a <- a[c("contrast", "omnibus")]
  }
  stats::setNames(as.numeric(a), c("contrast", "omnibus"))
}

# The null of a constant share (multivariate hypergeometric given the
# period totals) or, when Nt carries attribute "counts", of a constant count
# (multinomial with equal probabilities, the limit of an infinite study
# area). q: the expected share of the unit's events in each period; s2: the
# variance factor, so that Var(x_t) = s2 q_t (1 - q_t).
om_counts <- function(Nt) isTRUE(attr(Nt, "counts"))
om_q <- function(Nt) {
  T_ <- length(Nt)
  if (om_counts(Nt)) rep(1 / T_, T_) else as.vector(Nt) / sum(Nt)
}
om_s2 <- function(n, Nt) {
  if (om_counts(Nt)) return(n)
  N <- sum(Nt)
  n * (N - n) / (N - 1)
}

# Polynomial scores in period, orthonormal under the weights q: columns phi1
# (linear) and phi2 (quadratic), with sum(q * phi) = 0, sum(q * phi^2) = 1
# and sum(q * phi1 * phi2) = 0. The leading coefficient of each is positive.
omnibus_basis <- function(q) {
  T_ <- length(q)
  tt <- seq_len(T_)
  ip <- function(a, b) sum(q * a * b)
  g  <- list(rep(1, T_))
  raw <- list(tt, tt^2)
  for (k in seq_len(min(2L, T_ - 1L))) {
    v <- raw[[k]]
    for (u in g) v <- v - ip(v, u) / ip(u, u) * u
    g[[k + 1L]] <- v / sqrt(ip(v, v))
  }
  B <- matrix(NA_real_, T_, 2L, dimnames = list(NULL, c("linear", "quadratic")))
  for (k in seq_len(min(2L, T_ - 1L))) B[, k] <- g[[k + 1L]]
  B
}

# Statistics for a matrix X of arrangements (rows) of a unit with total n.
omnibus_stats <- function(X, n, Nt, B) {
  q  <- om_q(Nt); T_ <- length(Nt)
  s2 <- om_s2(n, Nt)
  D  <- sweep(X, 2L, n * q)
  if (s2 <= 0) {
    z <- rep(0, nrow(X))
    return(list(Q = z, Z1 = z, Z2 = if (T_ >= 3) z else NA * z,
                Res = if (T_ >= 4) z else NA * z, M = z,
                Mper = rep(1L, nrow(X)), Msh = z, Sc = z,
                Sr = matrix(0, nrow(X), T_)))
  }
  Q  <- as.vector((D^2) %*% (1 / q)) / s2
  Z1 <- as.vector(D %*% B[, 1L]) / sqrt(s2)
  Z2 <- if (T_ >= 3) as.vector(D %*% B[, 2L]) / sqrt(s2) else rep(NA_real_, nrow(X))
  Res <- if (T_ >= 4) pmax(Q - Z1^2 - Z2^2, 0) else rep(NA_real_, nrow(X))
  sdt <- sqrt(s2 * q * (1 - q))
  Sr  <- sweep(D, 2L, sdt, "/")
  A   <- abs(Sr)
  Mper <- max.col(A, ties.method = "first")
  M   <- A[cbind(seq_len(nrow(A)), Mper)]
  P   <- sweep(D^2, 2L, q, "/")                # Pearson components
  Msh <- P[cbind(seq_len(nrow(P)), Mper)] / pmax(rowSums(P), 1e-300)
  list(Q = Q, Z1 = Z1, Z2 = Z2, Res = Res, M = M, Mper = Mper,
       Msh = Msh, Sc = omnibus_combined(Q, Z1, T_), Sr = Sr)
}

# Combined statistic for the corrected test: the larger of -log p of the
# omnibus (chi-square reference, T - 1 df) and of the linear contrast
# (normal reference, two-sided). The references only order the outcomes;
# the p-value of the combined statistic is taken from the exact or
# simulated null, so it is valid whatever their accuracy.
omnibus_combined <- function(Q, Z1, T_) {
  lq <- stats::pchisq(Q, T_ - 1, lower.tail = FALSE, log.p = TRUE)
  ll <- log(2) + stats::pnorm(-abs(Z1), log.p = TRUE)
  pmax(-lq, -ll)
}

# The combined statistic alone, for the refinement draws.
omnibus_Sc <- function(X, n, Nt, B) {
  q  <- om_q(Nt)
  s2 <- om_s2(n, Nt)
  D <- sweep(X, 2L, n * q)
  Q  <- as.vector((D^2) %*% (1 / q)) / s2
  Z1 <- as.vector(D %*% B[, 1L]) / sqrt(s2)
  omnibus_combined(Q, Z1, length(Nt))
}

# The omnibus statistic alone, for the refinement draws.
omnibus_Q <- function(X, n, Nt) {
  q  <- om_q(Nt)
  s2 <- om_s2(n, Nt)
  D <- sweep(X, 2L, n * q)
  as.vector((D^2) %*% (1 / q)) / s2
}

# All arrangements of n events over T periods with x_t <= Nt[t], and their
# multivariate hypergeometric probabilities. Support size, before the upper
# bounds, is choose(n + T - 1, T - 1).
omnibus_support <- function(n, Nt) {
  T_ <- length(Nt)
  if (n == 0) return(list(X = matrix(0, 1, T_), w = 1))
  if (T_ == 1L) return(list(X = matrix(n, 1, 1), w = 1))
  bars <- utils::combn(n + T_ - 1, T_ - 1)
  bars <- if (is.matrix(bars)) t(bars) else matrix(bars, ncol = T_ - 1)
  X <- cbind(bars, n + T_) - cbind(0, bars) - 1
  if (om_counts(Nt)) {                       # multinomial, equal probabilities
    lw <- lfactorial(n) - rowSums(lfactorial(X)) - n * log(T_)
    return(list(X = X, w = exp(lw)))
  }
  ok <- apply(X <= rep(Nt, each = nrow(X)), 1L, all)
  X <- X[ok, , drop = FALSE]
  L <- matrix(lchoose(rep(Nt, each = nrow(X)), X), nrow(X))
  lw <- rowSums(L) - lchoose(sum(Nt), n)
  list(X = X, w = exp(lw))
}

# R multivariate hypergeometric draws of n events over the periods.
omnibus_draws <- function(n, Nt, R) {
  T_ <- length(Nt)
  if (om_counts(Nt))                         # multinomial, equal probabilities
    return(t(stats::rmultinom(R, n, rep(1 / T_, T_))))
  X <- matrix(0, R, T_)
  rem_n <- rep(n, R)
  rem_N <- sum(Nt)
  for (t in seq_len(T_ - 1L)) {
    rem_N <- rem_N - Nt[t]
    X[, t] <- stats::rhyper(R, Nt[t], rem_N, rem_n)
    rem_n <- rem_n - X[, t]
  }
  X[, T_] <- rem_n
  X
}

# Upper-tail exact and mid p-values of observed values obs against a null
# given by values v with weights w (summing to 1).
omnibus_tail <- function(v, w, obs) {
  out <- list(exact = rep(NA_real_, length(obs)), mid = rep(NA_real_, length(obs)))
  ok <- !is.na(obs)
  if (!any(ok) || all(is.na(v))) return(out)
  o <- order(v); v <- v[o]; w <- w[o]
  ge <- rev(cumsum(rev(w)))                 # P(V >= v[k])
  tol <- 1e-9 * pmax(1, abs(obs[ok]))
  k_lo <- findInterval(obs[ok] - tol, v, left.open = TRUE) + 1L  # first v >= obs - tol
  k_hi <- findInterval(obs[ok] + tol, v) + 1L                    # first v > obs + tol
  p_ge <- ifelse(k_lo > length(v), 0, ge[pmin(k_lo, length(v))])
  p_gt <- ifelse(k_hi > length(v), 0, ge[pmin(k_hi, length(v))])
  out$exact[ok] <- pmin(p_ge, 1)
  out$mid[ok]   <- pmin(p_gt + (p_ge - p_gt) / 2, 1)
  out
}

# Upper quantile of a weighted discrete distribution: the smallest value c
# with P(V > c) <= alpha.
omnibus_quantile <- function(v, w, alpha) {
  o <- order(v); v <- v[o]; w <- w[o]
  gt <- 1 - cumsum(w)                       # P(V > v[k])
  v[which(gt <= alpha + 1e-12)[1L]]
}

# Null distribution of every statistic for a unit total n.
omnibus_null <- function(n, Nt, B, route, max_support, R) {
  T_ <- length(Nt)
  size <- choose(n + T_ - 1, T_ - 1)
  use_exact <- route == "exact" || (route == "auto" && size <= max_support)
  if (use_exact) {
    sp <- omnibus_support(n, Nt)
    st <- omnibus_stats(sp$X, n, Nt, B)
    w  <- sp$w / sum(sp$w)
    list(route = "exact", w = w, st = st, R = NA_integer_)
  } else {
    X  <- omnibus_draws(n, Nt, R)
    st <- omnibus_stats(X, n, Nt, B)
    list(route = "monte_carlo", w = rep(1 / R, R), st = st, R = R)
  }
}

# Smallest threshold of a correction procedure with m tests at level alpha.
omnibus_threshold <- function(correction, m, alpha) {
  if (correction == "BY") alpha / (m * sum(1 / seq_len(m))) else alpha / m
}

# Refine Monte Carlo omnibus p-values at the floor 1/(R + 1): simulate again
# with ten times as many draws at each step, only for unit totals that have
# a unit at the floor, until no unit is at the floor or the floor is below
# p_target (at most R_max draws). Returns the updated exact and mid p-values
# and the draws used.
omnibus_refine <- function(n, Nt, Qobs, pe, pm, Rused, at_floor, p_target,
                           R_max, stat_fun = function(X, nn) omnibus_Q(X, nn, Nt),
                           chunk = 50000L, verbose = TRUE) {
  R_target <- min(ceiling(1 / p_target), R_max)   # 1/(R + 1) < p_target
  tot <- sort(unique(n[at_floor]))
  if (!length(tot) || max(Rused[at_floor]) >= R_target)
    return(list(pe = pe, pm = pm, Rused = Rused, refined = 0L,
                R_target = R_target))
  if (verbose)
    message(sprintf(paste0("Refining Monte Carlo p-values at the ",
                           "floor for %d unit total(s), up to %s draws."),
                    length(tot), format(R_target, big.mark = ",",
                                        scientific = FALSE)))
  for (nn in tot) {
    idx <- which(at_floor & n == nn)
    Rcur <- Rused[idx[1L]]
    gt <- eq <- numeric(length(idx))
    left <- rep(TRUE, length(idx))
    while (any(left) && Rcur < R_target) {
      Rnext <- min(10 * (Rcur + 1) - 1, R_target)
      todo  <- Rnext - Rcur
      while (todo > 0) {
        k  <- min(chunk, todo)
        Qd <- stat_fun(omnibus_draws(nn, Nt, k), nn)
        Qd <- sort(Qd)
        o  <- Qobs[idx[left]]
        tol <- 1e-9 * pmax(1, abs(o))
        n_ge <- k - findInterval(o - tol, Qd, left.open = TRUE)
        n_gt <- k - findInterval(o + tol, Qd)
        gt[left] <- gt[left] + n_gt
        eq[left] <- eq[left] + (n_ge - n_gt)
        todo <- todo - k
      }
      Rcur <- Rnext
      done <- left & (gt + eq) > 0
      j <- idx[left]
      pe[j] <- (1 + gt[left] + eq[left]) / (Rcur + 1)
      pm[j] <- (0.5 + gt[left] + 0.5 * eq[left]) / (Rcur + 1)
      Rused[j] <- Rcur
      left <- left & !done
    }
  }
  list(pe = pe, pm = pm, Rused = Rused, refined = length(tot),
       R_target = R_target)
}

omnibus_core <- function(C, Nt, alpha = 0.05, p_type = "mid",
                         correction = "none", route = "auto",
                         asymptotic = c(contrast = 50, omnibus = 500),
                         episode_share = 0.6,
                         max_support = 2e5, R = 9999L, R_max = 1e7,
                         quadratic = TRUE, verbose = FALSE) {
  T_ <- ncol(C); q <- om_q(Nt)
  B  <- omnibus_basis(q)
  n  <- rowSums(C)
  U  <- nrow(C)
  na <- rep(NA_real_, U)
  tab <- data.frame(n = n, route = NA_character_, Q = na, z_linear = na,
                    z_quadratic = na, max_resid = na,
                    max_period = NA_integer_, max_share = na,
                    p_omnibus = na, p_omnibus_mid = na,
                    p_combined = na, p_combined_mid = na,
                    p_linear = na, p_linear_mid = na,
                    p_quadratic = na, p_quadratic_mid = na,
                    p_residual = na, p_residual_mid = na,
                    p_max = na, p_max_mid = na, band_crit = na,
                    category = "no events",
                    stringsAsFactors = FALSE)
  Sr_all <- matrix(NA_real_, U, T_)
  Sc_obs <- rep(NA_real_, U)
  Rused  <- rep(NA_real_, U)
  contrast_asym <- rep(FALSE, U)
  for (nn in sort(unique(n[n > 0]))) {
    idx <- which(n == nn)
    nl  <- omnibus_null(nn, Nt, B, route, max_support, R)
    ob  <- omnibus_stats(C[idx, , drop = FALSE], nn, Nt, B)
    st  <- nl$st
    mc  <- nl$route == "monte_carlo"
    pt <- function(v_null, v_obs) {
      p <- omnibus_tail(v_null, nl$w, v_obs)
      if (mc) {                             # bounded Monte Carlo p-values
        p$exact <- (1 + p$exact * nl$R) / (nl$R + 1)
        p$mid   <- (0.5 + p$mid * nl$R) / (nl$R + 1)
      }
      p
    }
    use_norm  <- mc && route == "auto" && nn >= asymptotic[["contrast"]]
    use_chisq <- mc && route == "auto" && correction == "none" &&
      nn >= asymptotic[["omnibus"]]
    pz <- function(v_null, z) {
      if (!use_norm) return(pt(abs(v_null), abs(z)))
      p <- 2 * stats::pnorm(-abs(z))
      list(exact = p, mid = p)
    }
    pc <- function(v_null, v_obs, df) {
      if (!use_chisq) return(pt(v_null, v_obs))
      p <- stats::pchisq(v_obs, df, lower.tail = FALSE)
      list(exact = p, mid = p)
    }
    pQ <- pc(st$Q, ob$Q, T_ - 1)
    pL <- pz(st$Z1, ob$Z1)
    pq <- pz(st$Z2, ob$Z2)
    pR <- pc(st$Res, ob$Res, T_ - 3)
    pM <- pt(st$M, ob$M)
    pC <- pt(st$Sc, ob$Sc)
    tab$route[idx]       <- if (!mc) "exact" else if (use_chisq) "chisq"
                            else "monte_carlo"
    tab$Q[idx]           <- ob$Q
    tab$z_linear[idx]    <- ob$Z1
    tab$z_quadratic[idx] <- ob$Z2
    tab$max_resid[idx]   <- ob$M
    tab$max_period[idx]  <- ob$Mper
    tab$max_share[idx]   <- ob$Msh
    tab$p_omnibus[idx]   <- pQ$exact; tab$p_omnibus_mid[idx]   <- pQ$mid
    tab$p_linear[idx]    <- pL$exact; tab$p_linear_mid[idx]    <- pL$mid
    tab$p_quadratic[idx] <- pq$exact; tab$p_quadratic_mid[idx] <- pq$mid
    tab$p_residual[idx]  <- pR$exact; tab$p_residual_mid[idx]  <- pR$mid
    tab$p_max[idx]       <- pM$exact; tab$p_max_mid[idx]       <- pM$mid
    tab$p_combined[idx]  <- pC$exact; tab$p_combined_mid[idx]  <- pC$mid
    Sc_obs[idx] <- ob$Sc
    tab$band_crit[idx]   <- omnibus_quantile(st$M, nl$w, alpha)
    Sr_all[idx, ] <- ob$Sr
    if (mc) Rused[idx] <- nl$R
    contrast_asym[idx] <- use_norm
  }
  tested <- n > 0
  m <- sum(tested)

  # Multiple testing on the combined p-value: refine p-values at the Monte
  # Carlo floor, then adjust.
  refine <- list(refined = 0L, R_target = NA_real_)
  if (correction != "none" && m > 0) {
    p_target <- omnibus_threshold(correction, m, alpha)
    pe <- tab$p_combined; pm <- tab$p_combined_mid
    at_floor <- tested & !is.na(Rused) & abs(pe - 1 / (Rused + 1)) < 1e-12
    at_floor[is.na(at_floor)] <- FALSE
    if (any(at_floor)) {
      refine <- omnibus_refine(n, Nt, Sc_obs, pe, pm, Rused, at_floor,
                               p_target, R_max,
                               stat_fun = function(X, nn)
                                 omnibus_Sc(X, nn, Nt, B),
                               verbose = verbose)
      tab$p_combined <- refine$pe; tab$p_combined_mid <- refine$pm
      Rused <- refine$Rused
      still <- at_floor & abs(tab$p_combined - 1 / (Rused + 1)) < 1e-12 &
        1 / (Rused + 1) > p_target
      if (any(still))
        warning(sprintf(paste0("The Monte Carlo floor (%.2g) is above the ",
                               "smallest %s threshold (%.2g) for %d units; ",
                               "raise `R_max` for full power."),
                        max(1 / (Rused[still] + 1)), correction, p_target,
                        sum(still)), call. = FALSE)
    }
    p_cb <- if (p_type == "mid") tab$p_combined_mid else tab$p_combined
    adj <- rep(NA_real_, U)
    adj[tested] <- stats::p.adjust(p_cb[tested], method = correction)
    tab$p_combined_adj <- adj
    nm <- names(tab)
    tab <- tab[, c(nm[seq_len(match("p_combined_mid", nm))], "p_combined_adj",
                   setdiff(nm[-seq_len(match("p_combined_mid", nm))],
                           "p_combined_adj"))]
  }

  sfx <- if (p_type == "mid") "_mid" else ""
  sig <- function(nm) { p <- tab[[paste0(nm, sfx)]]; !is.na(p) & p <= alpha }
  changed <- if (correction == "none") tested & sig("p_omnibus")
             else tested & !is.na(tab$p_combined_adj) &
               tab$p_combined_adj <= alpha
  cat_ <- ifelse(tested, "stable", "no events")
  # Trend shape from the fitted quadratic in period, g(t) = Z1 phi1(t) +
  # Z2 phi2(t), on the scale of the unit's share relative to its expected
  A <- Bc <- rep(NA_real_, U)
  tt <- seq_len(T_)
  if (T_ >= 3) {
    cf <- qr.solve(cbind(1, tt, tt^2), B)       # polynomial coefficients
    A  <- tab$z_quadratic * cf[3, 2]
    Bc <- tab$z_linear * cf[2, 1] + tab$z_quadratic * cf[2, 2]
  }
  sh <- trend_shape(A, Bc, lin_sig = tested & sig("p_linear"),
                    quad_sig = tested & quadratic & T_ >= 3 &
                      sig("p_quadratic"),
                    lin_dir = sign(tab$z_linear), T_ = T_,
                    turn_ok = function(i, k, peak) {
                      want <- ifelse(peak, 1, -1)
                      pt_test <- if (om_counts(Nt)) "counts" else "shares"
                      d1 <- pair_share_dir(C[i, 1], C[cbind(i, k)],
                                           rep(Nt[1], length(i)), Nt[k],
                                           p_type, alpha, test = pt_test)
                      dT <- pair_share_dir(C[i, T_], C[cbind(i, k)],
                                           rep(Nt[T_], length(i)), Nt[k],
                                           p_type, alpha, test = pt_test)
                      d1 == want & dT == want
                    })
  curve <- rep(NA_character_, U); turning <- rep(NA_integer_, U)
  has <- tested & !is.na(sh$class)
  cat_[has] <- sh$class[has]
  curve[has] <- sh$curve[has]; turning[has] <- sh$turning[has]
  # Episode: the omnibus and the band significant, and one period carrying
  # at least episode_share of the omnibus statistic
  tab$episode_period <- NA_integer_
  if (!is.null(episode_share) && T_ >= 3) {
    ep <- tested & sig("p_omnibus") & sig("p_max") & !is.na(tab$max_share) &
      tab$max_share >= episode_share - 1e-12
    cat_[ep] <- "episode"
    curve[ep] <- NA; turning[ep] <- NA
    tab$episode_period[ep] <- tab$max_period[ep]
  }
  # Volatile: a significant omnibus with no trend, curve or episode
  vol <- tested & cat_ == "stable" & sig("p_omnibus")
  cat_[vol] <- "volatile"
  if (correction != "none") {
    off <- tested & !changed
    cat_[off] <- "stable"; curve[off] <- NA; turning[off] <- NA
    cat_[changed & cat_ == "stable"] <- "volatile"
  }
  tab$category <- cat_
  tab$curve <- curve
  tab$turning_period <- turning
  tab$episode_period[cat_ != "episode"] <- NA_integer_
  tab <- tab[, c(setdiff(names(tab), "episode_period"), "episode_period")]
  list(table = tab, std_residuals = Sr_all,
       info = list(totals = Nt, q = q, basis = B, alpha = alpha,
                   p_type = p_type, correction = correction, route = route,
                   asymptotic = asymptotic, episode_share = episode_share,
                   max_support = max_support, R = R,
                   R_max = R_max, changed = sum(changed),
                   contrast_normal = sum(contrast_asym & tested),
                   refined_totals = refine$refined,
                   R_refined = if (refine$refined > 0)
                     max(Rused, na.rm = TRUE) else NA_real_,
                   routes = table(factor(tab$route[tested],
                                         c("exact", "monte_carlo", "chisq")))))
}

#' @export
print.sppt_series <- function(x, ...) {
  info <- attr(x, "series")
  if (is.null(info) || is.null(info$prefix) ||
      !paste0(info$prefix, "category") %in% names(x)) {
    class(x) <- setdiff(class(x), "sppt_series")
    return(print(x, ...))
  }
  p <- info$prefix
  df <- if (inherits(x, "sf")) sf::st_drop_geometry(x) else as.data.frame(x)
  n  <- df[[paste0(p, "n")]]
  cat_ <- df[[paste0(p, "category")]]
  fmt <- function(v) format(v, big.mark = ",", scientific = FALSE)
  W <- 66L
  wl <- function(...) cat(..., "\n", sep = "")
  wl(strrep("=", W)); wl("Series SPPT: all periods, no base period"); wl(strrep("=", W))
  cat(field_lines("Periods", sprintf("%d (%s to %s)", length(info$periods),
                                     info$periods[1],
                                     info$periods[length(info$periods)])))
  cat(field_lines("Units", sprintf("%s (%s with no events, not tested)",
                                   fmt(length(n)), fmt(sum(n == 0)))))
  cat(field_lines("Events", fmt(sum(info$totals))))
  counts <- identical(info$compare, "counts")
  cat(field_lines("Null", if (counts)
    "constant count; multinomial with equal probability in every period, given the unit's total" else
    "constant share; multivariate hypergeometric given the unit's total and the totals by period"))
  r <- info$routes
  rt <- sprintf("omnibus p-values exact for %s units, Monte Carlo (R = %s) for %s",
                fmt(r[["exact"]]), fmt(info$R), fmt(r[["monte_carlo"]]))
  if (r[["chisq"]] > 0)
    rt <- paste0(rt, sprintf(", chi-square for %s (totals of %s or more)",
                             fmt(r[["chisq"]]),
                             fmt(info$asymptotic[["omnibus"]])))
  if (info$contrast_normal > 0)
    rt <- paste0(rt, sprintf("; contrasts normal for %s units (totals of %s or more)",
                             fmt(info$contrast_normal),
                             fmt(info$asymptotic[["contrast"]])))
  if (info$refined_totals > 0)
    rt <- paste0(rt, sprintf("; floor refined for %s unit totals, up to R = %s",
                             fmt(info$refined_totals), fmt(info$R_refined)))
  cat(field_lines("Route", rt))
  cat(field_lines("p-values", sprintf("%s, alpha = %.3f, %s",
                                      if (info$p_type == "mid") "mid-p" else "exact",
                                      info$alpha,
                                      if (info$correction == "none") "no correction"
                                      else paste(info$correction,
                                                 "correction of the combined p-values"))))
  tested <- sum(n > 0)
  cat(field_lines("Changed", sprintf("%s units (%.1f%% of tested units) with %s p <= alpha",
                                     fmt(info$changed),
                                     if (tested) 100 * info$changed / tested else 0,
                                     if (info$correction == "none") "omnibus"
                                     else "adjusted combined")))
  quad <- !identical(info$trend_type, "linear")
  cat(field_lines("Trends", if (quad)
    "linear and quadratic contrasts (curved trends, peaks and dips)" else
      "linear contrast only (no curved trends, peaks or dips)"))
  wl(strrep("-", W))
  lev <- c("stable", "increasing", "decreasing", "peak", "dip", "episode",
           "volatile", "no events")
  if (!quad) lev <- setdiff(lev, c("peak", "dip"))
  lab <- c(stable = "stable", increasing = "increasing",
           decreasing = "decreasing", peak = "peak", dip = "dip",
           episode = "episode", volatile = "stable but volatile",
           `no events` = "no events")
  tb <- table(factor(cat_, lev))
  cv <- df[[paste0(p, "curve")]]
  for (k in lev) {
    if (k == "no events") next
    cat(sprintf("  %-20s : %6s  (%5.1f%% of tested units)\n", lab[[k]],
                fmt(tb[[k]]), if (tested) 100 * tb[[k]] / tested else 0))
    if (quad && k %in% c("increasing", "decreasing") && tb[[k]] > 0) {
      cc <- table(factor(cv[cat_ == k], c("linear", "flattening", "steepening")))
      cat(sprintf("  %-20s   %s\n", "",
                  paste(sprintf("%s %s", names(cc), fmt(as.vector(cc))),
                        collapse = ", ")))
    }
  }
  cat(sprintf("  %-20s : %6s  (zero events in every period; not tested)\n",
              "no events", fmt(tb[["no events"]])))
  if (!is.null(info$trend_clusters)) {
    wl(strrep("-", W))
    cat(trend_cluster_lines(info$trend_clusters))
  }
  jt <- info$class_by_jenks
  if (!is.null(jt) && nrow(jt)) {
    wl(strrep("-", W))
    wl(sprintf("Classes by Jenks class of %s (k = %d)", info$periods[1],
               info$jenks_k))
    for (ln in class_by_jenks_lines(jt)) wl(ln)
  }
  wl(strrep("-", W))
  note <- if (!quad && info$correction == "none")
    "The omnibus p-value tests whether a unit's share changed. An episode has a significant omnibus and band, with one period carrying most of the omnibus statistic. Otherwise a significant linear contrast gives an increase or decrease; with linear trends, curves, peaks and dips are not read. Units with neither but a significant omnibus are stable but volatile: more movement than chance, with no direction. Check the classes against plot(). Each part is tested at alpha, uncorrected; the linear contrast can find a trend that the omnibus does not."
  else if (info$correction == "none")
    "The omnibus p-value tests whether a unit's share changed. An episode has a significant omnibus and band, with one period carrying most of the omnibus statistic. Otherwise a significant quadratic contrast gives a peak or dip when the fitted curve turns inside the series (and, with a significant linear contrast, the turning period differs significantly from both the first and last periods), or a curved increase or decrease when it does not; a significant linear contrast alone gives a linear increase or decrease. Units with none of these but a significant omnibus are stable but volatile: more movement than chance, with no direction. Check the classes against plot(). Each part is tested at alpha, uncorrected; the linear contrast can find a trend that the omnibus does not."
  else
    "Under the correction a unit changed when its adjusted combined p-value (the smaller of the omnibus and linear trend p-values, judged against the null) is at most alpha. Only those units are classified; within them, the parts are read at alpha as without a correction, and units with no trend, curve or episode are stable but volatile."
  if (counts) note <- gsub("unit's share", "unit's count", note, fixed = TRUE)
  cat(field_lines("Note", paste(note, if (counts)
    "Counts: a unit that follows a study-area change (a crime drop, say) is classed by that change; compare with compare = \"shares\" for change relative to the study area." else
    "A shared proportional change in every unit is not a change in shares and is not detected.")))
  wl(strrep("=", W))
  invisible(x)
}

#' Plot a series SPPT result: units' series or the map of classes
#'
#' @description
#' With `which = "class"`, draws the map of classes (an `sf` result only),
#' with clusters of increasing units beyond chance outlined solid and
#' clusters of decreasing units dashed; layout arguments in `...` go to
#' [sppt_map()].
#'
#' With `which = "series"` (default), draws, for selected units, the observed counts by period against the
#' counts expected under a constant share (\eqn{n_i q_t}), with the
#' simultaneous band: the expected count plus or minus `band_crit`
#' standard deviations in every period, so that under the null all periods
#' fall inside the band together with probability at least 1 - `alpha`.
#' Periods outside the band are marked.
#'
#' The band describes the series; the unit's test is its omnibus p-value
#' (and the linear contrast for a trend). The two can disagree: a unit can
#' change significantly with every period inside the band, when the change
#' is spread over many periods, and a period can fall outside the band of a
#' unit whose omnibus p-value is above `alpha`.
#'
#' @param x A result of [sppt_series()].
#' @param which `"series"` (default) for the units' series, or `"class"`
#'   for the map of classes.
#' @param units Unit ids (values of `group_col`) to draw. `NULL` (default)
#'   draws units that changed or have a significant part (not `"stable"`),
#'   those with the largest standardized residual first.
#' @param max_units Most units to draw. Default 12. With more units, the
#'   first `max_units` are drawn with a warning.
#' @param ncol Columns of panels. Default chosen by [ggplot2::facet_wrap()].
#' @param ... With `which = "class"`, layout arguments passed to
#'   [sppt_map()] (`legend_position`, `north_arrow`, `scale_bar`, `crs`,
#'   `title`); otherwise unused.
#' @return A `ggplot` object, invisibly; it is also printed.
#' @export
plot.sppt_series <- function(x, which = c("series", "class"), units = NULL,
                              max_units = 12L, ncol = NULL, ...) {
  which <- match.arg(which)
  info <- attr(x, "series")
  if (is.null(info) || is.null(info$group_col))
    stop("`x` is not a full result of sppt_series().", call. = FALSE)
  if (which == "class") {
    g <- sppt_map(x, "class", ...)
    print(g)
    return(invisible(g))
  }
  p  <- info$prefix
  df <- if (inherits(x, "sf")) sf::st_drop_geometry(x) else as.data.frame(x)
  ids <- as.character(df[[info$group_col]])
  n   <- df[[paste0(p, "n")]]
  cat_ <- df[[paste0(p, "category")]]
  if (is.null(units)) {
    sel <- which(n > 0 & cat_ != "stable")
    if (!length(sel))
      stop("No unit changed; name units to draw with `units`.", call. = FALSE)
    sel <- sel[order(-df[[paste0(p, "max_resid")]][sel])]
  } else {
    sel <- match(as.character(units), ids)
    if (anyNA(sel))
      stop("Unit(s) not found: ",
           paste(units[is.na(sel)], collapse = ", "), call. = FALSE)
    sel <- sel[n[sel] > 0]
    if (!length(sel)) stop("The units named have no events.", call. = FALSE)
  }
  if (length(sel) > max_units) {
    warning(sprintf("Drawing the first %d of %d units; raise `max_units` to draw more.",
                    max_units, length(sel)), call. = FALSE)
    sel <- sel[seq_len(max_units)]
  }
  per <- info$periods
  T_  <- length(per)
  lab_t <- gsub("^[^0-9]*", "", per)
  if (any(lab_t == "") || anyDuplicated(lab_t)) lab_t <- per
  N <- sum(info$totals); q <- info$q
  p_col <- if (info$correction != "none") paste0(p, "p_combined_adj")
           else if (info$p_type == "mid") paste0(p, "p_omnibus_mid")
           else paste0(p, "p_omnibus")
  rows <- lapply(sel, function(i) {
    ni <- n[i]
    s2 <- if (identical(info$compare, "counts")) ni else
      ni * (N - ni) / (N - 1)
    E  <- ni * q
    sdt <- sqrt(s2 * q * (1 - q))
    cr <- df[[paste0(p, "band_crit")]][i]
    obs <- as.numeric(unlist(df[i, per]))
    lo <- pmax(0, E - cr * sdt); hi <- pmin(ni, E + cr * sdt)
    data.frame(unit = sprintf("%s (n = %s, %s, p = %s)", ids[i], ni, cat_[i],
                              format(signif(df[[p_col]][i], 2))),
               t = seq_len(T_), observed = obs, expected = E,
               lower = lo, upper = hi,
               status = factor(ifelse(obs > hi, "Above", ifelse(obs < lo,
                               "Below", "Within")),
                               levels = c("Above", "Within", "Below")),
               stringsAsFactors = FALSE)
  })
  d <- do.call(rbind, rows)
  d$unit <- factor(d$unit, levels = unique(d$unit))
  brk <- seq(1L, T_, by = max(1L, ceiling((T_ - 1) / 5)))
  g <- ggplot2::ggplot(d, ggplot2::aes(x = .data$t)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                         fill = "grey85") +
    ggplot2::geom_line(ggplot2::aes(y = .data$expected), colour = "grey40",
                       linetype = "dashed") +
    ggplot2::geom_line(ggplot2::aes(y = .data$observed), colour = "grey20") +
    ggplot2::geom_point(ggplot2::aes(y = .data$observed, colour = .data$status),
                        size = 1.6) +
    ggplot2::scale_colour_manual(values = c(Above = "#d7301f",
                                            Within = "grey20",
                                            Below = "#2171b5"),
                                 drop = FALSE, name = NULL) +
    ggplot2::scale_x_continuous(breaks = brk, labels = lab_t[brk]) +
    ggplot2::facet_wrap(~ unit, scales = "free_y", ncol = ncol) +
    ggplot2::labs(x = "Period", y = "Events") +
    ggplot2::theme_light() +
    ggplot2::theme(legend.position = "bottom")
  print(g)
  invisible(g)
}
