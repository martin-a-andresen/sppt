#' Degree of similarity between two spatial patterns
#'
#' @description
#' \eqn{S_D} is one minus the smallest share of events that would have to be
#' redistributed, within one pattern, for the two patterns to be considered
#' the same: for the test applied to the redistributed patterns to give
#' \eqn{S \ge 1 - \alpha}. It is computed in both directions, moving the base
#' pattern with the test pattern held as observed and the reverse, and
#' \eqn{S_D} uses the smaller share.
#'
#' `sppt_similarity()` computes it for an existing [sppt()] result. Running
#' [sppt()] with `similarity = TRUE` computes it as part of the test, and
#' `sppt_similarity()` then returns the stored values.
#'
#' @details
#' **Permutation p-values** (the default). Each unit's permutation
#' distribution is exact, so the redistribution is computed directly, with
#' no resampling, and the result is the same on every run.
#'
#' * For each flagged unit, the smallest change in the moved pattern's count
#'   that raises the unit's p-value above `alpha` is found, trying counts one
#'   event at a time from the observed count towards the count of no
#'   difference. The unit's pooled count changes with it, and so does its
#'   distribution.
#' * \eqn{S \ge 1 - \alpha} allows up to \eqn{\lfloor \alpha n \rfloor} of
#'   the \eqn{n} eligible units to stay flagged, and the units left flagged
#'   are those whose correction would need the most events. Units with a
#'   surplus give up \eqn{E} events and units with a deficit gain \eqn{F},
#'   so the smallest redistribution moves \eqn{\max(E, F)} events of the
#'   moved pattern; which surpluses and deficits are left in place is chosen
#'   to make this as small as possible.
#' * The difference between \eqn{E} and \eqn{F} goes to, or comes from, the
#'   units left flagged, so the moved pattern keeps its total, and the test
#'   is applied again to the redistributed counts (`s_retest`).
#'
#' The p-values are those of the uncorrected test: mid-p by default, or
#' exact if `pvalue_type = "exact"` was given to [sppt()].
#'
#' **Bootstrap p-values** (`method = "bootstrap"`, as in sppt 1.1.0). A
#' unit is not flagged when its share difference lies within a half-width
#' given by its bootstrap distribution. Moving a unit only to that boundary
#' is not enough: on a retest it is flagged about half the time, through
#' Monte Carlo variation. Each unit is therefore moved until the share of
#' bootstrap differences at least as large as its own reaches a margin
#' \eqn{q \ge \alpha}, the intervals are recomputed at the moved shares, and
#' the margin is the smallest \eqn{q}, found by bisection to within `tol`, at
#' which a retest with a new bootstrap gives \eqn{S \ge 1 - \alpha} with
#' probability `level`. This takes roughly 30 to 80 bootstraps per
#' direction, with \eqn{B} = 4999 or the larger number that `alpha` needs.
#' The random-number state is restored afterwards.
#'
#' **Properties.** \eqn{S_D} lies in \[0, 1\] and equals 1 when no
#' redistribution is needed. The two directions differ because the totals
#' differ and moving one pattern changes the pooled counts. The
#' redistribution needed depends on power: with few events per unit more
#' differences are within chance and less has to move, so \eqn{S_D} at a
#' fine scale is not comparable with \eqn{S_D} at a coarse one. Against a
#' random distribution, or with `fix_base = TRUE`, only the observed or
#' test pattern is moved. The calculation always uses the uncorrected flags.
#'
#' @param result A result returned by [sppt()] with p-values.
#' @param level Bootstrap p-values only: probability that a retest of the
#'   redistributed patterns gives \eqn{S \ge 1 - \alpha}. Default 0.95.
#' @param tol Bootstrap p-values only: bisection tolerance on the margin.
#'   Default 0.0005.
#' @param seed Bootstrap p-values only: optional seed for the bootstraps.
#'   Without one the current random-number stream is used, and then
#'   restored.
#'
#' @return A data frame with one row per direction (one row against a
#'   random distribution or with `fix_base = TRUE`): `moved` (the pattern
#'   redistributed), `share` (the share of that pattern moved) and `events`
#'   (the number of events moved), then, for permutation p-values,
#'   `flagged_left` (units left flagged) and `s_retest` (S of the
#'   redistributed counts), or, for bootstrap p-values, `margin` (the margin
#'   \eqn{q}) and `p_retest` (the probability that a retest gives
#'   \eqn{S \ge 1 - \alpha}). Attributes: `s_index_d` (\eqn{S_D}, one minus
#'   the smaller share), `alpha`, `method`, `level` and `B` (bootstrap only),
#'   and `shares`, a list with the redistributed shares of each unit for each
#'   direction (proportions, in the order of the units), which can be mapped
#'   against the observed shares to see where events move.
#'
#' @examples
#' res <- sppt(vancouver_ct, group_col = "id",
#'             count_col = c("BNER2021", "BNEC2021"), seed = 1,
#'             verbose = FALSE, create_maps = FALSE)
#' sppt_similarity(res)
#'
#' @references
#' Andresen, M.A. (2027). Properties of the spatial point pattern test:
#' Unit-level performance, error geography, and cluster-level inference
#' across scales. *Journal of Criminal Justice*, 108, Article 102802.
#' \doi{10.1016/j.jcrimjus.2026.102802}
#'
#' @seealso [sppt()], [sppt_sameness()]
#' @export
sppt_similarity <- function(result, level = 0.95, tol = 5e-4, seed = NULL) {
  if (!inherits(result, "sppt_result"))
    stop("`result` must be returned by sppt().", call. = FALSE)
  s <- attr(result, "sppt_summary")
  if (!"pvalue" %in% names(result) || is.null(s$alpha))
    stop("`result` has no p-values; run sppt() with ",
         "calculate_pvalues = TRUE.", call. = FALSE)
  if (identical(s$compare, "counts"))
    stop("S_D is not defined for counts, because the totals are not held ",
         "fixed.", call. = FALSE)
  perm <- identical(s$method, "permutation")
  if (!is.null(s$similarity) &&
      (perm || (is.null(seed) &&
                isTRUE(all.equal(s$similarity$level, level)) &&
                isTRUE(all.equal(s$similarity$tol, tol)))))
    return(similarity_frame(s$similarity))
  cnt <- function(nm) {
    x <- as.numeric(result[[nm]])
    x[is.na(x)] <- 0
    x
  }
  if (perm) {
    if (!is.null(s$random)) {
      obs <- if (s$random$side == "base") s$test_name else s$base_name
      x   <- cnt(obs)
      sim <- similarity_perm(numeric(length(x)), x, s$active, s$base_name,
                             s$test_name, s$alpha, s$sd_type, "known",
                             q = s$random$p_ref, observed_name = obs)
    } else {
      a <- cnt(s$base_name)
      b <- cnt(s$test_name)
      sim <- if (isTRUE(s$fix_base))
        similarity_perm(a, b, s$active, s$base_name, s$test_name, s$alpha,
                        s$sd_type, "known", q = a / sum(a),
                        observed_name = s$test_name)
      else similarity_perm(a, b, s$active, s$base_name, s$test_name,
                           s$alpha, s$sd_type)
    }
    return(similarity_frame(sim))
  }
  sim <- similarity_search(cnt(s$base_name), cnt(s$test_name),
                           base_name = s$base_name, test_name = s$test_name,
                           alpha = s$alpha, B = similarity_B(s),
                           level = level, tol = tol,
                           fix_base = isTRUE(s$fix_base),
                           random_side = s$random$side, seed = seed)
  similarity_frame(sim)
}

similarity_frame <- function(sim) {
  out <- sim$directions
  attr(out, "s_index_d") <- sim$s_index_d
  attr(out, "alpha") <- sim$alpha
  attr(out, "method") <- if (is.null(sim$method)) "bootstrap" else sim$method
  attr(out, "level") <- sim$level
  attr(out, "B") <- sim$B
  attr(out, "shares") <- sim$shares
  out
}

# B for the similarity search: the B of the run without a correction,
# otherwise what B = "auto" gives without one.
similarity_B <- function(s) {
  if (is.null(s$correction) || s$correction == "none") s$B
  else choose_B(s$alpha, s$n_eligible, "none")$B
}

# Bootstrap differences for the active units, as in the test. `abs` holds
# |differences centred on their replicate mean| (what the test compares with
# the observed difference); `u` the differences centred on their exact
# expectation, and `se` the standard error of the replicate mean. A retest
# centres on its own replicate mean, which differs from the expectation by
# about N(0, se). That shift moves every replicate relative to the observed
# difference at once, and decides ties: where one pattern has no events in
# a unit, the replicate in which the other also draws none sits exactly at
# the observed difference and counts or not with equal chance. Against a
# random distribution the test compares with the known expectation, so
# there is no shift.
sim_boot <- function(pa, pb, Na, Nb, B, act, fix_base, random_side) {
  n <- length(pa)
  if (!is.null(random_side)) {
    ref <- if (random_side == "base") pa else pb
    N   <- if (random_side == "base") Na else Nb
    x   <- matrix(stats::rmultinom(B, N, ref), nrow = n)[act, , drop = FALSE] / N
    u   <- x - ref[act]
    return(list(abs = abs(u), u = u, se = rep(0, sum(act))))
  }
  b <- matrix(stats::rmultinom(B, Nb, pb), nrow = n)[act, , drop = FALSE] / Nb
  a <- if (fix_base) pa[act] else
    matrix(stats::rmultinom(B, Na, pa), nrow = n)[act, , drop = FALSE] / Na
  d <- b - a
  mu <- rowMeans(d)
  sdv <- sqrt(pmax(rowMeans(d^2) - mu^2, 0))
  list(abs = abs(d - mu), u = d - (pb - pa)[act], se = sdv / sqrt(B))
}

# Each unit's chance of being flagged on a retest: the exceedance count is
# about binomial given the tail share, averaged over the retest's centring
# shift
# (four-point Gauss-Hermite rule; no node at zero, where a tie would count
# with certainty instead of half the time).
sim_flag_prob <- function(bt, dd, r_max, B) {
  nodes <- c(-2.3344142183389773, -0.7419637843027259,
             0.7419637843027259, 2.3344142183389773)
  w <- c(0.0458758547680685, 0.4541241452319315,
         0.4541241452319315, 0.0458758547680685)
  out <- 0
  for (k in seq_along(nodes)) {
    q <- rowMeans(abs(bt$u - nodes[k] * bt$se) >= dd - 1e-12)
    # The tail share is itself estimated from B replicates, which roughly
    # doubles the variance of the retest's count: normal approximation
    z <- (r_max + 0.5 - B * q) / sqrt(2 * B * q * (1 - q))
    out <- out + w[k] * stats::pnorm(z)
  }
  out
}

# Half-width at tail share q: the ceiling(q * B)-th largest value per row.
sim_halfwidth <- function(bt, q) {
  ab <- bt$abs
  k <- max(1L, as.integer(ceiling(q * ncol(ab) - 1e-9)))
  apply(ab, 1L, function(x) -sort(-x, partial = k)[k])
}

# Smallest move of shares x so that |x' - y| <= cc on the active units.
sim_project <- function(x, y, cc) {
  d <- x - y
  t <- x
  over  <- d > cc
  under <- -d > cc
  t[over]  <- y[over] + cc[over]
  t[under] <- pmin(y[under] - cc[under], 1)
  t[under] <- pmax(t[under], 0)
  gap <- sum(x[over] - t[over]) - sum(t[under] - x[under])
  ok  <- !over & !under
  if (gap > 0) {
    room <- pmax(pmin(y + cc, 1) - t, 0) * ok
    if (sum(room) < gap) return(NULL)
    t <- t + gap * room / sum(room)
  } else if (gap < 0) {
    room <- pmax(t - pmax(y - cc, 0), 0) * ok
    if (sum(room) < -gap) return(NULL)
    t <- t + gap * room / sum(room)
  }
  t
}

# P(at most m successes) for independent Bernoulli(p), truncated at m.
sim_pbinom_sum <- function(p, m) {
  f <- c(1, numeric(m))
  for (pi in p[p > 0]) f <- f * (1 - pi) + c(0, f[-(m + 1L)]) * pi
  sum(f)
}

# The search behind S_D. Counts are on the full set of units; base_name and
# test_name label the directions; random_side is NULL, "base" or "test".
similarity_search <- function(counts_a, counts_b, base_name, test_name,
                              alpha, B, level = 0.95, tol = 5e-4,
                              fix_base = FALSE, random_side = NULL,
                              seed = NULL, iters = 6L, q_max = 0.5) {
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    stats::runif(1L)
  old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(assign(".Random.seed", old_seed, envir = globalenv()), add = TRUE)
  if (!is.null(seed)) set.seed(seed)
  s0 <- sample.int(.Machine$integer.max - 1L, 1L)

  Na <- sum(counts_a)
  Nb <- sum(counts_b)
  pa <- counts_a / Na
  pb <- counts_b / Nb
  act <- (counts_a + counts_b) > 0
  n_el <- sum(act)
  m <- floor(alpha * n_el + 1e-9)           # flags allowed for S >= 1 - alpha
  r_max <- floor(alpha * (B + 1) - 1 + 1e-9)  # flagged when r <= r_max

  dirs <- if (is.null(random_side)) c("base", "test") else
    if (random_side == "base") "test" else "base"

  one_direction <- function(dir) {
    x <- if (dir == "test") pb else pa       # pattern moved
    y <- if (dir == "test") pa else pb       # pattern held
    xa <- x[act]
    ya <- y[act]
    shares <- function(t) {                  # full-length shares, moved side
      v <- x
      v[act] <- t
      if (dir == "test") list(pa = pa, pb = v) else list(pa = v, pb = pb)
    }
    boot <- function(t, s) {
      set.seed(s)
      sh <- shares(t)
      sim_boot(sh$pa, sh$pb, Na, Nb, B, act, fix_base, random_side)
    }
    # Intervals do not depend on the moved pattern against a random
    # distribution, nor on the base under fix_base.
    fixed <- !is.null(random_side) || (fix_base && dir == "base")
    ab_fixed <- if (fixed) boot(xa, s0) else NULL
    ab_check <- if (fixed) boot(xa, s0 + 1L) else NULL
    warm <- xa

    evaluate <- function(q) {
      t <- warm
      for (i in seq_len(if (fixed) 1L else iters)) {
        ab <- if (fixed) ab_fixed else boot(t, s0)
        t_new <- sim_project(xa, ya, sim_halfwidth(ab, q))
        if (is.null(t_new)) return(NULL)
        done <- max(abs(t_new - t)) < 1e-10
        t <- t_new
        if (done) break
      }
      ab2 <- if (fixed) ab_check else boot(t, s0 + 1L)
      p_flag <- sim_flag_prob(ab2, abs(t - ya), r_max, B)
      list(q = q, t = t, share = 0.5 * sum(abs(t - xa)),
           p_ok = sim_pbinom_sum(p_flag, m))
    }

    # Bracket the margin, then bisect
    lo <- NULL
    hi <- evaluate(alpha)
    if (!is.null(hi) && hi$p_ok < level) {
      lo <- hi
      hi <- NULL
      step <- 0.005
      repeat {
        q <- min(lo$q + step, q_max)
        warm <- lo$t
        e <- evaluate(q)
        if (!is.null(e) && e$p_ok >= level) { hi <- e; break }
        if (is.null(e) || q >= q_max) break
        lo <- e
        step <- 2 * step
      }
      while (!is.null(hi) && hi$q - lo$q > tol) {
        warm <- lo$t
        e <- evaluate((lo$q + hi$q) / 2)
        if (is.null(e)) break
        if (e$p_ok >= level) hi <- e else lo <- e
      }
    }
    N_moved <- if (dir == "test") Nb else Na
    lab <- if (dir == "test") test_name else base_name
    if (is.null(hi))
      return(list(row = data.frame(moved = lab, share = NA_real_,
                                   events = NA_real_, margin = NA_real_,
                                   p_retest = NA_real_), shares = NULL))
    list(row = data.frame(moved = lab, share = hi$share,
                          events = hi$share * N_moved, margin = hi$q,
                          p_retest = hi$p_ok),
         shares = shares(hi$t)[[if (dir == "test") "pb" else "pa"]])
  }

  res <- lapply(dirs, one_direction)
  directions <- do.call(rbind, lapply(res, `[[`, "row"))
  rownames(directions) <- NULL
  shares <- stats::setNames(lapply(res, `[[`, "shares"), directions$moved)
  best <- suppressWarnings(min(directions$share, na.rm = TRUE))
  list(s_index_d = if (is.finite(best)) 1 - best else NA_real_,
       directions = directions, shares = shares, level = level, tol = tol,
       alpha = alpha, B = B)
}

# Console lines for S_D, shared by sppt(), its summary() method and the
# longitudinal first-against-last comparison.
similarity_lines <- function(sim) {
  d <- sim$directions
  perm <- identical(sim$method, "permutation")
  if (is.na(sim$s_index_d))
    return(field_lines("S_D", if (perm) paste(
      "not found: the counts could not be balanced so that the test",
      "gives S >= 1 - alpha") else paste(
      "not found: no redistribution up to the largest margin gives a",
      "retest S >= 1 - alpha with the required probability")))
  d <- d[order(d$share), , drop = FALSE]
  move <- vapply(seq_len(nrow(d)), function(i) sprintf(
    "%.1f%% of %s (%s events)", 100 * d$share[i], d$moved[i],
    format(round(d$events[i]), big.mark = ",")), character(1))
  paste0(
    field_lines("S_D", sprintf("%.4f", sim$s_index_d)),
    field_lines("Redistribution", sprintf(
      "%s%s; %s", move[1L],
      if (length(move) > 1L) paste0(", or ", move[2L]) else "",
      if (perm) sprintf("then the test gives S >= %.2f", 1 - sim$alpha)
      else sprintf(
        "then a retest gives S >= %.2f with probability at least %.2f",
        1 - sim$alpha, sim$level))))
}
