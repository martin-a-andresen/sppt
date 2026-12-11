# Permutation p-values (SPPT-p): exact unit tests, flagging rates and the
# degree of similarity S_D.
#
# Under the null hypothesis that the two patterns come from one spatial
# process, the pattern labels of the pooled events are exchangeable. Given
# the two totals and a unit's pooled count m, the number of test events in
# the unit is hypergeometric, so each unit's permutation p-value is computed
# exactly rather than by resampling. Outcomes are ordered by their distance
# from the expected count, which is the order of the difference in shares
# that the bootstrap version uses. The same machinery gives the exact
# binomial test against known shares (a random allocation, or a fixed base)
# and, for the count option of sppt_longitudinal(), the conditional test of
# equal counts.

# Null distribution of the count tested in one unit, with its expectation.
#   "shares": the test count b given the unit's pooled count a + b and the
#             totals Na and Nb: hypergeometric (label permutation).
#   "known" : the observed count b against a known share q of its total Nb:
#             binomial(Nb, q). The support is cut 12 standard deviations
#             from the expectation, which loses no probability that matters,
#             and always includes b and its mirror image.
#   "counts": the later count b given a + b, under equal expected counts in
#             the two periods: binomial(a + b, 1/2).
unit_null <- function(test, a, b, Na, Nb, q = NULL) {
  if (test == "shares") {
    m <- as.numeric(a) + as.numeric(b)
    k <- seq.int(max(0, m - Na), min(m, Nb))
    return(list(k = k, f = stats::dhyper(k, Nb, Na, m),
                E = if (Na + Nb > 0) m * Nb / (Na + Nb) else 0))
  }
  if (test == "counts") {
    m <- a + b
    k <- seq.int(0, m)
    return(list(k = k, f = stats::dbinom(k, m, 0.5), E = m / 2))
  }
  E <- Nb * q
  if (q <= 0) return(list(k = 0, f = 1, E = 0))
  if (q >= 1) return(list(k = Nb, f = 1, E = Nb))
  s  <- sqrt(Nb * q * (1 - q))
  lo <- max(0, floor(min(E - 12 * s - 5, b, 2 * E - b)) - 1)
  hi <- min(Nb, ceiling(max(E + 12 * s + 5, b, 2 * E - b)) + 1)
  k  <- seq.int(lo, hi)
  list(k = k, f = stats::dbinom(k, Nb, q), E = E)
}

# Two-sided p-values for every point of a discrete null distribution,
# ordering outcomes by their distance from the expectation E. The exact
# p-value of an outcome is the probability of all outcomes at least as far
# from E; the mid-p value (Lancaster 1961) counts outcomes exactly as far at
# half their probability. Outcomes at the same distance (k and 2E - k) are
# treated as one.
pv_support <- function(k, f, E) {
  d  <- abs(k - E)
  o  <- order(-d)
  ds <- d[o]
  g  <- cumsum(c(TRUE, abs(diff(ds)) > 1e-9 * pmax(1, ds[-1L])))
  pg <- rowsum(f[o], g, reorder = FALSE)[, 1L]
  ge <- cumsum(pg)
  exact <- mid <- numeric(length(k))
  exact[o] <- pmin(ge[g], 1)
  mid[o]   <- pmin(ge[g] - pg[g] / 2, 1)
  list(exact = exact, mid = mid)
}

# The observed p-value of one unit and its attained flagging rate: the
# probability under the null that the unit is flagged at alpha. Discreteness
# keeps the rate below alpha for exact p-values, and below or near alpha for
# mid-p values; a unit with very few events cannot be flagged at all.
unit_test <- function(nl, x, type, alpha) {
  pv <- pv_support(nl$k, nl$f, nl$E)[[type]]
  j  <- match(x, nl$k)
  c(if (is.na(j)) 0 else pv[j], sum(nl$f[pv <= alpha]))
}

# Permutation p-values and flagging rates for every active unit (NA
# elsewhere). cnt_b is the pattern whose count is tested: the test pattern,
# or the observed pattern against known shares q. Units with the same counts
# (or, against known shares, the same count and share) share a calculation.
perm_tests <- function(cnt_a, cnt_b, active, alpha, type, test = "shares",
                       q = NULL) {
  n  <- length(cnt_b)
  # Totals as doubles: m * Nb in unit_null() overflows R's integer range
  # (about 2.1e9) once a unit's pooled count times a pattern total exceeds it
  Na <- as.numeric(sum(cnt_a))
  Nb <- as.numeric(sum(cnt_b))
  p <- att <- rep(NA_real_, n)
  idx <- which(active)
  if (!length(idx)) return(list(p = p, att = att))
  key <- if (test == "known") paste(cnt_b[idx], q[idx]) else
    paste(cnt_a[idx], cnt_b[idx])
  first <- !duplicated(key)
  res <- vapply(idx[first], function(i)
    unit_test(unit_null(test, cnt_a[i], cnt_b[i], Na, Nb, q[i]), cnt_b[i],
              type, alpha), numeric(2))
  pos <- match(key, key[first])
  p[idx]   <- res[1L, pos]
  att[idx] <- res[2L, pos]
  list(p = p, att = att)
}

# Probability function of a Poisson-binomial count: the number of flagged
# units when unit i is flagged independently with probability a[i].
pb_pmf <- function(a) {
  n <- length(a)
  f <- numeric(n + 1L)
  f[1L] <- 1
  for (j in seq_len(n)) {
    ix <- seq_len(j + 1L)
    f[ix] <- f[ix] * (1 - a[j]) + c(0, f[seq_len(j)]) * a[j]
  }
  f
}

# -- Degree of similarity under the permutation test --------------------------

# p-value of one unit when the moved pattern has count t there and the held
# pattern count h. moved_is_b: the moved pattern is the drawn (test) pattern.
sd_pvalue <- function(test, h, t, Nh, Nm, moved_is_b, type, q = NULL) {
  if (test == "known") {
    nl <- unit_null("known", 0, t, 0, Nm, q)
  } else {
    a <- if (moved_is_b) h else t
    b <- if (moved_is_b) t else h
    if (a + b == 0) return(1)
    nl <- unit_null(test, a, b, if (moved_is_b) Nh else Nm,
                    if (moved_is_b) Nm else Nh)
  }
  x  <- if (test == "known" || moved_is_b) t else h
  pv <- pv_support(nl$k, nl$f, nl$E)[[type]]
  j  <- match(x, nl$k)
  if (is.na(j)) 0 else pv[j]
}

# Whole-event allocation of `total` in proportion to w (largest remainder).
alloc_int <- function(total, w) {
  if (total <= 0 || !length(w)) return(numeric(length(w)))
  w <- if (sum(w) > 0) w / sum(w) else rep(1 / length(w), length(w))
  x <- floor(total * w + 1e-9)
  r <- total - sum(x)
  if (r > 0) {
    o <- order(-(total * w - x))[seq_len(r)]
    x[o] <- x[o] + 1
  }
  x
}

# One direction of the S_D search: the held pattern stays as observed and
# the moved pattern is redistributed, its total unchanged.
#
# 1. Each flagged unit's count of the moved pattern is changed by the
#    smallest amount that raises its p-value above alpha: counts are tried
#    one event at a time from the observed count towards the count of no
#    difference, and the first accepted count is the target. Discreteness
#    makes the accepted counts a set with occasional gaps, which this finds.
# 2. S >= 1 - alpha allows floor(alpha * n) of the n eligible units to stay
#    flagged. Units with a surplus must give up E events in total and units
#    with a deficit must gain F, and the smallest redistribution moves
#    max(E, F). Leaving the k largest surpluses and the floor(alpha * n) - k
#    largest deficits in place, k is chosen to minimise max(E, F).
# 3. The difference between E and F is placed in, or taken from, the units
#    left flagged (or, if none may be, units that stay unflagged), so the
#    total is kept, and the redistributed counts are tested again.
sd_one_direction <- function(test, held, moved, active, alpha, type,
                             moved_is_b, q = NULL) {
  Nh <- as.numeric(sum(held))    # doubles: held[i] * Nm overflows integers
  Nm <- as.numeric(sum(moved))
  n_el <- sum(active)
  m_allow <- floor(alpha * n_el + 1e-9)
  pf <- function(i, t) sd_pvalue(test, held[i], t, Nh, Nm, moved_is_b, type,
                                 q[i])
  centre <- function(i) {
    if (test == "known") return(round(Nm * q[i]))
    if (Nh > 0) round(held[i] * Nm / Nh) else 0
  }

  over <- under <- numeric(length(moved))
  target <- moved
  for (i in which(active)) {
    x <- moved[i]
    if (pf(i, x) > alpha) next
    cn <- centre(i)
    step <- if (x > cn) -1 else 1
    t <- x
    repeat {
      t <- t + step
      if (t < 0 || t > Nm) { t <- cn; break }
      if (pf(i, t) > alpha) break
    }
    target[i] <- t
    if (t < x) over[i] <- x - t else under[i] <- t - x
  }

  io <- which(over > 0)
  io <- io[order(-over[io])]
  iu <- which(under > 0)
  iu <- iu[order(-under[iu])]
  cum_o <- c(0, cumsum(over[io]))
  cum_u <- c(0, cumsum(under[iu]))
  E_sum <- sum(over)
  F_sum <- sum(under)
  ks <- 0:m_allow
  cost <- vapply(ks, function(k)
    max(E_sum - cum_o[min(k, length(io)) + 1L],
        F_sum - cum_u[min(m_allow - k, length(iu)) + 1L]), numeric(1))
  k <- ks[which.min(cost)]
  moved_n <- min(cost)
  ex <- logical(length(moved))
  ex[io[seq_len(min(k, length(io)))]] <- TRUE
  ex[iu[seq_len(min(m_allow - k, length(iu)))]] <- TRUE

  # Redistributed counts: targets for the units brought below the threshold,
  # then the balance in whole events
  new <- moved
  fix <- active & !ex
  new[fix] <- target[fix]
  gap <- Nm - sum(new)
  if (gap != 0 && any(ex)) {
    ie <- which(ex)
    if (gap > 0) {
      new[ie] <- new[ie] + alloc_int(gap, new[ie] + 1)
    } else {
      take <- min(-gap, sum(new[ie]))
      new[ie] <- new[ie] - alloc_int(take, new[ie])
    }
    gap <- Nm - sum(new)
  }
  if (gap != 0) {
    # No unit may stay flagged, or not enough events there: step one event
    # at a time into, or out of, units that stay unflagged
    cand <- which(fix)
    cand <- cand[order(-held[cand])]
    dir  <- sign(gap)
    for (e in seq_len(abs(gap))) {
      done <- FALSE
      for (i in cand) {
        t2 <- new[i] + dir
        if (t2 < 0) next
        if (pf(i, t2) > alpha) {
          new[i] <- t2
          done <- TRUE
          break
        }
      }
      if (!done) break
    }
    gap <- Nm - sum(new)
  }
  if (gap != 0)
    return(list(share = NA_real_, events = NA_real_, left = NA_integer_,
                s_retest = NA_real_, shares = NULL))

  # Retest on the eligible units of the observed patterns
  rt <- if (test == "known") {
    perm_tests(numeric(length(new)), new, active, alpha, type, "known", q)
  } else if (moved_is_b) {
    perm_tests(held, new, active & (held + new) > 0, alpha, type, test)
  } else {
    perm_tests(new, held, active & (held + new) > 0, alpha, type, test)
  }
  n_flag <- sum(active & !is.na(rt$p) & rt$p <= alpha)
  list(share = moved_n / Nm, events = moved_n, left = sum(ex),
       s_retest = 1 - n_flag / n_el, shares = new / Nm)
}

# S_D under the permutation test. Both patterns are moved in turn, or only
# the observed one against known shares. Deterministic: no resampling.
similarity_perm <- function(counts_a, counts_b, active, base_name, test_name,
                            alpha, type, test = "shares", q = NULL,
                            observed_name = NULL) {
  dirs <- if (test == "known") {
    list(list(lab = observed_name, held = numeric(length(counts_b)),
              moved = counts_b, mib = TRUE))
  } else {
    list(list(lab = base_name, held = counts_b, moved = counts_a,
              mib = FALSE),
         list(lab = test_name, held = counts_a, moved = counts_b, mib = TRUE))
  }
  res <- lapply(dirs, function(d)
    sd_one_direction(test, d$held, d$moved, active, alpha, type, d$mib, q))
  directions <- data.frame(
    moved        = vapply(dirs, `[[`, character(1), "lab"),
    share        = vapply(res, `[[`, numeric(1), "share"),
    events       = vapply(res, `[[`, numeric(1), "events"),
    flagged_left = vapply(res, function(r) as.integer(r$left), integer(1)),
    s_retest     = vapply(res, `[[`, numeric(1), "s_retest"),
    stringsAsFactors = FALSE)
  shares <- stats::setNames(lapply(res, `[[`, "shares"), directions$moved)
  best <- suppressWarnings(min(directions$share, na.rm = TRUE))
  list(s_index_d = if (is.finite(best)) 1 - best else NA_real_,
       directions = directions, shares = shares, alpha = alpha,
       pvalue_type = type, method = "permutation")
}
