# Shape of a fitted quadratic in period, g(t) = A t^2 + B t + C over periods
# 1, ..., T, used by sppt_series() and sppt_longitudinal(). With a
# significant quadratic term whose turning point rounds to a period k
# strictly inside the series:
#   - with no significant linear trend: a peak (A < 0) or a dip (A > 0);
#   - with a significant linear trend: a peak or a dip only if turn_ok()
#     confirms the turn in the data (for sppt_series(), the share at k
#     significantly above, for a peak, or below, for a dip, the shares in
#     both the first and the last period); otherwise a curved trend.
# A quadratic cannot tell a floor or ceiling at one end (zeros for a few
# periods, then a steep rise) from a turn, which is what the check in the
# data guards against. A significant quadratic term with the turn outside
# the series, or an unconfirmed turn, gives a curved increase or decrease:
# "flattening" when the fitted slope is smaller in size at the end than at
# the start and "steepening" otherwise. Without a significant quadratic
# term, a significant linear trend gives a linear increase or decrease.
# Returns NA for units with neither.
trend_shape <- function(A, B, lin_sig, quad_sig, lin_dir, T_,
                        turn_ok = NULL) {
  k <- length(lin_sig)
  cls   <- rep(NA_character_, k)
  curve <- rep(NA_character_, k)
  turn  <- rep(NA_integer_, k)
  q <- which(quad_sig & !is.na(A) & !is.na(B) & A != 0)
  if (length(q)) {
    ts <- -B[q] / (2 * A[q])
    rt <- round(ts)
    inside <- is.finite(ts) & rt >= 2 & rt <= T_ - 1
    chk <- inside & lin_sig[q]
    if (any(chk) && !is.null(turn_ok))
      inside[chk] <- turn_ok(q[chk], as.integer(rt[chk]), A[q[chk]] < 0)
    pk <- q[inside]
    cls[pk]  <- ifelse(A[pk] < 0, "peak", "dip")
    turn[pk] <- as.integer(rt[inside])
    mo <- q[!inside]
    if (length(mo)) {
      g1 <- A[mo] + B[mo]
      gT <- A[mo] * T_^2 + B[mo] * T_
      cls[mo]   <- ifelse(gT > g1, "increasing", "decreasing")
      s1 <- abs(2 * A[mo] + B[mo])
      sT <- abs(2 * A[mo] * T_ + B[mo])
      curve[mo] <- ifelse(sT < s1, "flattening", "steepening")
    }
  }
  l <- which(is.na(cls) & lin_sig & !is.na(lin_dir) & lin_dir != 0)
  cls[l]   <- ifelse(lin_dir[l] > 0, "increasing", "decreasing")
  curve[l] <- "linear"
  list(class = cls, curve = curve, turning = turn)
}

# Two-period test (the SPPT-p unit test): is the share (test = "shares") or
# count (test = "counts") in period b above (+1) or below (-1) that in period
# a, at alpha? 0 when not significant. Vectorised over units.
pair_share_dir <- function(xa, xb, Na, Nb, type, alpha, test = "shares") {
  vapply(seq_along(xa), function(i) {
    if (xa[i] + xb[i] == 0) return(0)
    nl <- unit_null(test, xa[i], xb[i], Na[i], Nb[i])
    p  <- pv_support(nl$k, nl$f, nl$E)[[type]][match(xb[i], nl$k)]
    if (!is.na(p) && p <= alpha) sign(xb[i] - nl$E) else 0
  }, numeric(1))
}
