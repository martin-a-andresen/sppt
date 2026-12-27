# Shape of a fitted quadratic in period, g(t) = A t^2 + B t + C over periods
# 1, ..., T, used by sppt_series() and sppt_longitudinal().
#   - peak (A < 0) or dip (A > 0): a significant quadratic term, a turning
#     point (vertex) that rounds to a period k strictly inside the series,
#     and, when the linear trend is also significant, the turn shown in the
#     data: turn_ok() confirms that period k is significantly above (peak)
#     or below (dip) both the first and the last period. Without this check,
#     curved trends (a rise that flattens, an inverse-shaped fall) would be
#     read as peaks and dips, since their fitted quadratic turns inside the
#     series too.
#   - increasing or decreasing: a significant linear trend, or a significant
#     quadratic term whose turn is outside the series. With a significant
#     quadratic term the direction comes from the fitted curve and the
#     curve is "flattening" (the fitted slope smaller in size at the end
#     than at the start) or "steepening"; otherwise "linear".
# Returns NA for units with none of these.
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
    shown <- inside
    chk <- inside & lin_sig[q]
    if (any(chk) && !is.null(turn_ok))
      shown[chk] <- turn_ok(q[chk], as.integer(rt[chk]), A[q[chk]] < 0)
    pk <- q[shown]
    cls[pk]  <- ifelse(A[pk] < 0, "peak", "dip")
    turn[pk] <- as.integer(rt[shown])
    mo <- q[!shown]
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

# Counts of units by Jenks class of the first period and by class, with the
# trends split by curve. cls: class per unit; crv: curve per unit; bi: the
# baseline_interval factor; x1: first-period counts; episodes: include the
# episode column.
class_by_jenks <- function(cls, crv, bi, x1, episodes = TRUE) {
  keep <- !is.na(bi)
  cnt <- function(sel) as.vector(tapply(sel[keep], bi[keep], sum))
  is <- function(k, c = NULL) cls == k & (if (is.null(c)) TRUE else
    (!is.na(crv) & crv == c))
  out <- data.frame(
    baseline_interval = levels(bi),
    Min_Count = as.vector(tapply(x1[keep], bi[keep], min)),
    Max_Count = as.vector(tapply(x1[keep], bi[keep], max)),
    stable = cnt(is("stable")),
    linear_increasing = cnt(is("increasing", "linear")),
    linear_decreasing = cnt(is("decreasing", "linear")),
    flattening_increasing = cnt(is("increasing", "flattening")),
    flattening_decreasing = cnt(is("decreasing", "flattening")),
    steepening_increasing = cnt(is("increasing", "steepening")),
    steepening_decreasing = cnt(is("decreasing", "steepening")),
    peak = cnt(is("peak")), dip = cnt(is("dip")),
    episode = cnt(is("episode")), volatile = cnt(is("volatile")),
    no_events = cnt(is("no events")), stringsAsFactors = FALSE)
  if (!episodes) out$episode <- NULL
  out <- out[!is.na(out$Min_Count), , drop = FALSE]
  out[is.na(out)] <- 0L
  rownames(out) <- NULL
  out
}

# Lines of the class-by-Jenks table with a two-row header: groups (linear,
# quadratic flattening, steepening and turning) over increasing and
# decreasing, or peak and dip.
class_by_jenks_lines <- function(jt) {
  w <- 5L
  iw <- max(8L, nchar(jt$baseline_interval))
  num <- function(v) formatC(as.integer(v), width = w)
  grp <- list(c("stable", "", "stable"),
              c("linear_increasing", "Linear", "incr"),
              c("linear_decreasing", "", "decr"),
              c("flattening_increasing", "Quad, flat", "incr"),
              c("flattening_decreasing", "", "decr"),
              c("steepening_increasing", "Quad, steep", "incr"),
              c("steepening_decreasing", "", "decr"),
              c("peak", "Quad, turn", "peak"), c("dip", "", "dip"),
              c("episode", "", "epis"), c("volatile", "", "volat"),
              c("no_events", "", "none"))
  grp <- Filter(function(g) g[1] %in% names(jt), grp)
  top <- formatC("", width = iw, flag = "-")
  sub <- formatC("interval", width = iw, flag = "-")
  i <- 1L
  while (i <= length(grp)) {
    g <- grp[[i]]
    if (nzchar(g[2])) {                     # a pair under one group label
      top <- paste0(top, " ", formatC(g[2], width = 2L * w + 1L, flag = "-"))
      sub <- paste0(sub, " ", formatC(g[3], width = w), " ",
                    formatC(grp[[i + 1L]][3], width = w))
      i <- i + 2L
    } else {
      top <- paste0(top, " ", formatC("", width = w))
      sub <- paste0(sub, " ", formatC(g[3], width = w))
      i <- i + 1L
    }
  }
  rows <- vapply(seq_len(nrow(jt)), function(r) {
    paste0(formatC(jt$baseline_interval[r], width = iw, flag = "-"),
           paste0(" ", vapply(grp, function(g) num(jt[[g[1]]][r]),
                              character(1)), collapse = ""))
  }, character(1))
  c(top, sub, rows)
}
