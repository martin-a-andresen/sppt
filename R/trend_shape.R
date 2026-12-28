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
class_by_jenks <- function(cls, crv, bi, x1, episodes = TRUE,
                           quadratic = TRUE) {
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
  # With linear trends only, the curved and turning classes cannot occur
  if (!quadratic)
    out[c("flattening_increasing", "flattening_decreasing",
          "steepening_increasing", "steepening_decreasing", "peak",
          "dip")] <- NULL
  out <- out[!is.na(out$Min_Count), , drop = FALSE]
  out[is.na(out)] <- 0L
  rownames(out) <- NULL
  out
}

# Lines of the class-by-Jenks table with a two-row header and vertical
# lines between the groups: each pair (increasing and decreasing, or peak
# and dip) sits between one pair of lines under its group label.
class_by_jenks_lines <- function(jt) {
  w <- 5L
  iw <- max(8L, nchar(jt$baseline_interval))
  groups <- list(
    list("", c(stable = "stable")),
    list("Linear", c(linear_increasing = "incr", linear_decreasing = "decr")),
    list("Quad, flat", c(flattening_increasing = "incr",
                         flattening_decreasing = "decr")),
    list("Quad, steep", c(steepening_increasing = "incr",
                          steepening_decreasing = "decr")),
    list("Quad, turn", c(peak = "peak", dip = "dip")),
    list("", c(episode = "episode")),
    list("Volatile", c(volatile = "(no trend)")),
    list("", c(no_events = "none")))
  groups <- Filter(function(g) all(names(g[[2]]) %in% names(jt)), groups)
  centre <- function(x, width) {
    pad <- width - nchar(x); l <- pad %/% 2
    paste0(strrep(" ", max(l, 0)), x, strrep(" ", max(pad - l, 0)))
  }
  cw <- lapply(groups, function(g) pmax(w, nchar(g[[2]])))  # column widths
  cell <- function(vals, widths)
    paste0(" ", paste(mapply(function(v, wd) formatC(v, width = wd), vals,
                             widths), collapse = " "), " ")
  gw <- vapply(cw, function(x) sum(x) + length(x) + 1L, integer(1))
  gw <- pmax(gw, vapply(groups, function(g) nchar(g[[1]]) + 2L, integer(1)))
  pad_to <- function(x, width) paste0(x, strrep(" ", max(width - nchar(x), 0)))
  top <- paste0(strrep(" ", iw), " |",
                paste0(vapply(seq_along(groups), function(k)
                  centre(groups[[k]][[1]], gw[k]), character(1)),
                  collapse = "|"), "|")
  sub <- paste0(formatC("interval", width = iw, flag = "-"), " |",
                paste0(vapply(seq_along(groups), function(k)
                  pad_to(cell(unname(groups[[k]][[2]]), cw[[k]]), gw[k]),
                  character(1)), collapse = "|"), "|")
  rule <- gsub("\\|", "+", gsub("[^|]", "-", sub))
  rows <- vapply(seq_len(nrow(jt)), function(r)
    paste0(formatC(jt$baseline_interval[r], width = iw, flag = "-"), " |",
           paste0(vapply(seq_along(groups), function(k)
             pad_to(cell(as.integer(unlist(jt[r, names(groups[[k]][[2]])])),
                         cw[[k]]), gw[k]), character(1)),
             collapse = "|"), "|"), character(1))
  c(top, sub, rule, rows)
}

# Clusters of trends beyond chance: the cluster test of sppt() on the map of
# increasing (1) and decreasing (-1) units, other tested units 0 and units
# with no events NA. Under the null of a constant share, units are classed
# increasing or decreasing at about alpha or less, the rate the test's
# chance ceiling assumes. Shared by sppt_series() and sppt_longitudinal().
trend_clusters <- function(geom, cls, alpha, rule = "one_gap", nsim = 999L,
                           corrected = FALSE) {
  dir <- ifelse(is.na(cls) | cls == "no events", NA_integer_,
                ifelse(cls == "increasing", 1L,
                       ifelse(cls == "decreasing", -1L, 0L)))
  if (is.null(geom) || !inherits(geom, "sf"))
    return(list(dir = dir, note =
      "not computed: the cluster test needs an sf object with polygons or lines"))
  if (!has_contiguity(geom))
    return(list(dir = dir, note =
      "not computed: the cluster test needs polygon or line geometry"))
  if (sum(!is.na(dir)) == 0L) return(list(dir = dir))
  cl <- tryCatch(
    cluster_test(geom, dir, alpha, rule = rule, nsim = nsim),
    error = function(e) {
      warning("Trend cluster test failed: ", conditionMessage(e),
              call. = FALSE)
      NULL
    })
  if (is.null(cl)) return(list(dir = dir))
  list(dir = dir, cluster_id = cl$significant,
       summary = cluster_summary(cl, dir, corrected = corrected))
}

trend_cluster_lines <- function(tc, label = "Trend clusters") {
  if (is.null(tc)) return("")
  if (!is.null(tc$note)) return(field_lines(label, tc$note))
  if (is.null(tc$summary)) return("")
  cluster_lines(tc$summary, labels = c(up = "increasing",
                                       down = "decreasing"),
                label = label)
}
