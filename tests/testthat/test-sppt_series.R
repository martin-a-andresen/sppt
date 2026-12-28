test_that("the exact null is a probability distribution", {
  for (Nt in list(c(50, 50, 50, 50), c(100, 85, 70, 60), c(3, 40, 7, 90, 12))) {
    for (n in 1:6) {
      sp <- omnibus_support(n, Nt)
      expect_equal(sum(sp$w), 1, tolerance = 1e-12)
      expect_true(all(rowSums(sp$X) == n))
      expect_true(all(sp$X <= rep(Nt, each = nrow(sp$X))))
    }
  }
  # an upper bound that binds: a period with fewer events than the unit
  sp <- omnibus_support(4, c(2, 30, 30))
  expect_true(all(sp$X[, 1] <= 2))
  expect_equal(sum(sp$w), 1, tolerance = 1e-12)
})

test_that("exact p-values are valid: P(p <= t) <= t", {
  Nt <- c(100, 85, 70, 60, 50, 45)          # a declining city
  B  <- omnibus_basis(Nt / sum(Nt))
  for (n in c(2, 5, 9)) {
    sp <- omnibus_support(n, Nt)
    st <- omnibus_stats(sp$X, n, Nt, B)
    for (v in list(st$Q, abs(st$Z1), abs(st$Z2), st$Res, st$M, st$Sc)) {
      p <- omnibus_tail(v, sp$w, v)$exact
      for (t in unique(p)) expect_lte(sum(sp$w[p <= t]), t + 1e-12)
    }
  }
})

test_that("contrasts are orthonormal under q and partition the omnibus", {
  Nt <- c(100, 85, 70, 60, 50, 45, 40)
  q  <- Nt / sum(Nt)
  B  <- omnibus_basis(q)
  expect_equal(sum(q * B[, 1]), 0, tolerance = 1e-12)
  expect_equal(sum(q * B[, 1]^2), 1, tolerance = 1e-12)
  expect_equal(sum(q * B[, 1] * B[, 2]), 0, tolerance = 1e-12)
  n  <- 6
  sp <- omnibus_support(n, Nt)
  st <- omnibus_stats(sp$X, n, Nt, B)
  w  <- sp$w
  expect_equal(sum(w * st$Z1), 0, tolerance = 1e-10)
  expect_equal(sum(w * st$Z1^2), 1, tolerance = 1e-10)
  expect_equal(sum(w * st$Z2^2), 1, tolerance = 1e-10)
  expect_equal(sum(w * st$Z1 * st$Z2), 0, tolerance = 1e-10)
  expect_equal(st$Q, st$Z1^2 + st$Z2^2 + st$Res, tolerance = 1e-10)
  expect_equal(sum(w * st$Q), length(Nt) - 1, tolerance = 1e-10)
})

test_that("with two periods it reproduces the pairwise permutation test", {
  cc <- c("BNEC2019", "BNEC2021")
  for (pt in c("exact", "mid")) {
    pw <- sppt(vancouver_ct, group_col = "id", count_col = cc, seed = 1,
               pvalue_type = pt, verbose = FALSE, create_maps = FALSE)
    om <- sppt_series(vancouver_ct, group_col = "id", count_col = cc,
                       verbose = FALSE)
    col <- if (pt == "exact") "BNEC_p_omnibus" else "BNEC_p_omnibus_mid"
    # sppt() stores p-values to 6 significant digits
    expect_equal(signif(om[[col]], 6), pw$pvalue)
    lin <- if (pt == "exact") "BNEC_p_linear" else "BNEC_p_linear_mid"
    expect_equal(signif(om[[lin]], 6), pw$pvalue)
  }
  expect_true(all(om$BNEC_route == "exact"))
})

test_that("Monte Carlo agrees with exact enumeration", {
  d <- data.frame(id = 1:3, y1 = c(3, 0, 1), y2 = c(1, 2, 1), y3 = c(0, 1, 2),
                  y4 = c(0, 2, 0), y5 = c(1, 0, 1))
  d <- rbind(d, data.frame(id = 4, y1 = 90, y2 = 80, y3 = 70, y4 = 65, y5 = 60))
  ex <- sppt_series(d, "id", paste0("y", 1:5), verbose = FALSE)
  mc <- sppt_series(d, "id", paste0("y", 1:5), route = "monte_carlo",
                     R = 99999, seed = 1, verbose = FALSE)
  expect_true(all(ex$y_route[1:3] == "exact"))
  expect_true(all(mc$y_route == "monte_carlo"))
  for (s in c("p_omnibus", "p_linear", "p_quadratic", "p_residual", "p_max",
              "p_combined"))
    expect_equal(mc[[paste0("y_", s)]][1:3], ex[[paste0("y_", s)]][1:3],
                 tolerance = 0.01)
})

test_that("units with no events are not tested, and inputs are checked", {
  d <- data.frame(id = 1:3, a1 = c(0, 4, 2), a2 = c(0, 1, 3), a3 = c(0, 0, 5))
  o <- sppt_series(d, "id", c("a1", "a2", "a3"), verbose = FALSE)
  expect_equal(o$a_category[1], "no events")
  expect_true(is.na(o$a_p_omnibus[1]))
  expect_true(all(!is.na(o$a_p_omnibus[2:3])))
  expect_error(sppt_series(d, "id", "a1"), "at least 2")
  d$a2[2] <- -1
  expect_error(sppt_series(d, "id", c("a1", "a2")), "non-negative")
  d2 <- data.frame(id = 1:2, b1 = c(1, 2), b2 = c(0, 0))
  expect_error(sppt_series(d2, "id", c("b1", "b2")), "no events")
})

test_that("planted trends, episodes and stable units", {
  M <- rbind(round(seq(5, 60, length.out = 10)),          # rising share
             c(20, 20, 20, 20, 90, 20, 20, 20, 20, 20),    # spike in year 5
             rep(20, 10))                                  # constant share
  M <- rbind(M, 2000 - colSums(M))
  d <- data.frame(id = 1:4, M)
  names(d)[-1] <- paste0("x", 2011:2020)
  o <- sppt_series(d, "id", names(d)[-1], seed = 1, verbose = FALSE)
  expect_equal(o$x_category[1], "increasing")
  expect_equal(o$x_category[3], "stable")
  # The spike is located and its residual is significant; a spike in the
  # middle of the series also loads on the quadratic contrast (see the
  # classification note in the help)
  expect_equal(o$x_max_period[2], "x2015")
  expect_lte(o$x_p_residual_mid[2], 0.05)
})

test_that("Monte Carlo mid-p counts ties at half weight", {
  ct <- sf::st_drop_geometry(vancouver_ct)
  yrs <- paste0("BNER", 2003:2025)
  C <- as.matrix(ct[, yrs]); Nt <- colSums(C)
  i <- which(rowSums(C) > 30 & rowSums(C) < 200)[1]; nn <- sum(C[i, ])
  set.seed(5); Qd <- omnibus_Q(omnibus_draws(nn, Nt, 999L), nn, Nt)
  Qo <- omnibus_Q(C[i, , drop = FALSE], nn, Nt)
  set.seed(5)
  r <- omnibus_core(C[i, , drop = FALSE], Nt, route = "monte_carlo", R = 999L)
  expect_equal(r$table$p_omnibus, (1 + sum(Qd >= Qo)) / 1000)
  expect_equal(r$table$p_omnibus_mid,
               (0.5 + sum(Qd > Qo) + 0.5 * sum(Qd == Qo)) / 1000)
  expect_lt(r$table$p_omnibus_mid, r$table$p_omnibus)
})

test_that("asymptotic routes replace Monte Carlo above the cutoffs only", {
  ct <- sf::st_drop_geometry(vancouver_ct)
  yrs <- paste0("BNER", 2003:2025)
  o <- as.data.frame(sppt_series(ct, "id", yrs, R = 199, seed = 1,
                                  verbose = FALSE))
  big <- o$BNER_n >= 500
  expect_true(all(o$BNER_route[big] == "chisq"))
  expect_true(all(o$BNER_route[!big] %in% c("exact", "monte_carlo")))
  expect_equal(o$BNER_p_omnibus[big],
               pchisq(o$BNER_Q[big], 22, lower.tail = FALSE))
  expect_equal(o$BNER_p_residual[big],
               pchisq(o$BNER_Q[big] - o$BNER_z_linear[big]^2 -
                        o$BNER_z_quadratic[big]^2, 20, lower.tail = FALSE))
  mid <- o$BNER_n >= 50 & o$BNER_route == "monte_carlo"
  expect_equal(o$BNER_p_linear[mid], 2 * pnorm(-abs(o$BNER_z_linear[mid])))
  # off, and never under a correction
  o2 <- as.data.frame(sppt_series(ct, "id", yrs, R = 199, seed = 1,
                                   asymptotic = FALSE, verbose = FALSE))
  expect_false(any(o2$BNER_route == "chisq"))
  o3 <- suppressWarnings(suppressMessages(
    sppt_series(ct, "id", yrs, R = 199, R_max = 199, seed = 1,
                 correction = "BH", verbose = FALSE)))
  expect_false(any(as.data.frame(o3)$BNER_route == "chisq"))
  expect_error(sppt_series(ct, "id", yrs, asymptotic = c(a = 1, b = 2),
                            verbose = FALSE), "names")
})

test_that("a correction refines the floor, adjusts and gates the classes", {
  set.seed(3)
  Nt_true <- c(400, 380, 350, 300, 280, 250, 220, 200, 180, 150)
  U <- 300
  C <- t(sapply(seq_len(U), function(i) rmultinom(1, 20, Nt_true)))
  C[1, ] <- c(0, 0, 0, 1, 2, 4, 8, 12, 15, 18)        # strong rise
  d <- data.frame(id = seq_len(U), C)
  names(d)[-1] <- paste0("Y", 1:10)
  cnt <- paste0("Y", 1:10)
  o <- suppressMessages(sppt_series(d, "id", cnt, R = 99, seed = 2,
                                     correction = "BY", verbose = FALSE))
  t1 <- as.data.frame(o)
  thr <- 0.05 / (U * sum(1 / seq_len(U)))
  expect_true("Y_p_combined_adj" %in% names(t1))
  expect_lte(t1$Y_p_combined[1], thr)                 # below the BY threshold
  expect_equal(t1$Y_p_combined_adj,
               p.adjust(t1$Y_p_combined, "BY"))         # exact p under "auto"
  expect_true(t1$Y_category[1] %in% c("increasing", "volatile"))
  ch <- t1$Y_p_combined_adj <= 0.05
  expect_true(all(t1$Y_category[!ch] == "stable"))
  expect_true(attr(o, "series")$refined_totals >= 1)
  # capped refinement warns
  expect_warning(suppressMessages(
    sppt_series(d, "id", cnt, R = 99, R_max = 999, seed = 2,
                 correction = "BY", verbose = FALSE)), "floor")
  expect_warning(suppressMessages(
    sppt_series(d, "id", cnt, R = 99, seed = 2, correction = "BH",
                 pvalue_type = "mid", verbose = FALSE)), "Mid-p")
  expect_error(sppt_series(d, "id", cnt, correction = "fdr",
                            verbose = FALSE), "correction")
})

test_that("plot draws named or flagged units with the band", {
  o <- sppt_series(vancouver_ct, "id", paste0("BNER", 2016:2025), R = 199,
                    seed = 1, verbose = FALSE)
  pdf(NULL); on.exit(dev.off())
  g <- plot(o, units = o$id[1:2])
  expect_s3_class(g, "ggplot")
  d <- g$data
  expect_equal(nrow(d), 20)
  expect_true(all(d$lower <= d$expected & d$expected <= d$upper))
  expect_warning(plot(o, max_units = 2), "first 2")
  expect_error(plot(o, units = "no such unit"), "not found")
})

test_that("rule C calls strong single-period spikes episodes", {
  M <- rbind(c(20, 20, 20, 20, 90, 20, 20, 20, 20, 20),    # spike in year 5
             c(20, 90, 20, 20, 20, 20, 20, 20, 20, 20),    # spike in year 2
             round(seq(5, 60, length.out = 10)))           # rising share
  M <- rbind(M, 2000 - colSums(M))
  d <- data.frame(id = 1:4, M)
  names(d)[-1] <- paste0("x", 2011:2020)
  o <- as.data.frame(sppt_series(d, "id", names(d)[-1], seed = 1,
                                  verbose = FALSE))
  expect_equal(o$x_category[1:2], c("episode", "episode"))
  expect_equal(o$x_episode_period[1:2], c("x2015", "x2012"))
  expect_gte(o$x_max_share[1], 0.6)
  expect_equal(o$x_category[3], "increasing")            # trend unchanged
  expect_lt(o$x_max_share[3], 0.6)
  # the share is the max period's Pearson component over the total
  E <- o$x_n[1] * colSums(d[, -1]) / sum(d[, -1])
  P <- (unlist(d[1, -1]) - E)^2 / E
  expect_equal(o$x_max_share[1], unname(P[5] / sum(P)))
  # without the step, the precedence rule calls them a peak and a trend
  o0 <- as.data.frame(sppt_series(d, "id", names(d)[-1], seed = 1,
                                   episode_share = NULL, verbose = FALSE))
  expect_false(any(o0$x_category[1:2] == "episode"))
  expect_error(sppt_series(d, "id", names(d)[-1], episode_share = 2,
                            verbose = FALSE), "episode_share")
})

test_that("the turning point separates peaks and dips from curved trends", {
  tt <- 1:12
  shapes <- rbind(
    early_peak = round(40 * exp(-((tt - 4) / 2.5)^2) + 8),      # peak at 4
    late_dip   = round(60 - 45 * exp(-((tt - 8) / 2.5)^2)),     # dip at 8
    log_rise   = round(10 + 25 * log(tt)),                      # flattening
    exp_rise   = round(3 * exp(0.25 * tt)),                     # steepening
    inv_fall   = round(5 * (30 + 40 * exp(-0.3 * tt))),         # flattening
    floor_rise = c(0, 0, 0, 0, 1, 2, 4, 8, 12, 16, 20, 25))     # floor, then up
  M <- rbind(shapes, 50000 - colSums(shapes))                   # flat totals
  d <- data.frame(id = seq_len(nrow(M)), M)
  names(d)[-1] <- paste0("y", 2001:2012)
  o <- as.data.frame(sppt_series(d, "id", names(d)[-1], seed = 1,
                                  verbose = FALSE))
  cls <- setNames(o$y_category[1:6], rownames(shapes))
  crv <- setNames(o$y_curve[1:6], rownames(shapes))
  expect_equal(unname(cls["early_peak"]), "peak")
  expect_true(o$y_turning_period[1] %in% c("y2003", "y2004", "y2005"))
  expect_equal(unname(cls["late_dip"]), "dip")
  expect_true(o$y_turning_period[2] %in% c("y2007", "y2008", "y2009"))
  expect_equal(unname(cls[c("log_rise", "exp_rise", "floor_rise")]),
               rep("increasing", 3))
  expect_equal(unname(crv[c("log_rise", "exp_rise")]),
               c("flattening", "steepening"))
  expect_equal(unname(cls["inv_fall"]), "decreasing")
  expect_equal(unname(crv["inv_fall"]), "flattening")
  # the fitted curve of the floor then rise turns inside the series, but
  # the data show no fall before it
  expect_true(is.na(o$y_turning_period[6]))
})

test_that("volatile units have no trend, curve or episode", {
  zig <- rep(c(60, 20), 6)                                   # alternating
  M <- rbind(zig, rep(40, 12))
  M <- rbind(M, 50000 - colSums(M))
  d <- data.frame(id = 1:3, M); names(d)[-1] <- paste0("y", 2001:2012)
  o <- as.data.frame(sppt_series(d, "id", names(d)[-1], seed = 1,
                                  verbose = FALSE))
  expect_equal(o$y_category[1:2], c("volatile", "stable"))
  expect_true(is.na(o$y_curve[1]))
  expect_false(any(o$y_category == "irregular"))
})

test_that("Jenks classes of the first period match sppt_longitudinal()", {
  yrs <- paste0("BNER", 2016:2025)
  o <- sppt_series(vancouver_ct, "id", yrs, R = 199, seed = 1,
                   verbose = FALSE)
  l <- suppressWarnings(sppt_longitudinal(vancouver_ct, group_col = "id",
                                          count_col = yrs,
                                          create_maps = FALSE,
                                          create_time_plot = FALSE,
                                          verbose = FALSE))
  d <- sf::st_drop_geometry(l)
  expect_equal(attr(o, "series")$jenks_breaks, attr(l, "jenks_breaks"))
  expect_equal(o$BNER_jenks_level, d$BNER_jenks_level)
  expect_equal(as.character(o$BNER_baseline_interval),
               as.character(d$BNER_baseline_interval))
  jt <- attr(o, "series")$class_by_jenks
  cols <- setdiff(names(jt), c("baseline_interval", "Min_Count", "Max_Count"))
  expect_equal(sum(jt[, cols]), nrow(o))
  expect_equal(sum(jt$linear_increasing + jt$flattening_increasing +
                     jt$steepening_increasing),
               sum(o$BNER_category == "increasing"))
  expect_error(sppt_series(vancouver_ct, "id", yrs, jenks = 1,
                           verbose = FALSE), "jenks")
})

test_that("the combined p-value keeps falling shares under a correction", {
  # Steeply declining totals; one unit loses share over the series
  Nt_true <- round(2000 * 0.85^(0:11))
  set.seed(8)
  U <- 200
  C <- t(sapply(seq_len(U), function(i) rmultinom(1, 30, Nt_true)))
  f <- 2^(-(0:11) / 11 * 2)                            # share falls to a quarter
  C[1, ] <- as.vector(rmultinom(1, 150, Nt_true * f))
  d <- data.frame(id = seq_len(U), C); names(d)[-1] <- paste0("y", 1:12)
  o <- as.data.frame(suppressMessages(sppt_series(
    d, "id", names(d)[-1], R = 999, seed = 1, correction = "BH",
    verbose = FALSE)))
  # the combined p-value is never much above the smaller of the two parts'
  # reference p-values ordering, and here it carries the linear contrast
  expect_lt(o$y_p_combined[1], o$y_p_omnibus[1])
  expect_lte(o$y_p_combined_adj[1], 0.05)
  expect_equal(o$y_category[1], "decreasing")
  # with two periods the combined p-value is the omnibus p-value
  cc <- c("BNEC2019", "BNEC2021")
  om <- sppt_series(vancouver_ct, "id", cc, verbose = FALSE)
  expect_equal(om$BNEC_p_combined, om$BNEC_p_omnibus)
})

test_that("trend_type, trend clusters and the class map", {
  cc <- paste0("BNER", 2003:2025)
  q <- sppt_series(vancouver_da, "id", cc, R = 999, seed = 1,
                   create_maps = FALSE, verbose = FALSE)
  l <- sppt_series(vancouver_da, "id", cc, R = 999, seed = 1,
                   trend_type = "linear", create_maps = FALSE, verbose = FALSE)
  # the tests do not depend on trend_type; only the classes do
  expect_equal(q$BNER_p_omnibus, l$BNER_p_omnibus)
  expect_equal(q$BNER_p_combined, l$BNER_p_combined)
  expect_false(any(l$BNER_category %in% c("peak", "dip")))
  expect_true(all(l$BNER_curve[!is.na(l$BNER_curve)] == "linear"))
  # linear: a trend exactly when the linear contrast is significant and the
  # unit is not an episode
  lin <- l$BNER_p_linear_mid <= 0.05 & l$BNER_category != "episode"
  expect_equal(l$BNER_category %in% c("increasing", "decreasing"), lin)
  jt <- attr(l, "series")$class_by_jenks
  expect_false(any(c("peak", "flattening_increasing") %in% names(jt)))
  expect_output(print(l), "linear contrast only")
  # clusters: only increasing or decreasing units, counts match the summary
  info <- attr(q, "series")
  cl <- q$BNER_trend_cluster
  inside <- !is.na(cl)
  expect_true(all(q$BNER_category[inside] %in% c("increasing", "decreasing")))
  expect_equal(info$trend_clusters$summary$n_up,
               sum(inside & q$BNER_category == "increasing"))
  expect_output(print(q), "Trend clusters")
  m <- sppt_map(q, "class")
  expect_s3_class(m, "ggplot")
  expect_match(m$labels$subtitle, "outline|No cluster")
  expect_null(sppt_map(q, "class", title = FALSE)$labels$title)
  g <- suppressWarnings(plot(q, "class"))
  expect_s3_class(g, "ggplot")
  # create_maps stores the map; a data frame gets no clusters or map
  qm <- sppt_series(vancouver_ct, "id", cc[1:10], R = 999, seed = 1,
                    verbose = FALSE)
  expect_named(attr(qm, "sppt_maps"), "class")
  d <- sf::st_drop_geometry(vancouver_ct)
  qd <- sppt_series(d, "id", cc[1:10], R = 999, seed = 1, verbose = FALSE)
  expect_match(attr(qd, "series")$trend_clusters$note, "not computed")
  expect_null(attr(qd, "sppt_maps"))
  expect_error(sppt_map(qd, "class"), "sf")
  expect_error(sppt_series(vancouver_ct, "id", cc[1:5], trend_type = "x",
                           verbose = FALSE))
})

test_that("compare = 'counts' uses the multinomial null with equal probabilities", {
  Nt <- structure(c(50, 40, 30, 20, 15, 10), counts = TRUE)
  expect_equal(om_q(Nt), rep(1 / 6, 6))
  expect_equal(om_s2(7, Nt), 7)
  B <- omnibus_basis(om_q(Nt))
  sp <- omnibus_support(8, Nt)
  expect_equal(sum(sp$w), 1)
  expect_equal(sp$w, apply(sp$X, 1, dmultinom, prob = rep(1, 6)))
  st <- omnibus_stats(sp$X, 8, Nt, B)
  for (v in list(st$Q, abs(st$Z1), abs(st$Z2), st$M, st$Sc)) {
    p <- omnibus_tail(v, sp$w, v)$exact
    for (t in c(0.01, 0.05, 0.1))
      expect_lte(sum(sp$w[p <= t + 1e-12]), t + 1e-12)
  }
  # Q is the Pearson statistic of the counts against n / T
  x <- sp$X[17, ]
  expect_equal(st$Q[17], sum((x - 8 / 6)^2 / (8 / 6)))
  # two periods: the count test of sppt()
  s2 <- sppt_series(vancouver_ct, "id", c("BNER2003", "BNER2025"),
                    compare = "counts", route = "exact", max_support = 1e7,
                    verbose = FALSE, create_maps = FALSE)
  r2 <- sppt(vancouver_ct, "id", c("BNER2003", "BNER2025"),
             compare = "counts", pvalue_type = "mid", verbose = FALSE,
             create_maps = FALSE, clusters = FALSE)
  expect_equal(s2$BNER_p_omnibus_mid, r2$pvalue, tolerance = 1e-5)
  # a constant share in falling totals is stable in shares but decreasing
  # in counts
  Nt_true <- round(3000 * 0.9^(0:9))
  set.seed(4)
  C <- t(sapply(1:60, function(i) rmultinom(1, 40, Nt_true)))
  C[1, ] <- as.vector(rmultinom(1, 400, Nt_true))
  d <- data.frame(id = 1:60, C); names(d)[-1] <- paste0("y", 1:10)
  sh <- sppt_series(d, "id", names(d)[-1], R = 999, seed = 1,
                    verbose = FALSE)
  ct <- sppt_series(d, "id", names(d)[-1], compare = "counts", R = 999,
                    seed = 1, verbose = FALSE)
  expect_equal(sh$y_category[1], "stable")
  expect_equal(ct$y_category[1], "decreasing")
  expect_identical(attr(ct, "series")$compare, "counts")
  expect_output(print(ct), "constant count")
  expect_equal(sh$y_p_omnibus, sppt_series(d, "id", names(d)[-1], R = 999,
                                           seed = 1, verbose = FALSE)$y_p_omnibus)
  expect_error(sppt_series(d, "id", names(d)[-1], compare = "x",
                           verbose = FALSE))
})
