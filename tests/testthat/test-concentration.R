test_that("sppt_gini matches the lorenzgini documented values", {
  expect_equal(sppt_gini(c(10, 8, 2, rep(0, 7)), FALSE, FALSE), 0.78)
  expect_equal(sppt_gini(c(10, 8, 2, rep(0, 7)), TRUE, FALSE), 0.78)
  expect_equal(sppt_gini(c(5, 2, 1, rep(0, 7)), FALSE, FALSE), 0.80)
  expect_equal(sppt_gini(c(5, 2, 1, rep(0, 7)), TRUE, FALSE), 0.75)
  expect_equal(sppt_gini(c(10, rep(0, 9)), FALSE, FALSE), 0.90)
  expect_equal(sppt_gini(c(10, rep(0, 99)), FALSE, FALSE), 0.99)
  expect_equal(sppt_gini(c(10, rep(0, 9)), FALSE, unbiased = TRUE), 1)
  expect_equal(sppt_gini(c(10, rep(0, 99)), FALSE, unbiased = TRUE), 1)
  expect_true(is.na(sppt_gini(c(1, -1))))
  expect_true(is.na(sppt_gini(c(0, 0))))
})

test_that("sppt_gini agrees with independent formulas", {
  gmd <- function(x) {
    n <- length(x)
    sum(abs(outer(x, x, "-"))) / (2 * n^2 * mean(x))
  }
  # Gao and Andresen (2025), equation 3
  eq3 <- function(x) {
    n <- length(x); cc <- sum(x); y <- sort(x) / cc
    max(1 / cc, 1 / n) * (2 * sum(seq_len(n) * y) - n - 1) -
      max(n / cc, 1) + 1
  }
  set.seed(1)
  for (x in list(vancouver_ct$BNER2021, rpois(400, 0.3),
                 rnbinom(200, mu = 3, size = 0.4))) {
    expect_equal(sppt_gini(x, FALSE, FALSE), gmd(x))
    expect_equal(sppt_gini(x, unbiased = FALSE), eq3(x))
    m <- min(length(x), sum(x))
    expect_equal(sppt_gini(x), eq3(x) * m / (m - 1))
  }
  set.seed(2)
  ci <- sppt_gini(rpois(300, 2), conf.level = 0.95, R = 499)
  expect_named(ci, c("gini", "lwr.ci", "upr.ci"))
  expect_true(ci[["lwr.ci"]] < ci[["gini"]] && ci[["gini"]] < ci[["upr.ci"]])
  expect_message(ci2 <- sppt_gini(rpois(1200, 2), conf.level = 0.9, R = 999),
                 "R raised from 999 to 2000")
  expect_length(ci2, 3)
})

# Independent versions of the metrics, from the published definitions
x50_ref <- function(x, p, gen = FALSE) {
  xs <- sort(x, decreasing = TRUE); N <- sum(x)
  k <- which(cumsum(xs) >= p * N)[1L]
  100 * k / (if (gen) min(length(x), N) else length(x))
}
x5_ref <- function(x, gen = FALSE) {
  xs <- sort(x, decreasing = TRUE); N <- sum(x)
  t <- ceiling(0.05 * (if (gen) min(length(x), N) else length(x)))
  100 * sum(xs[seq_len(t)]) / N
}

test_that("sppt_concentration metrics match their definitions", {
  y <- c(3, 2, 1, rep(0, 17))              # 6 events, 20 units
  cc <- sppt_concentration(y, R = 99, seed = 1, verbose = FALSE,
                           lorenz = FALSE)
  t <- cc$table
  expect_equal(t$metric, c("Gini", "Generalized Gini", "50-X (% of units)",
                           "25-X (% of units)", "Generalized 50-X",
                           "Generalized 25-X", "5-X (% of events)",
                           "Generalized 5-X", "Units above rank envelope (%)",
                           "Events in excess of envelope (%)",
                           "Events in units above envelope (%)",
                           "Units below rank envelope (%)",
                           "Units within rank envelope (%)"))
  expect_equal(t$observed[1:8], c(
    sppt_gini(y, FALSE), sppt_gini(y), x50_ref(y, .5), x50_ref(y, .25),
    x50_ref(y, .5, TRUE), x50_ref(y, .25, TRUE), x5_ref(y), x5_ref(y, TRUE)))
  expect_equal(t$observed[3], 5)          # 3 >= 3: one unit of 20
  expect_equal(t$observed[5], 100 / 6)    # one of min(20, 6)
  expect_equal(t$observed[7], 50)         # top ceiling(1) unit: 3 of 6
  for (x in list(vancouver_ct$BNEC2021, vancouver_da$BNER2021,
                 rpois(300, 0.1))) {
    o <- sppt_concentration(x, R = 19, seed = 1, verbose = FALSE,
                            lorenz = FALSE, rank = FALSE)$table$observed
    expect_equal(o, c(sppt_gini(x, FALSE), sppt_gini(x), x50_ref(x, .5),
                      x50_ref(x, .25), x50_ref(x, .5, TRUE),
                      x50_ref(x, .25, TRUE), x5_ref(x), x5_ref(x, TRUE)))
  }
  # unbiased = FALSE gives the published (biased) Gini
  o <- sppt_concentration(vancouver_ct, "BNER2021", unbiased = FALSE,
                          R = 19, seed = 1, verbose = FALSE,
                          lorenz = FALSE)$table
  expect_equal(o$observed[2], sppt_gini(vancouver_ct$BNER2021,
                                        unbiased = FALSE))
})

test_that("random benchmark, marginal values and p-values", {
  x <- vancouver_ct$BNEC2021
  w <- as.numeric(sf::st_area(vancouver_ct))
  cc <- sppt_concentration(vancouver_ct, "BNEC2021", R = 199, seed = 7,
                           verbose = FALSE, lorenz = FALSE)
  t <- cc$table
  set.seed(7)
  d <- stats::rmultinom(199, sum(x), w)
  g_sim <- apply(d, 2L, sppt_gini, generalized = TRUE)
  x50_sim <- apply(d, 2L, x50_ref, p = 0.5)
  x5_sim <- apply(d, 2L, x5_ref)
  g <- t[t$metric == "Generalized Gini", ]
  expect_equal(g$expected, stats::median(g_sim))
  expect_equal(c(g$lower, g$upper),
               unname(stats::quantile(g_sim, c(0.025, 0.975))))
  expect_equal(g$marginal, g$observed - g$expected)
  expect_equal(g$p_value, (1 + sum(g_sim >= g$observed - 1e-9)) / 200)
  h <- t[t$metric == "50-X (% of units)", ]
  expect_equal(h$expected, stats::median(x50_sim))
  expect_equal(h$marginal, h$expected - h$observed)      # Chalfin et al.
  expect_equal(h$p_value, (1 + sum(x50_sim <= h$observed + 1e-9)) / 200)
  f <- t[t$metric == "5-X (% of events)", ]
  expect_equal(f$expected, stats::median(x5_sim))
  expect_equal(f$p_value, (1 + sum(x5_sim >= f$observed - 1e-9)) / 200)
  expect_true(all(t$marginal[1:8] > 0))  # BNEC more concentrated than area
  expect_true(all(t$p_value[1:8] == 1 / 200))
})

test_that("alternative gives one- and two-sided p-values", {
  x <- vancouver_da$BNER2003
  w <- as.numeric(sf::st_area(vancouver_da))
  run <- function(a) sppt_concentration(vancouver_da, "BNER2003", R = 199,
                                        seed = 5, alternative = a,
                                        verbose = FALSE, lorenz = FALSE)$table
  tg <- run("greater"); tl <- run("less"); t2 <- run("two.sided")
  set.seed(5)
  d <- stats::rmultinom(199, sum(x), w)
  g_sim <- apply(d, 2L, sppt_gini, generalized = TRUE)
  x50_sim <- apply(d, 2L, x50_ref, p = 0.5)
  o <- tg$observed[2]; h <- tg$observed[3]
  pg <- (1 + sum(g_sim >= o - 1e-9)) / 200
  pl <- (1 + sum(g_sim <= o + 1e-9)) / 200
  expect_equal(tg$p_value[2], pg)
  expect_equal(tl$p_value[2], pl)
  expect_equal(t2$p_value[2], min(1, 2 * min(pg, pl)))
  # 50-X: fewer units is more concentrated
  expect_equal(tl$p_value[3], (1 + sum(x50_sim >= h - 1e-9)) / 200)
  # BNER2003 at DAs is less concentrated than area alone would make it
  expect_true(all(tg$p_value[1:8] == 1))
  expect_true(all(tl$p_value[1:8] == 1 / 200))
  expect_true(all(t2$p_value[1:8] == 2 / 200))
  # rank rows do not follow alternative
  rk <- grepl("envelope", tg$metric)
  expect_equal(tg$p_value[rk], t2$p_value[rk])
  expect_equal(unique(t2$test[!rk]), "two.sided")
  expect_error(sppt_concentration(x, alternative = "both", verbose = FALSE),
               "alternative")
})

test_that("the rank envelope notes units above when the Gini says less concentrated", {
  cc <- sppt_concentration(vancouver_da, c("BNER2003", "BNEC2003"), R = 199,
                           seed = 1, verbose = FALSE, lorenz = FALSE)
  key_r <- paste("vancouver_da", "BNER2003", sep = "\r")
  key_c <- paste("vancouver_da", "BNEC2003", sep = "\r")
  expect_match(cc$notes[[key_r]], "departure from random")
  expect_null(cc$notes[[key_c]])
  t <- cc$table
  mg <- t$marginal[t$variable == "BNER2003" & t$metric == "Generalized Gini"]
  expect_true(mg < 0)
  expect_match(cc$notes[[key_r]], sprintf("%.4f", mg), fixed = TRUE)
  expect_output(print(cc), "Note: 6[0-9.]+% of units are above")
  # no note when the Gini says more concentrated, even if units further
  # down are above the envelope too
  expect_null(rank_note(t[t$variable == "BNEC2003", ]))
  tt <- t[t$variable == "BNEC2003", ]
  tt$marginal[tt$metric == "Generalized Gini"] <- -0.01
  expect_match(rank_note(tt), "more even than random")
})

test_that("the rank envelope matches the published method", {
  x <- vancouver_da$BNER2021
  w <- as.numeric(sf::st_area(vancouver_da)); w <- w / sum(w)
  set.seed(8722)
  sim <- vapply(seq_len(200), function(i)
    sort(as.integer(stats::rmultinom(1, sum(x), w)), decreasing = TRUE),
    integer(length(x)))
  up <- apply(sim, 1, stats::quantile, probs = 0.975)
  xs <- sort(x, decreasing = TRUE)
  cc <- sppt_concentration(vancouver_da, "BNER2021", group_col = "id",
                           R = 200, seed = 8722, verbose = FALSE,
                           lorenz = FALSE)
  e <- cc$envelope
  expect_equal(e$upper, unname(up))
  t <- cc$table
  expect_equal(t$observed[t$metric == "Units above rank envelope (%)"],
               100 * sum(xs > up) / length(x))
  expect_equal(t$observed[t$metric == "Events in excess of envelope (%)"],
               100 * sum(pmax(xs - up, 0)) / sum(x))
  expect_equal(t$observed[t$metric == "Events in units above envelope (%)"],
               100 * sum(xs[xs > up]) / sum(x))
  # the null distribution of the envelope rows comes from a second set of
  # allocations, drawn after those that built the envelope
  sim0 <- vapply(seq_len(200), function(i)
    sort(as.integer(stats::rmultinom(1, sum(x), w)), decreasing = TRUE),
    integer(length(x)))
  above0 <- 100 * colSums(sim0 > up) / length(x)
  r_above <- t[t$metric == "Units above rank envelope (%)", ]
  expect_equal(r_above$expected, stats::median(above0))
  expect_equal(r_above$p_value,
               (1 + sum(above0 >= r_above$observed - 1e-9)) / 201)
  lo <- apply(sim, 1, stats::quantile, probs = 0.025)
  expect_equal(e$lower, unname(lo))
  expect_equal(t$observed[t$metric == "Units below rank envelope (%)"],
               100 * sum(xs < lo) / length(x))
  expect_equal(t$observed[t$metric == "Units within rank envelope (%)"],
               100 * sum(xs >= lo & xs <= up) / length(x))
  expect_equal(e$class, ifelse(xs > up, "above",
                               ifelse(xs < lo, "below", "within")))
  rk <- t[grepl("envelope", t$metric), ]
  expect_true(all(is.na(rk$marginal[4:5])))
  expect_true(is.na(rk$p_value[5]))
  expect_equal(rk$test[1:4], rep("greater", 4))
  expect_equal(e$unit[1], vancouver_da$id[which.max(x)])
  expect_length(sppt_concentration(x, R = 19, rank = FALSE, verbose = FALSE,
                                   lorenz = FALSE)$table$metric, 8L)
  out <- capture.output(print(cc))
  expect_true(any(grepl("<=0.005", out, fixed = TRUE)))   # 1 / 201
  expect_true(any(grepl("per unit)", out, fixed = TRUE)))
  expect_true(any(grepl("Chalfin, A.", out, fixed = TRUE)))
})

test_that("layers, columns, defaults, printing and plots", {
  cc <- sppt_concentration(list("Census tracts" = vancouver_ct,
                                "Dissemination areas" = vancouver_da),
                           c("BNER2021", "BNEC2021"), R = 19, seed = 1,
                           verbose = FALSE, lorenz = FALSE)
  expect_equal(unique(cc$table$layer), c("Census tracts",
                                         "Dissemination areas"))
  expect_equal(nrow(cc$table), 2 * 2 * 13)
  expect_length(cc$lorenz, 4L)
  expect_identical(as.data.frame(cc), cc$table)
  expect_output(print(cc), "Hipp and Kim")
  expect_output(print(cc), "Dissemination areas \\(1,016 units")
  expect_warning(sppt_concentration(list(a = vancouver_ct,
                                         b = data.frame(z = 1:5)),
                                    "BNER2021", R = 19, verbose = FALSE,
                                    lorenz = FALSE), "skipped")
  d <- sf::st_drop_geometry(vancouver_ct)
  expect_silent(r <- sppt_concentration(d, "BNER2021", R = 19,
                                        verbose = FALSE, lorenz = FALSE))
  expect_match(r$random, "equal probability")
  expect_error(sppt_concentration(d, "BNER2021", random_by = "exposure",
                                  verbose = FALSE), "needs an sf layer")
  expect_error(sppt_concentration(vancouver_ct, "nope", verbose = FALSE),
               "not found")
  expect_error(sppt_concentration(vancouver_ct, "BNER2021", R = 5),
               "at least 19")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_s3_class(plot(cc, variable = "BNEC2021",
                       layer = "Dissemination areas"), "ggplot")
  expect_s3_class(plot(cc, "envelope"), "ggplot")
  expect_s3_class(sppt_lorenz(c(3, 1, 1, rep(0, 150)), rescale = TRUE),
                  "ggplot")
})

test_that("sppt_gini_local reproduces the published code with equal probability", {
  x <- vancouver_da$BNER2021
  N <- sum(x); n <- length(x)
  set.seed(221220)
  g_ref <- replicate(200, sppt_gini(sort(stats::rmultinom(1, N, rep(1, n)),
                                         decreasing = TRUE),
                                    unbiased = FALSE))
  set.seed(221220)
  sims <- replicate(200, stats::rmultinom(1, N, rep(1, n)))[, 1, ]
  g <- sppt_gini_local(vancouver_da, "BNER2021", random_by = "units",
                       unbiased = FALSE, R = 200, seed = 221220,
                       verbose = FALSE)
  t <- attr(g, "gini_local")
  expect_equal(t$gini, sppt_gini(x, unbiased = FALSE))
  expect_equal(t$expected, stats::median(g_ref))
  expect_equal(c(t$lower, t$upper),
               unname(stats::quantile(g_ref, c(0.025, 0.975))))
  expect_equal(t$marginal_gini, t$gini - t$expected)
  expect_equal(g$BNER2021_lower,
               unname(apply(sims, 1, stats::quantile, probs = 0.025)))
  expect_equal(t$dissimilarity, t$concentration + t$dispersion)
  expect_equal(t$concentration, mean(g$BNER2021_local == 1))
  expect_equal(sum(g$BNER2021_expected), N)
  expect_output(print(g), "Marginal Gini")
  sub <- sf::st_drop_geometry(g)[, c("id", "BNER2021_local")]
  expect_false(any(grepl("Local Gini", capture.output(print(head(sub))))))
})

test_that("sppt_gini_local uses exposure by default", {
  g <- sppt_gini_local(vancouver_ct, c("BNER2021", "BNEC2021"), R = 99,
                       seed = 1, verbose = FALSE)
  a <- as.numeric(sf::st_area(vancouver_ct))
  expect_equal(g$BNER2021_expected, sum(vancouver_ct$BNER2021) * a / sum(a))
  expect_true(grepl("area", attr(g, "gini_local_meta")$random))
  g0 <- sppt_gini_local(vancouver_ct, "BNER2021", random_by = "units",
                        R = 99, seed = 1, verbose = FALSE)
  expect_equal(g0$BNER2021_expected, rep(sum(vancouver_ct$BNER2021) / 127, 127))
  d <- sf::st_drop_geometry(vancouver_ct)
  expect_silent(sppt_gini_local(d, "BNER2021", R = 99, verbose = FALSE))
  expect_error(sppt_gini_local(d, "BNER2021", random_by = "exposure"),
               "needs an sf layer")
  expect_error(sppt_gini_local(vancouver_ct, "BNER2021", level = 2), "level")
  # alternative: BNER2003 at DAs is less concentrated than random
  gg <- attr(sppt_gini_local(vancouver_da, "BNER2003", R = 99, seed = 1,
                             verbose = FALSE), "gini_local")
  g2 <- attr(sppt_gini_local(vancouver_da, "BNER2003", R = 99, seed = 1,
                             alternative = "two.sided", verbose = FALSE),
             "gini_local")
  expect_equal(gg$p_value, 1)
  expect_false(gg$significant)
  expect_equal(g2$p_value, 2 / 100)
  expect_true(g2$significant)
  expect_output(print(sppt_gini_local(vancouver_da, "BNER2003", R = 99,
                                      seed = 1, alternative = "two.sided",
                                      verbose = FALSE)),
                "less concentrated than random")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_s3_class(plot(g, "BNEC2021"), "ggplot")
})

nested_da <- function() {
  da <- vancouver_da
  cen <- suppressWarnings(sf::st_centroid(sf::st_geometry(da)))
  hit <- sf::st_intersects(cen, vancouver_ct)
  da$ct <- vancouver_ct$id[vapply(hit, function(h)
    if (length(h)) h[1L] else NA_integer_, 1L)]
  da[!is.na(da$ct), ]
}

test_that("sppt_gini_nested tests each nest against its own allocation", {
  da <- nested_da()
  ng <- sppt_gini_nested(da, "BNEC2021", nest_col = "ct", R = 99, seed = 3,
                         verbose = FALSE, create_maps = FALSE)
  r <- ng$nests
  key <- as.character(da$ct)
  ev <- as.vector(tapply(da$BNEC2021, key, sum)[r$nest])
  nu <- as.vector(tapply(da$BNEC2021, key, length)[r$nest])
  expect_equal(r$eligible, ev >= 5 & nu >= 5)
  expect_true(all(is.na(r$gini[!r$eligible])))
  ok <- which(r$eligible)
  for (k in ok[1:5]) {
    i <- which(key == r$nest[k])
    expect_equal(r$gini[k], sppt_gini(da$BNEC2021[i]))
  }
  # the first eligible nest's random benchmark, reproduced
  set.seed(3)
  for (k in ok) {
    i <- which(key == r$nest[k])
    w <- as.numeric(sf::st_area(da[i, ]))
    d <- stats::rmultinom(99, sum(da$BNEC2021[i]), w)
    g <- apply(d, 2L, sppt_gini)
    if (k == ok[1L]) {
      expect_equal(r$expected[k], stats::median(g))
      expect_equal(r$p_value[k],
                   (1 + sum(g >= r$gini[k] - 1e-9)) / 100)
      break
    }
  }
  expect_equal(r$marginal, r$gini - r$expected)
  expect_equal(r$p_adj, r$p_value)
  expect_equal(r$significant, r$eligible & r$p_value <= 0.05 &
                 !is.na(r$p_value))
  s <- ng$summary
  expect_equal(s$n_eligible, length(ok))
  expect_equal(s$mean_gini, mean(r$gini[ok]))
  expect_equal(s$city_gini, sppt_gini(da$BNEC2021))
  expect_equal(nrow(ng$map_data), length(unique(key)))   # dissolved
  expect_output(print(ng), "City-wide Gini")
})

test_that("sppt_gini_nested corrections, R = \"auto\" and maps", {
  da <- nested_da()
  ng <- sppt_gini_nested(da, "BNEC2021", nest_col = "ct", correction = "BY",
                         seed = 3, verbose = FALSE, create_maps = FALSE)
  m <- sum(ng$nests$eligible)
  expect_true(1 / (ng$R + 1) <= 0.05 / (m * sum(1 / seq_len(m))))
  ok <- ng$nests$eligible
  expect_equal(ng$nests$p_adj[ok],
               stats::p.adjust(ng$nests$p_value[ok], "BY"))
  expect_equal(nested_R("auto", 100, "none", 0.05), 999L)
  # rounded up to end in 999, as B in sppt()
  expect_equal(nested_R("auto", 100, "bonferroni", 0.05), 2999L)
  expect_warning(r <- nested_R("auto", 20000, "BY", 0.05), "capped")
  expect_equal(r, 99999L)
  # two-sided: the smallest p-value is 2 / (R + 1)
  expect_equal(nested_R("auto", 100, "bonferroni", 0.05, "two.sided"), 4999L)
  ng_t <- sppt_gini_nested(da, "BNER2003", nest_col = "ct", R = 99,
                           alternative = "two.sided", seed = 2,
                           verbose = FALSE, create_maps = FALSE)
  r2 <- ng_t$nests
  expect_true(any(r2$direction %in% "less"))
  expect_equal(r2$direction[r2$significant],
               ifelse(r2$marginal[r2$significant] > 0, "more", "less"))
  expect_true(all(is.na(r2$direction[!r2$significant])))
  expect_equal(ng_t$summary$n_more + ng_t$summary$n_less,
               ng_t$summary$n_significant)
  # no floating-point noise in the envelope bounds
  expect_false(any(ng_t$nests$lower > 0 & ng_t$nests$lower < 1e-10,
                   na.rm = TRUE))
  ct <- vancouver_ct; ct$ct <- ct$id
  ng2 <- sppt_gini_nested(da, c("BNER2021", "BNEC2021"), nest_col = "ct",
                          nest_data = ct, R = 99, min_events = 10,
                          seed = 1, verbose = FALSE, create_maps = FALSE)
  expect_equal(unique(ng2$nests$variable), c("BNER2021", "BNEC2021"))
  expect_true(all(ng2$nests$n_events[ng2$nests$eligible] >= 10))
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_s3_class(plot(ng2, variable = "BNER2021"), "ggplot")
  expect_s3_class(plot(ng_t), "ggplot")
  expect_error(sppt_gini_nested(da, "BNEC2021", nest_col = "nope"),
               "nest_col")
  expect_error(sppt_gini_nested(da, "BNEC2021", nest_col = "ct",
                                min_units = 1), "at least 2")
  ln <- sf::st_drop_geometry(da)
  expect_null(sppt_gini_nested(ln, "BNEC2021", nest_col = "ct", R = 19,
                               verbose = FALSE)$map_data)
})
