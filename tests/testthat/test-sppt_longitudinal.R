test_that("longitudinal p-values are bounded and trends are classified", {
  rb <- sppt_longitudinal(vancouver_ct, group_col = "id",
                          count_col = paste0("BNER", 2003:2010),
                          method = "bootstrap", B = 99, seed = 1,
                          verbose = FALSE, create_maps = FALSE,
                          create_time_plot = FALSE, clusters = FALSE,
                          calculate_ci = TRUE)
  pm <- attr(rb, "pvalue_matrix")[, -1]
  expect_true(all(pm >= 1 / 100 & pm <= 1))
  res <- sppt_longitudinal(vancouver_ct, group_col = "id",
                           count_col = paste0("BNER", 2003:2010),
                           B = 99, seed = 1, verbose = FALSE,
                           create_maps = FALSE, create_time_plot = FALSE,
                           cluster_nsim = 99, calculate_ci = TRUE)
  pm <- attr(res, "pvalue_matrix")[, -1]
  expect_true(all(is.na(pm) | (pm > 0 & pm <= 1)))
  # Envelopes do not depend on the method
  expect_equal(res$BNER2005_L, rb$BNER2005_L)
  expect_true(all(res$BNER_Trend_p %in% c(-2L, -1L, 0L, 1L, 2L)))
  expect_true(all(c("BNER_intervals_overlap_p", "BNER_Linear_bt",
                    "BNER2003_L", "BNER2003_U", "BNER_fl_dir",
                    "BNER_fl_cluster") %in% names(res)))
  # Quadratic trends (default): 9 envelope maps, 9 p-value maps, first
  # against last, shapes
  expect_length(sppt_map(res), 20L)
  expect_true("p_first_last" %in% names(sppt_map(res)))
  # Flagged units only inside the outlined clusters
  inside <- !is.na(res$BNER_fl_cluster)
  expect_true(all(res$BNER_fl_dir[inside] != 0L))
})

test_that("fix_base runs through the p-value step", {
  res <- suppressWarnings(sppt_longitudinal(
    vancouver_ct, group_col = "id", count_col = paste0("BNER", 2003:2007),
    method = "bootstrap", B = 99, seed = 1, fix_base = TRUE,
    verbose = FALSE, create_maps = FALSE, create_time_plot = FALSE,
    clusters = FALSE, calculate_ci = TRUE))
  expect_equal(res$BNER2003_L, res$BNER2003_U)
  expect_false(anyNA(attr(res, "pvalue_matrix")[, -1]))
  rp <- suppressWarnings(sppt_longitudinal(
    vancouver_ct, group_col = "id", count_col = paste0("BNER", 2003:2007),
    B = 99, seed = 1, fix_base = TRUE, verbose = FALSE,
    create_maps = FALSE, create_time_plot = FALSE, clusters = FALSE,
    calculate_ci = TRUE))
  expect_equal(rp$BNER2003_L, rp$BNER2003_U)
  expect_false(is.null(attr(rp, "first_last")$sameness))
})

test_that("envelope bounds follow the rows of data, not sorted IDs", {
  # Character IDs sort as "1", "10", "11", ..., unlike the row order. A unit
  # with no events must get a zero envelope, whatever its position.
  d <- vancouver_ct[1:20, ]
  d$id <- as.character(d$id)
  d$BNER2003[c(2, 9, 15)] <- 0L
  res <- sppt_longitudinal(d, group_col = "id",
                           count_col = paste0("BNER", 2003:2005),
                           B = 99, seed = 1, verbose = FALSE,
                           create_maps = FALSE, create_time_plot = FALSE,
                           calculate_ci = TRUE)
  zero <- d$BNER2003 == 0
  expect_true(all(res$BNER2003_U[zero] == 0))
  expect_true(all(res$BNER2003_U[!zero] > 0))
})

test_that("fewer than three periods is an error", {
  expect_error(sppt_longitudinal(vancouver_ct, group_col = "id",
                                 count_col = c("BNER2003", "BNER2004")),
               "at least 3")
})

test_that("longitudinal results have a class with summary and plot", {
  res <- sppt_longitudinal(vancouver_ct, group_col = "id",
                           count_col = paste0("BNER", 2003:2006),
                           B = 99, seed = 1, verbose = FALSE,
                           create_maps = FALSE, create_time_plot = FALSE)
  expect_s3_class(res, "sppt_long_result")
  expect_s3_class(res, "sf")
  expect_output(s <- summary(res), "Longitudinal SPPT Summary")
  expect_equal(unname(s$indices$pvalue["all", "overlap"]),
               attr(res, "si_overlap_p"))
  expect_identical(formals(sppt_longitudinal)$conf_level, 0.85)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_s3_class(plot(res), "ggplot")
})

test_that("the p-value average index is a share of the T - 1 test periods", {
  res <- sppt_longitudinal(vancouver_ct, group_col = "id",
                           count_col = paste0("BNER", 2003:2008),
                           B = 99, seed = 1, verbose = FALSE,
                           create_maps = FALSE, create_time_plot = FALSE)
  pm <- attr(res, "pvalue_matrix")[, -1]
  share <- rowSums(pm <= 0.05, na.rm = TRUE) / ncol(pm)
  expect_equal(res$BNER_prop_sig_p, share)
  expect_equal(res$BNER_max_overlap_proportion_p, 1 - share)
  expect_equal(attr(res, "si_average_p"), mean(1 - share))
})

test_that("first against last matches sppt() on the same two periods", {
  res <- sppt_longitudinal(vancouver_ct, group_col = "id",
                           count_col = paste0("BNER", 2003:2006),
                           B = 199, seed = 1, verbose = FALSE,
                           create_maps = FALSE, create_time_plot = FALSE,
                           cluster_nsim = 199)
  fl <- attr(res, "first_last")
  p <- attr(res, "pvalue_matrix")[, 4]
  elig <- !(vancouver_ct$BNER2003 == 0 & vancouver_ct$BNER2006 == 0)
  expect_equal(fl$n_sig, sum(elig & p <= 0.05, na.rm = TRUE))
  expect_equal(fl$s_index, 1 - fl$n_sig / sum(elig))
  d <- sppt(vancouver_ct, group_col = "id",
            count_col = c("BNER2003", "BNER2006"), seed = 1,
            verbose = FALSE, create_maps = FALSE, arrangement = FALSE,
            similarity = TRUE, cluster_nsim = 199)
  sd <- attr(d, "sppt_summary")
  expect_equal(fl$n_eligible, sd$n_eligible)
  expect_equal(fl$n_sig, sd$n_sig_pv)
  expect_equal(fl$sameness$p_value, sd$sameness$p_value)
  expect_equal(fl$sameness$method, "Poisson-binomial")
  # S_D is on by default under permutation and matches sppt()
  expect_equal(fl$similarity$s_index_d, sd$similarity$s_index_d)
  expect_false(is.null(fl$clusters))
  r2 <- sppt_longitudinal(vancouver_ct, group_col = "id",
                          count_col = paste0("BNER", 2003:2006),
                          B = 199, seed = 1, verbose = FALSE,
                          create_maps = FALSE, create_time_plot = FALSE,
                          similarity = TRUE, clusters = FALSE)
  sim <- attr(r2, "first_last")$similarity
  expect_equal(sim$directions$moved, c("BNER2003", "BNER2006"))
  expect_equal(sim$s_index_d, 1 - min(sim$directions$share))
  expect_equal(sim$s_index_d, sd$similarity$s_index_d)
  expect_output(summary(r2), "S_D")
  expect_false(is.null(fl$sameness))
  expect_output(summary(res), "against BNER2006")
})

test_that("the count option compares counts with a binomial test", {
  res <- sppt_longitudinal(vancouver_ct, group_col = "id",
                           count_col = paste0("BNER", 2003:2005),
                           use_percentages = FALSE, B = 99, seed = 1,
                           verbose = FALSE, create_maps = FALSE,
                           create_time_plot = FALSE, clusters = FALSE)
  a <- vancouver_ct$BNER2003[3]
  b <- vancouver_ct$BNER2005[3]
  m <- a + b
  k <- 0:m
  f <- stats::dbinom(k, m, 0.5)
  d <- abs(k - m / 2)
  dx <- abs(b - m / 2)
  mid <- sum(f[d > dx + 1e-9]) + sum(f[abs(d - dx) <= 1e-9]) / 2
  expect_equal(unname(attr(res, "pvalue_matrix")[3, 3]), mid)
})

test_that("first-last S_D is on by default for permutation only", {
  run <- function(...) suppressWarnings(
    sppt_longitudinal(vancouver_ct, group_col = "id",
                      count_col = paste0("BNER", 2019:2021), verbose = FALSE,
                      create_maps = FALSE, create_time_plot = FALSE,
                      clusters = FALSE, ...))
  expect_false(is.null(attr(run(), "first_last")$similarity))
  expect_null(attr(run(similarity = FALSE), "first_last")$similarity)
  expect_null(attr(run(method = "bootstrap", B = 199, seed = 1),
                   "first_last")$similarity)
  expect_error(run(similarity = "yes"), "TRUE, FALSE or NULL")
})

test_that("progress messages say what the bootstrap samples are for", {
  run <- function(...) suppressWarnings(capture.output(
    sppt_longitudinal(vancouver_ct, group_col = "id",
                      count_col = paste0("BNER", 2019:2021), seed = 1,
                      create_maps = FALSE, create_time_plot = FALSE,
                      clusters = FALSE, similarity = FALSE, B = 99, ...)))
  msgs <- function(...) {
    m <- character()
    withCallingHandlers(run(...), message = function(c) {
      m <<- c(m, conditionMessage(c)); invokeRestart("muffleMessage") })
    m
  }
  m <- msgs()                          # permutation, no envelopes: no bootstrap
  expect_false(any(grepl("bootstrap samples", m)))
  expect_true(any(grepl("exact permutation p-values \\(mid-p\\)", m)))
  m <- msgs(calculate_ci = TRUE)
  expect_true(any(grepl("bootstrap samples \\(envelopes\\) on", m)))
  m <- msgs(method = "bootstrap")
  expect_true(any(grepl("bootstrap samples \\(p-values\\) on", m)))
  expect_false(any(grepl("permutation", m)))
  m <- msgs(method = "bootstrap", calculate_ci = TRUE)
  expect_true(any(grepl("\\(envelopes and p-values\\)", m)))
})

test_that("envelope results only with calculate_ci = TRUE", {
  run <- function(...) suppressWarnings(
    sppt_longitudinal(vancouver_ct, group_col = "id",
                      count_col = paste0("BNER", 2003:2008), seed = 1,
                      B = 99, verbose = FALSE, create_maps = FALSE,
                      create_time_plot = FALSE, clusters = FALSE, ...))
  r0 <- run()
  env_cols <- c("BNER2003_L", "BNER2003_U", "BNER_intervals_overlap",
                "BNER_max_overlap_proportion", "BNER_sustained_zero",
                "BNER_Trend", "BNER_Linear_R2")
  expect_false(any(env_cols %in% names(r0)))
  expect_null(attr(r0, "s_index_overlap"))
  expect_null(attr(r0, "interval_table_linear"))
  expect_null(attr(r0, "sppt_long_meta")$B)
  expect_true("BNER_sustained_zero_p" %in% names(r0))
  out <- capture.output(s0 <- summary(r0))
  expect_false(any(grepl("Envelope|Bootstrap B", out)))
  expect_null(s0$indices$envelope)
  expect_null(s0$trend$envelope)
  maps0 <- sppt_map(r0)
  expect_true(all(startsWith(names(maps0), "p_")))
  expect_length(maps0, 11L)

  r1 <- run(calculate_ci = TRUE)
  expect_true(all(env_cols %in% names(r1)))
  expect_length(sppt_map(r1), 20L)
  expect_output(summary(r1), "Bootstrap B    : 99 \\(envelopes\\)")
  # p-value results do not depend on calculate_ci
  strip <- function(x) sf::st_drop_geometry(x)[, names(r0)[names(r0) != "geometry"]]
  expect_equal(strip(r0), strip(r1))
  expect_equal(attr(r0, "first_last"), attr(r1, "first_last"))

  # Bootstrap p-values: identical with or without the envelopes
  b0 <- run(method = "bootstrap")
  b1 <- run(method = "bootstrap", calculate_ci = TRUE)
  expect_equal(attr(b0, "pvalue_matrix"), attr(b1, "pvalue_matrix"))
  expect_output(summary(b0), "Bootstrap B    : 99 \\(p-values\\)")
  expect_output(summary(b1), "99 \\(envelopes and p-values\\)")

  expect_error(run(calculate_pvalues = FALSE), "Nothing to compute")
  e <- run(calculate_pvalues = FALSE, calculate_ci = TRUE)
  expect_true("BNER_Trend" %in% names(e))
  expect_null(attr(e, "first_last"))
  expect_error(run(calculate_ci = NA), "TRUE or FALSE")

  # Time plot draws without the band
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_silent(suppressWarnings(sppt_longitudinal(
    vancouver_ct, group_col = "id", count_col = paste0("BNER", 2003:2005),
    verbose = FALSE, create_maps = FALSE, clusters = FALSE)))
})

test_that("large patterns use the multinomial bootstrap and keep valid envelopes", {
  set.seed(3)
  ct <- vancouver_ct
  w <- as.numeric(sf::st_area(ct))
  for (k in 1:3) ct[[paste0("Y", k)]] <- as.integer(stats::rmultinom(1, 60000L, w))
  # 60,000 events x 199 samples > 1e7: counts drawn as one multinomial
  r <- suppressWarnings(sppt_longitudinal(ct, group_col = "id",
                                          count_col = c("Y1", "Y2", "Y3"),
                                          calculate_ci = TRUE, B = 199,
                                          create_maps = FALSE, verbose = FALSE))
  x <- sf::st_drop_geometry(r)
  share <- 100 * x$Y2 / sum(x$Y2)
  expect_false(anyNA(x[c("Y2_L", "Y2_U")]))
  expect_true(all(x$Y2_L <= x$Y2_U))
  expect_true(mean(share >= x$Y2_L & share <= x$Y2_U) > 0.9)
})

test_that("Shape reads the turning point and keeps Trend unchanged", {
  tt <- 1:12
  M <- rbind(early_peak = round(3 * (70 - 1.2 * (tt - 5)^2)),
             floor_rise = c(0, 0, 0, 0, 1, 2, 4, 8, 12, 16, 20, 25),
             flat = rep(30, 12), empty = rep(0, 12))
  M <- rbind(M, 50000 - colSums(M))
  d <- data.frame(id = seq_len(nrow(M)), M)
  names(d)[-1] <- paste0("y", 2001:2012)
  cnt <- names(d)[-1]
  d$x <- seq_len(nrow(d)); d$yy <- 0
  d <- sf::st_as_sf(d, coords = c("x", "yy"), crs = 3005)
  o <- sf::st_drop_geometry(suppressWarnings(
    sppt_longitudinal(d, group_col = "id", count_col = cnt,
                      trend_type = "quadratic", create_maps = FALSE,
                      create_time_plot = FALSE, verbose = FALSE)))
  sh <- o[[grep("Shape_p$", names(o), value = TRUE)]]
  expect_equal(sh[1], "peak")
  expect_equal(sh[2], "increasing")
  expect_equal(sh[3], "stable")
  expect_equal(sh[4], "no events")
  expect_true(all(sh %in% c("stable", "increasing", "decreasing", "peak",
                            "dip", "volatile", "no events")))
  expect_true(o[[grep("Turning_p$", names(o), value = TRUE)]][1] %in%
                c("y2004", "y2005", "y2006"))
  expect_true(is.na(o[[grep("Turning_p$", names(o), value = TRUE)]][2]))
  expect_true(grep("Trend_p$", names(o), value = TRUE) %in% names(o))
})

test_that("summary gives Shape_p by Jenks class, split by curve", {
  yrs <- paste0("BNER", 2016:2025)
  l <- suppressWarnings(sppt_longitudinal(vancouver_ct, group_col = "id",
                                          count_col = yrs,
                                          trend_type = "quadratic",
                                          create_maps = FALSE,
                                          create_time_plot = FALSE,
                                          verbose = FALSE))
  s <- NULL
  out <- capture.output(s <- summary(l))
  jt <- s$shape_by_jenks
  expect_true(is.data.frame(jt))
  cols <- setdiff(names(jt), c("baseline_interval", "Min_Count", "Max_Count"))
  expect_equal(sum(jt[, cols]), nrow(l))
  expect_false("episode" %in% names(jt))
  expect_true(any(grepl("Quad, flat", out)))
})

test_that("correction adjusts each period across units and flags on it", {
  cc <- paste0("BNER", 2016:2025)
  r0 <- sppt_longitudinal(vancouver_ct, "id", cc, seed = 1,
                          trend_type = "quadratic", create_maps = FALSE,
                          create_time_plot = FALSE, verbose = FALSE)
  r1 <- sppt_longitudinal(vancouver_ct, "id", cc, seed = 1,
                          correction = "BY", trend_type = "quadratic",
                          create_maps = FALSE, create_time_plot = FALSE,
                          verbose = FALSE)
  pm <- attr(r1, "pvalue_matrix")
  pa <- attr(r1, "pvalue_adj_matrix")
  expect_equal(attr(r1, "sppt_long_meta")$pvalue_type, "exact")
  expect_equal(attr(r1, "sppt_long_meta")$correction, "BY")
  expect_null(attr(r0, "pvalue_adj_matrix"))
  expect_false(any(grepl("^pvalue_adj_", names(r0))))
  for (t in 2:length(cc)) {
    ok <- !is.na(pm[, t])
    expect_equal(pa[ok, t], p.adjust(pm[ok, t], "BY"))
    expect_equal(r1[[paste0("pvalue_adj_", cc[t])]], pa[, t])
  }
  # stable exactly when no period survives the correction
  stab <- rowSums(pa[, -1] <= 0.05, na.rm = TRUE) == 0
  expect_equal(r1$BNER_intervals_overlap_p == 1, stab)
  expect_true(all(r1$BNER_Shape_p[stab] %in% c("stable", "no events")))
  expect_true(all(r1$BNER_Shape_p[!stab] != "stable"))
  # a correction never adds changed units
  expect_lte(sum(!stab), sum(r0$BNER_intervals_overlap_p == 0))
  # first against last: flags on adjusted p, sameness not reported
  fl <- attr(r1, "first_last")
  expect_null(fl$sameness)
  expect_match(fl$sameness_note, "not reported")
  elig <- !(vancouver_ct$BNER2016 == 0 & vancouver_ct$BNER2025 == 0)
  pr <- perm_tests(vancouver_ct$BNER2016, vancouver_ct$BNER2025, elig,
                   0.05, "exact", "shares")
  expect_equal(fl$n_sig, sum(p.adjust(pr$p[elig], "BY") <= 0.05))
  expect_error(sppt_longitudinal(vancouver_ct, "id", cc, correction = "x",
                                 verbose = FALSE), "correction")
  expect_warning(sppt_longitudinal(vancouver_ct, "id", cc, correction = "BH",
                                   pvalue_type = "mid", create_maps = FALSE,
                                   create_time_plot = FALSE, verbose = FALSE),
                 "Mid-p")
  expect_warning(sppt_longitudinal(vancouver_ct, "id", cc[1:3],
                                   method = "bootstrap", B = 999,
                                   correction = "BY", seed = 1,
                                   create_maps = FALSE,
                                   create_time_plot = FALSE, verbose = FALSE),
                 "B >= ")
})

test_that("Shape_p trend clusters follow trend_type and the cluster test", {
  cc <- paste0("BNER", 2003:2025)
  for (tt in c("linear", "quadratic")) {
    r <- suppressWarnings(sppt_longitudinal(
      vancouver_da, "id", cc, seed = 1, trend_type = tt, create_maps = FALSE,
      create_time_plot = FALSE, verbose = FALSE))
    tc <- attr(r, "shape_clusters")
    expect_false(is.null(tc$summary))
    cl <- r$BNER_Shape_p_cluster
    inside <- !is.na(cl)
    # only increasing or decreasing units are in clusters
    expect_true(all(r$BNER_Shape_p[inside] %in% c("increasing", "decreasing")))
    expect_equal(tc$summary$n_up, sum(inside & r$BNER_Shape_p == "increasing"))
    expect_equal(tc$summary$n_down,
                 sum(inside & r$BNER_Shape_p == "decreasing"))
    m <- sppt_map(r, "p_shape")
    expect_s3_class(m, "ggplot")
    expect_match(m$labels$title, if (tt == "linear") "Linear" else "Quadratic")
    if (tt == "linear")
      expect_false(any(r$BNER_Shape_p %in% c("peak", "dip")))
    expect_identical(tail(names(sppt_map(r)), 1L), "p_shape")
  }
  expect_output(summary(r), "Trend clusters")
  r0 <- suppressWarnings(sppt_longitudinal(
    vancouver_ct, "id", cc[1:5], seed = 1, clusters = FALSE,
    create_maps = FALSE, create_time_plot = FALSE, verbose = FALSE))
  expect_null(attr(r0, "shape_clusters"))
  expect_false("BNER_Shape_p_cluster" %in% names(r0))
})
