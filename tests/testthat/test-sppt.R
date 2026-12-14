run_sppt <- function(..., B = 199) {
  sppt(vancouver_ct, group_col = "id", count_col = c("BNER2003", "BNER2025"),
       B = B, seed = 1, verbose = FALSE, create_maps = FALSE, ...)
}

test_that("bootstrap p-values are bounded below by 1 / (B + 1)", {
  res <- run_sppt(method = "bootstrap", arrangement = FALSE)
  expect_s3_class(res, "sppt_result")
  expect_s3_class(res, "sf")
  p <- res$pvalue[!is.na(res$pvalue)]
  expect_true(all(p >= 1 / 200 & p <= 1))
  expect_equal(attr(res, "sppt_summary")$method, "bootstrap")
})

test_that("results are reproducible with a seed", {
  a <- run_sppt(method = "bootstrap", arrangement = FALSE)
  b <- run_sppt(method = "bootstrap", arrangement = FALSE)
  expect_identical(a$pvalue, b$pvalue)
  # Permutation p-values need no seed
  c1 <- run_sppt(arrangement = FALSE, clusters = FALSE)
  c2 <- sppt(vancouver_ct, group_col = "id",
             count_col = c("BNER2003", "BNER2025"), verbose = FALSE,
             create_maps = FALSE, arrangement = FALSE, clusters = FALSE)
  expect_identical(c1$pvalue, c2$pvalue)
})

test_that("permutation p-values follow the hypergeometric distribution", {
  res <- run_sppt(arrangement = FALSE, clusters = FALSE,
                  pvalue_type = "exact")
  a <- vancouver_ct$BNER2003
  b <- vancouver_ct$BNER2025
  Na <- sum(a)
  Nb <- sum(b)
  for (i in c(1, 17, 60)) {
    m <- a[i] + b[i]
    k <- max(0, m - Na):min(m, Nb)
    f <- stats::dhyper(k, Nb, Na, m)
    E <- m * Nb / (Na + Nb)
    p <- sum(f[abs(k - E) >= abs(b[i] - E) - 1e-9])
    expect_equal(res$pvalue[i], signif(min(p, 1), 6))
  }
  mid <- run_sppt(arrangement = FALSE, clusters = FALSE)
  ok <- !is.na(res$pvalue)
  expect_true(all(mid$pvalue[ok] <= res$pvalue[ok]))
  expect_equal(attr(mid, "sppt_summary")$pvalue_type, "mid")
  expect_equal(attr(res, "sppt_summary")$pvalue_type, "exact")
  # Symmetric: swapping base and test only flips the direction
  sw <- sppt(vancouver_ct, group_col = "id",
             count_col = c("BNER2025", "BNER2003"), verbose = FALSE,
             create_maps = FALSE, arrangement = FALSE, clusters = FALSE)
  expect_equal(sw$pvalue, mid$pvalue)
  expect_equal(sw$sig_pvalue_dir, -mid$sig_pvalue_dir)
})

test_that("counts are compared with a binomial test", {
  res <- sppt(vancouver_ct, group_col = "id",
              count_col = c("BNER2003", "BNER2025"), compare = "counts",
              verbose = FALSE, create_maps = FALSE, cluster_nsim = 199,
              seed = 1)
  a <- vancouver_ct$BNER2003
  b <- vancouver_ct$BNER2025
  for (i in c(2, 40)) {
    m <- a[i] + b[i]
    k <- 0:m
    f <- stats::dbinom(k, m, 0.5)
    d <- abs(k - m / 2)
    dx <- abs(b[i] - m / 2)
    mid <- sum(f[d > dx + 1e-9]) + sum(f[abs(d - dx) <= 1e-9]) / 2
    expect_equal(res$pvalue[i], signif(mid, 6))
  }
  expect_equal(res$difference, b - a)
  s <- attr(res, "sppt_summary")
  expect_equal(s$compare, "counts")
  expect_equal(s$sameness$method, "Poisson-binomial")
  expect_error(sppt_similarity(res), "not defined for counts")
  expect_warning(sppt(vancouver_ct, group_col = "id",
                      count_col = c("BNER2003", "BNER2025"),
                      compare = "counts", similarity = TRUE,
                      verbose = FALSE, create_maps = FALSE,
                      arrangement = FALSE, clusters = FALSE),
                 "not defined for counts")
  expect_error(sppt(vancouver_ct, group_col = "id",
                    count_col = c("BNER2003", "BNER2025"),
                    compare = "counts", method = "bootstrap"),
               "permutation")
  expect_error(sppt(vancouver_ct, group_col = "id", count_col = "BNER2021",
                    compare = "counts"), "random")
})

test_that("the permutation test holds its level with unequal sizes", {
  set.seed(11)
  d <- vancouver_ct
  q <- (d$BNER2021 + 1) / sum(d$BNER2021 + 1)
  rate <- mean(replicate(20, {
    d$a <- as.integer(stats::rmultinom(1, 3000, q))
    d$b <- as.integer(stats::rmultinom(1, 150, q))
    # lambda_min is about 1.2, so each call warns of low power
    r <- suppressWarnings(
      sppt(d, group_col = "id", count_col = c("a", "b"),
           verbose = FALSE, create_maps = FALSE, arrangement = FALSE,
           clusters = FALSE))
    mean(r$sig_pvalue, na.rm = TRUE)
  }))
  expect_lt(rate, 0.065)
})

test_that("summary works with and without the arrangement test", {
  expect_output(summary(run_sppt(arrangement = FALSE)), "Robust S")
  expect_output(summary(run_sppt()), "Arrangement")
})

test_that("exporting without a directory is an error", {
  expect_error(run_sppt(arrangement = FALSE, export_results = TRUE),
               "export_dir")
})

test_that("inputs are validated", {
  expect_error(sppt(vancouver_ct, group_col = "id",
                    count_col = c("BNER2003", "BNER2004", "BNER2005")),
               "length 2")
  expect_error(sppt(vancouver_ct, group_col = "nope",
                    count_col = c("BNER2003", "BNER2025")), "not found")
  expect_error(run_sppt(alpha = 1.5), "alpha")
  expect_error(run_sppt(method = "exact"), "should be one of")
  expect_warning(run_sppt(method = "bootstrap", pvalue_type = "mid",
                          arrangement = FALSE, clusters = FALSE),
                 "permutation p-values only")
})

test_that("sppt_sameness centres S at 1 - alpha", {
  s <- sppt_sameness(s_index = 0.95, n_sig = 10, n_eligible = 200,
                     alpha = 0.05)
  expect_equal(s$s_expected, 0.95)
  expect_true(s$same)
  expect_false(sppt_sameness(0.70, 60, 200, 0.05)$same)
  expect_output(print(sppt_sameness(0.90, 20, 200)), "Sameness Test")
  # Poisson-binomial with flagging rates; all rates alpha matches binomial
  pb <- sppt_sameness(0.90, 20, 200, 0.05, flag_rates = rep(0.05, 200))
  bi <- sppt_sameness(0.90, 20, 200, 0.05, exact = TRUE)
  expect_equal(pb$p_value, bi$p_value)
  expect_equal(pb$method, "Poisson-binomial")
  low <- sppt_sameness(0.90, 20, 200, 0.05,
                       flag_rates = rep(c(0.05, 0.01), each = 100))
  expect_lt(low$p_value, pb$p_value)
  expect_equal(low$s_expected, 1 - mean(rep(c(0.05, 0.01), each = 100)))
  expect_error(sppt_sameness(0.9, 20, 200, flag_rates = rep(0.05, 10)),
               "one probability")
  res <- run_sppt(arrangement = FALSE, clusters = FALSE)
  expect_equal(attr(res, "sppt_summary")$sameness$method, "Poisson-binomial")
})

test_that("sppt_map redraws maps with a new layout", {
  res <- run_sppt(arrangement = FALSE)
  p <- sppt_map(res, "pvalue", legend_position = "right", north_arrow = "tl")
  expect_s3_class(p, "ggplot")
  expect_length(sppt_map(res), 2L)
  expect_error(sppt_map(res, "ci"), "not available")
  expect_error(sppt_map(res, north_arrow = "middle"), "north_arrow")
})

test_that("cluster outlines contain only flagged units", {
  res <- run_sppt(cluster_nsim = 199)
  inside <- !is.na(res$cluster_id)
  expect_true(all(res$sig_pvalue_dir[inside] != 0L))
  cl <- attr(res, "sppt_clusters")
  expect_s3_class(cl, "sppt_clusters")
  expect_identical(res$cluster_id, cl$significant)
  s <- attr(res, "sppt_summary")$clusters
  expect_equal(s$n_up + s$n_down, sum(inside))
  expect_false(any(c("confidence_tier", "moran_hh") %in% names(res)))
  none <- run_sppt(clusters = FALSE)
  expect_false("cluster_id" %in% names(none))
})

test_that("B = \"auto\" follows alpha and the correction", {
  cb <- sppt:::choose_B
  expect_equal(cb(0.05, 1000)$B, 4999L)
  expect_equal(cb(0.10, 1000)$B, 4999L)
  expect_equal(cb(0.01, 1000)$B, 9999L)
  expect_equal(cb(0.005, 1000)$B, 19999L)
  # Bonferroni: 1 / (B + 1) <= alpha / n
  b <- cb(0.05, 824, "bonferroni")$B
  expect_lte(1 / (b + 1), 0.05 / 824)
  # BY: 1 / (B + 1) <= alpha / (n H_n)
  b <- cb(0.05, 824, "BY")$B
  expect_lte(1 / (b + 1), 0.05 / (824 * sum(1 / 1:824)))
  expect_equal(attr(run_sppt(method = "bootstrap", arrangement = FALSE,
                             B = "auto"), "sppt_summary")$B, 4999L)
  # Permutation p-values need no replicates
  expect_true(is.na(attr(run_sppt(arrangement = FALSE, B = "auto"),
                         "sppt_summary")$B))
  expect_error(run_sppt(B = "lots"), "auto")
})

test_that("blocked p-values equal the single-matrix calculation", {
  rb <- function() run_sppt(method = "bootstrap", arrangement = FALSE,
                            clusters = FALSE)
  full <- rb()
  withr_opts <- options(sppt.max_cells = 1000, sppt.block_cells = 3000)
  on.exit(options(withr_opts))
  blk <- rb()
  expect_equal(blk$pvalue, full$pvalue)
  # The generator ends in the same state either way
  set.seed(9); invisible(rb()); x <- runif(1)
  options(withr_opts)
  set.seed(9); invisible(rb()); y <- runif(1)
  expect_identical(x, y)
})

test_that("a correction keeps raw p-values and drops the sameness test", {
  res <- suppressWarnings(run_sppt(arrangement = FALSE, correction = "BY"))
  s <- attr(res, "sppt_summary")
  expect_true(all(res$pvalue_adj >= res$pvalue, na.rm = TRUE))
  expect_identical(res$sig_pvalue, as.integer(res$pvalue_adj <= 0.05))
  expect_null(s$sameness)
  expect_equal(s$correction, "BY")
  expect_equal(s$pvalue_type, "exact")
  expect_warning(run_sppt(arrangement = FALSE, clusters = FALSE,
                          correction = "BH", pvalue_type = "mid"),
                 "not guaranteed")
  rb <- run_sppt(method = "bootstrap", arrangement = FALSE,
                 clusters = FALSE, correction = "BY", B = "auto")
  expect_gt(attr(rb, "sppt_summary")$B, 4999L)
  expect_warning(run_sppt(method = "bootstrap", arrangement = FALSE,
                          clusters = FALSE, correction = "bonferroni",
                          B = 199), "no unit can be")
  expect_error(run_sppt(correction = "fdr"), "correction")
})

test_that("conf_level defaults to 0.85", {
  expect_identical(formals(sppt)$conf_level, 0.85)
  res <- run_sppt(arrangement = FALSE, calculate_ci = TRUE)
  expect_equal(attr(res, "sppt_summary")$conf_level, 0.85)
})

test_that("plot draws the p-value map with cluster outlines", {
  res <- run_sppt(cluster_nsim = 199)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  p <- plot(res, "pvalue")
  expect_s3_class(p, "ggplot")
  expect_named(sppt_map(res), c("difference", "pvalue"))
  expect_error(sppt_map(res, "tiers"), "not available")
})

test_that("sppt_clusters labels clusters consistently", {
  res <- run_sppt()
  cl <- sppt_clusters(res, direction = FALSE, nsim = 99, seed = 1)
  expect_s3_class(cl, "sppt_clusters")
  flagged <- !is.na(res$sig_pvalue_dir) & res$sig_pvalue_dir != 0L
  expect_identical(!is.na(cl$membership), flagged)
  expect_equal(as.integer(table(cl$membership)), cl$clusters$size)
  expect_false(is.unsorted(rev(cl$clusters$size)))
  expect_false(is.unsorted(rev(cl$ceiling$min_size)))
  expect_output(print(cl), "ceiling")
  # Clusters within direction are never larger than undirected ones
  cd <- sppt_clusters(res, nsim = 99, seed = 1)
  expect_true(all(cd$clusters$direction != "mixed"))
  expect_lte(max(cd$clusters$size), max(cl$clusters$size))
})

test_that("console output fits in 70 columns", {
  wide <- function(x) max(nchar(strsplit(paste(x, collapse = "\n"), "\n")[[1]]))
  out <- capture.output(res <- suppressWarnings(sppt(
    vancouver_da, group_col = "id", count_col = c("BNER2021", "BNEC2021"),
    B = 199, seed = 1, create_maps = FALSE)))
  expect_lte(wide(out), 70)
  expect_lte(wide(capture.output(summary(res))), 70)
  expect_lte(wide(capture.output(print(sppt_clusters(res, nsim = 99,
                                                     seed = 1)))), 70)
})

test_that("S_D on or off does not change the rest", {
  run <- function(...) sppt(vancouver_ct, group_col = "id",
                            count_col = c("BNER2021", "BNEC2021"), seed = 1,
                            verbose = FALSE, create_maps = FALSE,
                            cluster_nsim = 199, ...)
  res0 <- run(similarity = FALSE)
  expect_null(attr(res0, "sppt_summary")$similarity)
  expect_false(any(grepl("S_D", capture.output(summary(res0)))))
  res1 <- run(similarity = TRUE)
  strip <- function(x) { x <- sf::st_drop_geometry(x)
    attributes(x)[c("sppt_summary", "sppt_maps", "sppt_clusters")] <- NULL; x }
  expect_equal(strip(res0), strip(res1))
  expect_equal(attr(res0, "sppt_summary")$arrangement,
               attr(res1, "sppt_summary")$arrangement)
  expect_output(summary(res1), "S_D")
  expect_output(summary(res1), "Redistribution")
  expect_error(sppt(vancouver_ct, group_col = "id",
                    count_col = c("BNER2021", "BNEC2021"),
                    similarity = "yes"), "TRUE or FALSE")
})

test_that("S_D follows its definition and reproduces the published values", {
  res <- sppt(vancouver_ct, group_col = "id",
              count_col = c("BNER2021", "BNEC2021"), similarity = TRUE,
              verbose = FALSE, create_maps = FALSE, arrangement = FALSE,
              clusters = FALSE)
  x <- sppt_similarity(res)
  a <- vancouver_ct$BNER2021 / sum(vancouver_ct$BNER2021)
  b <- vancouver_ct$BNEC2021 / sum(vancouver_ct$BNEC2021)
  expect_equal(x$moved, c("BNER2021", "BNEC2021"))
  # Census tracts, 2021, alpha = 0.05, mid-p: 253 and 286 events
  expect_equal(x$events, c(253, 286))
  expect_equal(attr(x, "s_index_d"), 1 - 286 / 2085)
  expect_equal(x$events, x$share * c(sum(vancouver_ct$BNER2021),
                                     sum(vancouver_ct$BNEC2021)))
  expect_true(all(x$s_retest >= 0.95))
  expect_true(all(x$flagged_left <= floor(0.05 * 127)))
  sh <- attr(x, "shares")
  expect_equal(sum(sh$BNER2021), 1)
  expect_equal(sum(sh$BNEC2021), 1)
  expect_equal(0.5 * sum(abs(sh$BNER2021 - a)), x$share[1])
  expect_equal(0.5 * sum(abs(sh$BNEC2021 - b)), x$share[2])
  # Exact p-values: 226 and 268 events
  ex <- sppt_similarity(sppt(vancouver_ct, group_col = "id",
                             count_col = c("BNER2021", "BNEC2021"),
                             pvalue_type = "exact", verbose = FALSE,
                             create_maps = FALSE, arrangement = FALSE,
                             clusters = FALSE))
  expect_equal(ex$events, c(226, 268))
  # Dissemination areas, mid-p: 98 and 89 events
  # lambda_min = 1.466 at DAs, so sppt() warns of low power
  da <- sppt_similarity(suppressWarnings(
    sppt(vancouver_da, group_col = "id",
         count_col = c("BNER2021", "BNEC2021"), verbose = FALSE,
         create_maps = FALSE, arrangement = FALSE, clusters = FALSE)))
  expect_equal(da$events, c(98, 89))
})

test_that("bootstrap S_D still works as in version 1.1.0", {
  res <- sppt(vancouver_ct, group_col = "id",
              count_col = c("BNER2021", "BNEC2021"), method = "bootstrap",
              B = 999, seed = 1, similarity = TRUE, verbose = FALSE,
              create_maps = FALSE, arrangement = FALSE, clusters = FALSE)
  x <- sppt_similarity(res)
  expect_equal(attr(x, "method"), "bootstrap")
  expect_true(all(x$margin >= 0.05) && all(x$p_retest >= 0.95))
  expect_equal(attr(x, "s_index_d"), 1 - min(x$share))
  y1 <- sppt_similarity(res, seed = 5)
  y2 <- sppt_similarity(res, seed = 5)
  expect_equal(y1, y2)
})

test_that("S_D is 1 when nothing has to move", {
  cnt <- c(40, 60, 80, 100, 120)
  sim <- sppt:::similarity_perm(cnt, 2 * cnt, rep(TRUE, 5), "a", "b",
                                alpha = 0.05, type = "mid")
  expect_equal(sim$s_index_d, 1)
  expect_equal(sim$directions$share, c(0, 0))
  sb <- sppt:::similarity_search(cnt, 2 * cnt, "a", "b", alpha = 0.05,
                                 B = 999, seed = 1)
  expect_equal(sb$s_index_d, 1)
})

test_that("S_D against a random distribution moves the observed pattern", {
  res <- sppt(vancouver_ct, group_col = "id", count_col = "BNER2021",
              similarity = TRUE, verbose = FALSE, create_maps = FALSE,
              arrangement = FALSE, clusters = FALSE)
  x <- sppt_similarity(res)
  expect_equal(nrow(x), 1L)
  expect_equal(x$moved, "BNER2021")
  expect_equal(attr(x, "s_index_d"), 1 - x$share)
  expect_gte(x$s_retest, 0.95)
  # Under a correction bootstrap S_D uses the uncorrected B
  rb <- sppt(vancouver_ct, group_col = "id",
             count_col = c("BNER2021", "BNEC2021"), method = "bootstrap",
             seed = 1, correction = "bonferroni", similarity = TRUE,
             verbose = FALSE, create_maps = FALSE, arrangement = FALSE,
             clusters = FALSE)
  expect_equal(attr(rb, "sppt_summary")$similarity$B, 4999)
})

test_that("a single column is tested against a random distribution", {
  res <- sppt(vancouver_ct, group_col = "id", count_col = "BNER2021",
              B = 199, seed = 1, verbose = FALSE, create_maps = FALSE,
              arrangement = FALSE)
  s <- attr(res, "sppt_summary")
  # Exact binomial test against the expected share
  i <- 5
  N <- sum(vancouver_ct$BNER2021)
  q <- s$random$p_ref[i]
  x <- vancouver_ct$BNER2021[i]
  k <- 0:N
  f <- stats::dbinom(k, N, q)
  d <- abs(k - N * q)
  dx <- abs(x - N * q)
  mid <- sum(f[d > dx + 1e-9]) + sum(f[abs(d - dx) <= 1e-9]) / 2
  expect_equal(res$pvalue[i], signif(mid, 6))
  expect_equal(s$base_name, "random")
  expect_equal(s$random$side, "base")
  expect_equal(s$random$by, "area")   # default exposure for polygons
  a <- as.numeric(sf::st_area(vancouver_ct))
  expect_equal(res$random, sum(vancouver_ct$BNER2021) * a / sum(a),
               tolerance = 1e-6)
  expect_equal(s$n_eligible, 127L)   # units with no events are eligible
  same <- sppt(vancouver_ct, group_col = "id",
               count_col = c("random", "BNER2021"), B = 199, seed = 1,
               verbose = FALSE, create_maps = FALSE, arrangement = FALSE)
  expect_equal(same$pvalue, res$pvalue)
  # Either side can be random; p-values do not depend on the side
  rev <- sppt(vancouver_ct, group_col = "id",
              count_col = c("BNER2021", "random"), B = 199, seed = 1,
              verbose = FALSE, create_maps = FALSE, arrangement = FALSE)
  expect_equal(rev$pvalue, res$pvalue)
  expect_equal(rev$sig_pvalue_dir, -res$sig_pvalue_dir)
  expect_error(sppt(vancouver_ct, group_col = "id",
                    count_col = c("random", "random")), "At most one")
  expect_error(sppt(vancouver_ct, group_col = "id", count_col = "BNER2021",
                    fix_base = TRUE), "fix_base")
  un <- sppt(vancouver_ct, group_col = "id", count_col = "BNER2021",
             random_by = "units", B = 199, seed = 1, verbose = FALSE,
             create_maps = FALSE, arrangement = FALSE)
  expect_equal(un$random, rep(sum(vancouver_ct$BNER2021) / 127, 127),
               tolerance = 1e-6)
  expect_equal(attr(un, "sppt_summary")$random$by, "units")
})

test_that("random_by uses length for lines and accepts an exposure column", {
  # Street-segment-like layer: tract boundaries as lines
  ln <- sf::st_cast(sf::st_boundary(vancouver_ct[1:40, ]), "MULTILINESTRING")
  r_ln <- sppt(ln, group_col = "id", count_col = "BNER2021", B = 199,
               seed = 1, verbose = FALSE, create_maps = FALSE,
               arrangement = FALSE)
  len <- as.numeric(sf::st_length(ln))
  expect_equal(r_ln$random, sum(ln$BNER2021) * len / sum(len),
               tolerance = 1e-6)
  expect_equal(attr(r_ln, "sppt_summary")$random$by, "length")

  d <- vancouver_ct
  d$pop <- seq_len(127)
  r_pop <- sppt(d, group_col = "id", count_col = "BNER2021",
                random_by = "pop", B = 199, seed = 1, verbose = FALSE,
                create_maps = FALSE, arrangement = FALSE)
  expect_equal(r_pop$random, sum(d$BNER2021) * d$pop / sum(d$pop),
               tolerance = 1e-6)
  expect_equal(attr(r_pop, "sppt_summary")$random$by, "pop")

  expect_error(sppt(d, group_col = "id", count_col = "BNER2021",
                    random_by = "nope"), "no column")
  d$chr <- "a"
  expect_error(sppt(d, group_col = "id", count_col = "BNER2021",
                    random_by = "chr"), "numeric")
  d$neg <- c(-1, rep(1, 126))
  expect_error(sppt(d, group_col = "id", count_col = "BNER2021",
                    random_by = "neg"), "non-negative")
  d$z <- c(0, rep(1, 126))
  expect_warning(sppt(d, group_col = "id", count_col = "BNER2021",
                      random_by = "z", B = 199, seed = 1, verbose = FALSE,
                      create_maps = FALSE, arrangement = FALSE),
                 "zero exposure")
  pts <- suppressWarnings(sf::st_centroid(vancouver_ct))
  expect_error(sppt(pts, group_col = "id", count_col = "BNER2021"),
               "polygons \\(area\\) or all lines")
})

test_that("the random test flags at about alpha when the pattern is random", {
  set.seed(3)
  d <- vancouver_ct
  a <- as.numeric(sf::st_area(d))
  rate <- mean(replicate(40, {
    d$x <- as.integer(stats::rmultinom(1, 1000, a / sum(a)))
    mean(sppt(d, group_col = "id", count_col = "x", B = 499,
              verbose = FALSE, create_maps = FALSE,
              arrangement = FALSE)$sig_pvalue)
  }))
  expect_gt(rate, 0.025)
  expect_lt(rate, 0.065)
})

test_that("CI overlap notes when many units have one pattern empty", {
  da <- suppressWarnings(sppt(vancouver_da, group_col = "id",
                              count_col = c("BNER2021", "BNEC2021"), B = 199,
                              seed = 1, calculate_ci = TRUE, verbose = FALSE,
                              create_maps = FALSE, arrangement = FALSE))
  expect_gt(attr(da, "sppt_summary")$ci_one_empty, 0.2)
  expect_output(print(da), "prefer the p-values")
  ct <- sppt(vancouver_ct, group_col = "id",
             count_col = c("BNER2021", "BNEC2021"), B = 199, seed = 1,
             calculate_ci = TRUE, verbose = FALSE, create_maps = FALSE,
             arrangement = FALSE)
  expect_lt(attr(ct, "sppt_summary")$ci_one_empty, 0.2)
})

test_that("S_D is on by default for permutation, off for the bootstrap", {
  run <- function(...) suppressWarnings(
    sppt(vancouver_ct, group_col = "id",
         count_col = c("BNER2021", "BNEC2021"), verbose = FALSE,
         create_maps = FALSE, arrangement = FALSE, clusters = FALSE, ...))
  s <- function(r) attr(r, "sppt_summary")$similarity
  expect_false(is.null(s(run())))
  expect_equal(s(run())$s_index_d,
               attr(sppt_similarity(run(similarity = FALSE)), "s_index_d"))
  expect_null(s(run(similarity = FALSE)))
  expect_null(s(run(method = "bootstrap", B = 199, seed = 1)))
  expect_silent(r <- run(compare = "counts"))
  expect_null(s(r))
  expect_warning(sppt(vancouver_ct, group_col = "id",
                      count_col = c("BNER2021", "BNEC2021"), verbose = FALSE,
                      create_maps = FALSE, arrangement = FALSE,
                      clusters = FALSE, compare = "counts",
                      similarity = TRUE), "not defined")
  expect_error(run(similarity = NA), "TRUE or FALSE")
})

test_that("large integer counts do not overflow (p-values, sameness, S_D, Gini)", {
  set.seed(1)
  ct <- vancouver_ct
  w <- as.numeric(sf::st_area(ct))
  ct$A <- as.integer(stats::rmultinom(1, 650000L, w))
  ct$B <- as.integer(stats::rmultinom(1, 650000L, w))
  r <- sppt(ct, group_col = "id", count_col = c("A", "B"),
            create_maps = FALSE, verbose = FALSE)
  expect_false(anyNA(r$p_value))
  s <- attr(r, "sppt_summary")
  expect_true(is.finite(s$s_index_pv))
  expect_true(is.finite(s$sameness$s_index))
  x <- as.integer(stats::rmultinom(1, 650000L, rep(1, 14188)))
  expect_equal(gini_value(x), gini_value(as.numeric(x)))
  expect_false(is.na(gini_value(x)))
})

test_that("sppt_expected() reproduces the published power line", {
  e <- sppt_expected(c(1, exp(1)))
  expect_equal(round(e$power_pred, 3), c(0.298, 0.473))
  expect_true(all(e$power_lo <= e$power_mean & e$power_mean <= e$power_hi))
  expect_true(all(e$fdr_lo <= e$fdr_mean & e$fdr_mean <= e$fdr_hi))
  expect_true(all(e$n_pairs >= 8))
  out <- sppt_expected(c(0.3, 500))
  expect_true(all(is.na(out$power_pred)))
  expect_match(out$note, "outside the simulated range")
  expect_match(sppt_expected(3, alpha = 0.02)$note, "not simulated")
  expect_match(sppt_expected(3, correction = "holm")$note, "not simulated")
  # FDR rises as the share of units that truly differ falls
  f <- sapply(c(10, 25, 40), function(s) sppt_expected(5, signal = s)$fdr_mean)
  expect_true(all(diff(f) < 0))
})

test_that("the printout gives expected performance and cluster sizes", {
  out <- capture.output(res <- sppt(vancouver_ct, group_col = "id",
                                    count_col = c("BNEC2019", "BNEC2021"),
                                    seed = 1, create_maps = FALSE))
  expect_true(any(grepl("^  Expected", out)))
  expect_true(any(grepl("^  Cluster sizes", out)))
  s <- attr(res, "sppt_summary")
  expect_equal(s$expected$power_pred,
               sppt_expected(s$lambda_min)$power_pred)
  expect_length(s$clusters$needed, 6)
  sout <- capture.output(summary(res))
  expect_true(any(grepl("^  Expected", sout)))
  expect_true(any(grepl("^  Cluster sizes", sout)))
  r2 <- sppt(vancouver_ct, group_col = "id", count_col = "BNEC2021",
             seed = 1, verbose = FALSE, create_maps = FALSE)
  expect_match(attr(r2, "sppt_summary")$expected$note, "not simulated")
})
