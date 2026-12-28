
test_that("the number of clusters beyond chance is not capped by default", {
  res <- suppressWarnings(sppt(vancouver_da, group_col = "id",
              count_col = c("BNER2003", "BNER2025"), seed = 1,
              verbose = FALSE, create_maps = FALSE, clusters = FALSE))
  c0 <- sppt_clusters(res, nsim = 199, seed = 1)
  c6 <- sppt_clusters(res, nsim = 199, seed = 1, max_clusters = 6)
  n2 <- sum(c0$clusters$size >= 2)
  expect_equal(nrow(c0$ceiling), max(6L, n2))
  expect_equal(nrow(c6$ceiling), 6L)
  expect_gte(c0$settings$n_significant, c6$settings$n_significant)
  expect_true(all(c0$ceiling$min_size >= 2L))       # a unit alone is no cluster
  # the cap only truncates: the first six ceilings agree
  expect_equal(c0$ceiling$min_size[1:6], c6$ceiling$min_size)
  # clusters beyond chance stop at the first number of clusters that fails
  ex <- c0$tests$exceeds
  k_run <- if (ex[1]) which(c(!ex, TRUE))[1] - 1L else 0L
  expect_equal(c0$settings$n_significant, k_run)
  expect_equal(sum(!is.na(c0$significant)), sum(c0$clusters$size[seq_len(k_run)]))
  expect_output(print(c0), "cluster significance achieved")
  expect_match(cluster_lines(list(rule = "one_gap", n_clusters = 0L,
                                  largest = 2L, ceiling = 5L), "a", "b"),
               "cluster significance not achieved")
  expect_error(sppt_clusters(res, max_clusters = 0), "max_clusters")
})
