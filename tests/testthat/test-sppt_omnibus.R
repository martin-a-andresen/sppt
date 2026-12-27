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
    for (v in list(st$Q, abs(st$Z1), abs(st$Z2), st$Res, st$M)) {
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
    om <- sppt_omnibus(vancouver_ct, group_col = "id", count_col = cc,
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
  ex <- sppt_omnibus(d, "id", paste0("y", 1:5), verbose = FALSE)
  mc <- sppt_omnibus(d, "id", paste0("y", 1:5), route = "monte_carlo",
                     R = 99999, seed = 1, verbose = FALSE)
  expect_true(all(ex$y_route[1:3] == "exact"))
  expect_true(all(mc$y_route == "monte_carlo"))
  for (s in c("p_omnibus", "p_linear", "p_quadratic", "p_residual", "p_max"))
    expect_equal(mc[[paste0("y_", s)]][1:3], ex[[paste0("y_", s)]][1:3],
                 tolerance = 0.01)
})

test_that("units with no events are not tested, and inputs are checked", {
  d <- data.frame(id = 1:3, a1 = c(0, 4, 2), a2 = c(0, 1, 3), a3 = c(0, 0, 5))
  o <- sppt_omnibus(d, "id", c("a1", "a2", "a3"), verbose = FALSE)
  expect_equal(o$a_category[1], "no events")
  expect_true(is.na(o$a_p_omnibus[1]))
  expect_true(all(!is.na(o$a_p_omnibus[2:3])))
  expect_error(sppt_omnibus(d, "id", "a1"), "at least 2")
  d$a2[2] <- -1
  expect_error(sppt_omnibus(d, "id", c("a1", "a2")), "non-negative")
  d2 <- data.frame(id = 1:2, b1 = c(1, 2), b2 = c(0, 0))
  expect_error(sppt_omnibus(d2, "id", c("b1", "b2")), "no events")
})

test_that("planted trends, episodes and stable units", {
  M <- rbind(round(seq(5, 60, length.out = 10)),          # rising share
             c(20, 20, 20, 20, 90, 20, 20, 20, 20, 20),    # spike in year 5
             rep(20, 10))                                  # constant share
  M <- rbind(M, 2000 - colSums(M))
  d <- data.frame(id = 1:4, M)
  names(d)[-1] <- paste0("x", 2011:2020)
  o <- sppt_omnibus(d, "id", names(d)[-1], seed = 1, verbose = FALSE)
  expect_equal(o$x_category[1], "increasing")
  expect_equal(o$x_category[3], "stable")
  # The spike is located and its residual is significant; a spike in the
  # middle of the series also loads on the quadratic contrast (see the
  # classification note in the help)
  expect_equal(o$x_max_period[2], "x2015")
  expect_lte(o$x_p_residual_mid[2], 0.05)
})
