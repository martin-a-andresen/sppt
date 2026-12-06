test_that("vancouver_seg is complete and linked to the bundled areas", {
  s <- vancouver_seg
  expect_s3_class(s, "sf")
  expect_equal(nrow(s), 14188L)
  expect_equal(unique(as.character(sf::st_geometry_type(s))), "LINESTRING")
  expect_equal(sf::st_crs(s), sf::st_crs(vancouver_ct))
  expect_equal(s$id, seq_len(nrow(s)))
  cnt <- paste0(rep(c("BNEC", "BNER"), each = 23), 2003:2025)
  expect_equal(names(s), c("id", "da", "ct", cnt, "geometry"))
  x <- as.matrix(sf::st_drop_geometry(s)[cnt])
  expect_false(anyNA(x))
  expect_true(all(x >= 0 & x == round(x)))
  expect_true(all(s$da %in% vancouver_da$id))
  expect_true(all(s$ct %in% vancouver_ct$id))
  # totals close to the areal data (events assigned separately)
  tot_seg <- colSums(x)
  tot_da <- colSums(sf::st_drop_geometry(vancouver_da)[cnt])
  expect_true(all(abs(tot_seg - tot_da) / tot_da < 0.02))
  expect_true(all(as.numeric(sf::st_length(s)) > 0))
})

test_that("line layers: touching segments are neighbours", {
  s <- vancouver_seg[vancouver_seg$ct == vancouver_seg$ct[1], ]
  nb <- unit_nb(s)
  expect_s3_class(nb, "nb")
  expect_length(nb, nrow(s))
  touch <- sf::st_intersects(sf::st_geometry(s))
  for (i in seq_len(min(20, nrow(s)))) {
    j <- setdiff(as.integer(touch[[i]]), i)
    expect_equal(nb[[i]], if (length(j)) sort(j) else 0L)
  }
  expect_true(has_contiguity(s))
  expect_true(has_contiguity(vancouver_ct))
  expect_false(has_contiguity(sf::st_centroid(sf::st_geometry(vancouver_ct))))
})

test_that("sppt() runs the arrangement and cluster tests on segments", {
  r <- suppressWarnings(sppt(vancouver_seg, group_col = "id",
                             count_col = c("BNEC2019", "BNEC2021"),
                             create_maps = FALSE, verbose = FALSE))
  s <- attr(r, "sppt_summary")
  expect_false(is.null(s$arrangement))
  expect_true(is.finite(s$arrangement$moran_I))
  expect_false(is.null(s$clusters))
  pdf(NULL)
  on.exit(grDevices::dev.off())
  m <- sppt_map(r)
  # line layers are drawn by colour, not fill
  aes_names <- names(m$pvalue$layers[[1]]$mapping)
  expect_true("colour" %in% aes_names)
  expect_false("fill" %in% aes_names)
  mc <- sppt_map(suppressWarnings(sppt(vancouver_ct, group_col = "id",
                                       count_col = c("BNEC2019", "BNEC2021"),
                                       create_maps = FALSE, verbose = FALSE)))
  expect_true("fill" %in% names(mc$pvalue$layers[[1]]$mapping))
})
