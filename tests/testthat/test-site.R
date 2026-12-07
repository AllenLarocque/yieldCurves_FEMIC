test_that("site layers: each cell takes the VRI polygon at its centre; NA outside (offline)", {
  r <- toyRaster()
  s <- femicSiteLayers(r, vect = toyVRI())
  expect_named(s, c("bec", "siteIndex"))
  expect_length(s$bec, 16L)
  expect_type(s$bec, "character")
  expect_type(s$siteIndex, "double")
  colOf <- (seq_len(16) - 1L) %% 4L + 1L
  expect_identical(s$bec[colOf <= 2], rep("BWBS", 8))
  expect_identical(s$bec[colOf >= 3 & seq_len(16) != 4L], rep("SBS", 7))
  expect_true(is.na(s$bec[4L]) && is.na(s$siteIndex[4L]))
  expect_equal(s$siteIndex[colOf <= 2], rep(15, 8))
  expect_equal(s$siteIndex[12L], 20)
})

test_that("site layers: polygons in another CRS are projected; blank BEC and SI <= 0 are NA", {
  v <- toyVRI()
  v$BEC_ZONE_CODE <- c("BWBS", " ")
  v$SITE_INDEX <- c(0, 20)
  s <- femicSiteLayers(toyRaster(), vect = terra::project(v, "EPSG:4326"))
  colOf <- (seq_len(16) - 1L) %% 4L + 1L
  expect_identical(s$bec[colOf <= 2], rep("BWBS", 8))
  expect_true(all(is.na(s$bec[colOf >= 3])))
  expect_true(all(is.na(s$siteIndex[colOf <= 2])))
  expect_equal(s$siteIndex[12L], 20)
})

test_that("site layers: the fetch is called with the raster geometry, and cached on it", {
  calls <- new.env()
  calls$n <- 0L
  fetch <- function(r) {
    calls$n <- calls$n + 1L
    toyVRI()
  }
  cp <- tempfile("cache_")
  withr::local_options(list(reproducible.verbose = -1))
  s1 <- femicSiteLayers(toyRaster(), fetch = fetch, cachePath = cp)
  s2 <- femicSiteLayers(toyRaster(vals = 16:1), fetch = fetch, cachePath = cp)  # same geometry
  expect_identical(calls$n, 1L)
  expect_identical(s1, s2)
  expect_identical(s1, femicSiteLayers(toyRaster(), vect = toyVRI()))
  s3 <- femicSiteLayers(toyRaster(), fetch = fetch, useCache = FALSE)
  expect_identical(calls$n, 2L)
  expect_identical(s3, s1)
})

test_that("site layers: missing VRI columns stop", {
  v <- toyVRI()
  v$SITE_INDEX <- NULL
  expect_error(femicSiteLayers(toyRaster(), vect = v), "SITE_INDEX")
})
