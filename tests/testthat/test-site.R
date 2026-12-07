test_that("site layers: each cell takes its VRI polygon; NA outside any polygon (offline)", {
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

test_that("site layers: a cell takes the polygon with the largest overlap, not the one at its centre", {
  # one 100 m cell: SBS (SI 20) is a strip from x = 25 to 65 through the centre (40 %),
  # BWBS (SI 15) the rest (60 %)
  r <- terra::rast(nrows = 1, ncols = 1, xmin = 0, xmax = 100, ymin = 0, ymax = 100, crs = "EPSG:3005")
  bwbs <- "MULTIPOLYGON (((0 0, 25 0, 25 100, 0 100, 0 0)), ((65 0, 100 0, 100 100, 65 100, 65 0)))"
  sbs <- "POLYGON ((25 0, 65 0, 65 100, 25 100, 25 0))"
  v <- terra::vect(c(bwbs, sbs), crs = "EPSG:3005")
  v$BEC_ZONE_CODE <- c("BWBS", "SBS")
  v$SITE_INDEX <- c(15, 20)
  s <- femicSiteLayers(r, vect = v)
  expect_identical(s$bec, "BWBS")
  expect_identical(s$siteIndex, 15)  # the site index of the same polygon
  # the cell centre alone would give SBS
  expect_identical(terra::extract(v, terra::vect(cbind(50, 50), crs = "EPSG:3005"))$BEC_ZONE_CODE, "SBS")
  # a polygon covering only part of a cell (not its centre) still gives the cell a zone
  part <- terra::vect("POLYGON ((0 0, 30 0, 30 100, 0 100, 0 0))", crs = "EPSG:3005")
  part$BEC_ZONE_CODE <- "SBS"
  part$SITE_INDEX <- 18
  expect_identical(femicSiteLayers(r, vect = part), list(bec = "SBS", siteIndex = 18))
})

test_that("site layers: the WFS area of interest covers the whole raster after projection", {
  # a 4 x 3 degree lon/lat raster in north-east BC: straight lines between the four
  # projected corners cut off parts of the edge cells
  r <- terra::rast(nrows = 30, ncols = 40, xmin = -124, xmax = -120, ymin = 56, ymax = 59,
                   crs = "EPSG:4326")
  aoi <- femicAOI(r)
  expect_true(terra::same.crs(aoi, "EPSG:3005"))
  # points just inside the raster's edges, every 0.01 degree along each side
  lon <- seq(-124, -120, by = 0.01)
  lat <- seq(56, 59, by = 0.01)
  d <- 1e-4
  edge <- rbind(cbind(lon, 59 - d), cbind(lon, 56 + d), cbind(-124 + d, lat), cbind(-120 - d, lat))
  edge <- edge[edge[, 1] > -124 & edge[, 1] < -120 & edge[, 2] > 56 & edge[, 2] < 59, ]
  pts <- terra::project(terra::vect(edge, crs = "EPSG:4326"), "EPSG:3005")
  expect_true(all(terra::is.related(pts, aoi, "within")))
  corners4 <- terra::project(terra::as.polygons(terra::ext(r), crs = "EPSG:4326"), "EPSG:3005")
  expect_false(all(terra::is.related(pts, corners4, "within")))  # what the densifying fixes
})
