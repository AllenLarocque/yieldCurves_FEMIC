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
  s1 <- suppressMessages(femicSiteLayers(toyRaster(), fetch = fetch, cachePath = cp,
                                         tileDir = tempfile("tiles_")))
  s2 <- suppressMessages(femicSiteLayers(toyRaster(vals = 16:1), fetch = fetch, cachePath = cp,
                                         tileDir = tempfile("tiles_")))  # same geometry
  expect_identical(calls$n, 1L)
  expect_identical(s1, s2)
  expect_identical(s1, femicSiteLayers(toyRaster(), vect = toyVRI()))
  s3 <- suppressMessages(femicSiteLayers(toyRaster(), fetch = fetch, useCache = FALSE,
                                         tileDir = tempfile("tiles_")))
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

# A fetch serving toyVRI() (with FEATURE_ID) for the tile it is called with, counting
# calls by tile (its xmin, ymin); `fail(xmin, ymin, attempt)` says when to fail.
tileServer <- function(fail = function(x, y, attempt) FALSE, featureId = TRUE) {
  st <- new.env()
  st$calls <- character(0)
  fetch <- function(tr) {
    e <- terra::ext(tr)
    key <- paste(e$xmin, e$ymin)
    st$calls <- c(st$calls, key)
    if (fail(e$xmin, e$ymin, sum(st$calls == key))) stop("There was an issue sending this WFS request")
    v <- toyVRI()
    if (featureId) v$FEATURE_ID <- c(101, 102)
    v[terra::is.related(v, terra::as.polygons(e, crs = "EPSG:3005"), "intersects")]
  }
  list(fetch = fetch, st = st)
}

test_that("tiles: a grid aligned to the cells, only tiles with a non-NA cell", {
  r <- toyRaster()
  needed <- rep(TRUE, 16)
  t4 <- femicVRITiles(r, needed, tileSize = 200)
  expect_identical(nrow(t4), 4L)
  expect_equal(unname(t4[1, ]), c(1e6, 1e6 + 200, 1e6 + 200, 1e6 + 400))  # north-west first
  # only the south-east 2 x 2 cells needed: one tile
  needed <- rep(FALSE, 16)
  needed[c(11, 12, 15, 16)] <- TRUE
  t1 <- femicVRITiles(r, needed, tileSize = 200)
  expect_equal(unname(t1[1, ]), c(1e6 + 200, 1e6 + 400, 1e6, 1e6 + 200))
  # tiles are clipped to the raster; tile size is rounded to whole cells
  t3 <- femicVRITiles(r, rep(TRUE, 16), tileSize = 290)  # 3 cells
  expect_identical(nrow(t3), 4L)
  expect_true(all(t3[, "xmax"] <= 1e6 + 400 & t3[, "ymin"] >= 1e6))
  expect_identical(nrow(femicVRITiles(r, rep(FALSE, 16))), 0L)
  expect_error(femicVRITiles(r, needed, tileSize = 0), "vriTileSize")
})

test_that("tiled fetch: same layers as untiled; polygons spanning tiles kept once; NA tiles skipped", {
  srv <- tileServer()
  td <- tempfile("tiles_")
  expect_message(s <- femicSiteLayers(toyRaster(), fetch = srv$fetch, useCache = FALSE,
                                      tileSize = 200, tileDir = td),
                 "4/4 tiles done")
  expect_identical(s, femicSiteLayers(toyRaster(), vect = toyVRI()))
  expect_length(srv$st$calls, 4L)
  expect_length(list.files(td, pattern = "[.]rds$"), 4L)
  msgs <- testthat::capture_messages(
    femicSiteLayers(toyRaster(), fetch = srv$fetch, useCache = FALSE, tileSize = 200,
                    tileDir = tempfile("tiles_")))
  expect_true(any(grepl("VRI: 2 polygons from 4 tiles", msgs)))
  # without FEATURE_ID, duplicates are found by geometry and attributes
  srv2 <- tileServer(featureId = FALSE)
  msgs2 <- testthat::capture_messages(
    s2 <- femicSiteLayers(toyRaster(), fetch = srv2$fetch, useCache = FALSE, tileSize = 200,
                          tileDir = tempfile("tiles_")))
  expect_true(any(grepl("VRI: 2 polygons from 4 tiles", msgs2)))
  expect_identical(s2, s)
  # the north-west 2 x 2 cells NA in pixelGroupMap: that tile is not queried
  vals <- 1:16
  vals[c(1, 2, 5, 6)] <- NA
  srv3 <- tileServer()
  suppressMessages(femicSiteLayers(toyRaster(vals), fetch = srv3$fetch, useCache = FALSE,
                                   tileSize = 200, tileDir = tempfile("tiles_")))
  expect_length(srv3$st$calls, 3L)
  expect_false(paste(1e6, 1e6 + 200) %in% srv3$st$calls)
})

test_that("tiled fetch: a failed query is retried", {
  srv <- tileServer(fail = function(x, y, attempt) x == 1e6 + 200 && y == 1e6 && attempt < 3)
  msgs <- testthat::capture_messages(
    s <- femicSiteLayers(toyRaster(), fetch = srv$fetch, useCache = FALSE, tileSize = 200,
                         tileDir = tempfile("tiles_"), wait = 0))
  expect_identical(sum(grepl("failed \\(attempt [12] of 3.*retrying", msgs)), 2L)
  expect_identical(s, femicSiteLayers(toyRaster(), vect = toyVRI()))
})

test_that("tiled fetch: a tile failing every attempt stops naming it; a rerun resumes", {
  td <- tempfile("tiles_")
  bad <- tileServer(fail = function(x, y, attempt) x == 1e6 && y == 1e6)  # tile 3 of 4
  expect_error(suppressMessages(
    femicSiteLayers(toyRaster(), fetch = bad$fetch, useCache = FALSE, tileSize = 200,
                    tileDir = td, retries = 2L, wait = 0)),
    "VRI tile 3/4.*failed after 2 attempts.*issue sending.*2 of 4 tiles remain")
  expect_length(list.files(td, pattern = "[.]rds$"), 2L)  # tiles 1 and 2 saved
  expect_length(list.files(td), 2L)  # no partial file left
  good <- tileServer()
  msgs <- testthat::capture_messages(
    s <- femicSiteLayers(toyRaster(), fetch = good$fetch, useCache = FALSE, tileSize = 200,
                         tileDir = td, wait = 0))
  expect_identical(good$st$calls, c(paste(1e6, 1e6), paste(1e6 + 200, 1e6)))  # tiles 3, 4 only
  expect_identical(sum(grepl("from disk", msgs)), 2L)
  expect_identical(s, femicSiteLayers(toyRaster(), vect = toyVRI()))
})

test_that("tiled fetch: no polygon in any tile stops", {
  empty <- function(tr) toyVRI()[0, ]
  expect_error(suppressMessages(
    femicSiteLayers(toyRaster(), fetch = empty, useCache = FALSE, tileSize = 200,
                    tileDir = tempfile("tiles_"))), "no VRI polygon")
})
