test_that("site layers: each cell takes its VRI polygon; NA outside any polygon (offline)", {
  r <- toyRaster()
  s <- femicSiteLayers(r, vect = toyVRI())
  expect_named(s, c("bec", "siteIndex", "becDefault"))
  expect_identical(s$becDefault, "BWBS")  # 8 BWBS, 7 SBS cells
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
  expect_identical(femicSiteLayers(r, vect = part), list(bec = "SBS", siteIndex = 18, becDefault = "SBS"))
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
                    tileDir = td, attempts = 2L, wait = 0)),
    "VRI tile 3/4.*failed after 2 attempts.*issue sending.*2 of 4 tiles are not saved yet \\(2 saved")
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

# A 1 x 4 raster (100 m cells) and two polygons that tie in cell 3: B covers x 0-240,
# A x 260-400, so cell 3 has 10 sub-cells of each and 5 in neither.
tieCase <- function() {
  r <- terra::rast(nrows = 1, ncols = 4, xmin = 0, xmax = 400, ymin = 0, ymax = 100,
                   crs = "EPSG:3005", vals = 1:4)
  v <- terra::vect(c("POLYGON ((260 0, 400 0, 400 100, 260 100, 260 0))",
                     "POLYGON ((0 0, 240 0, 240 100, 0 100, 0 0))"), crs = "EPSG:3005")
  v$BEC_ZONE_CODE <- c("SBS", "BWBS")  # A, B
  v$SITE_INDEX <- c(20, 15)
  list(r = r, v = v)
}
tieServer <- function(v, reverse = FALSE) {
  function(tr) {
    x <- v[terra::is.related(v, terra::as.polygons(terra::ext(tr), crs = "EPSG:3005"), "intersects")]
    if (reverse) x[rev(seq_len(nrow(x)))] else x
  }
}

test_that("canonical order: tie cells do not depend on the tiling or the WFS order", {
  tc <- tieCase()
  v <- tc$v
  v$FEATURE_ID <- c(2e15 + 2, 2e15 + 1)  # B has the smaller id: ties go to B
  ref <- femicSiteLayers(tc$r, vect = v)
  expect_identical(ref$bec[3], "BWBS")
  expect_identical(femicSiteLayers(tc$r, vect = v[2:1])$bec, ref$bec)
  for (ts in c(400, 200, 100)) for (rev in c(FALSE, TRUE)) {
    s <- suppressMessages(femicSiteLayers(tc$r, fetch = tieServer(v, rev), useCache = FALSE,
                                          tileSize = ts, tileDir = tempfile("tiles_")))
    expect_identical(s, ref, info = paste(ts, rev))
  }
  # ids >= 1e15 that differ only in the last digit stay distinct
  nv <- femicNormaliseTile(v)
  expect_identical(nrow(femicDedupeTiles(rbind(nv, nv))), 2)
  expect_identical(femicOrderVRI(nv)$BEC_ZONE_CODE, c("BWBS", "SBS"))
})

test_that("tile schemas: tiles with other column types and columns give the same layers", {
  tc <- tieCase()
  v <- tc$v
  v$FEATURE_ID <- c(2, 1)  # B smaller: ties go to B
  ref <- femicSiteLayers(tc$r, vect = v)
  # the west tile gives FEATURE_ID as text and an extra id column; the east one numbers
  mixed <- function(tr) {
    x <- tieServer(v)(tr)
    if (terra::ext(tr)$xmin == 0 && terra::ext(tr)$xmax < 400) {
      x$FEATURE_ID <- as.character(x$FEATURE_ID)
      x$id <- paste0("fid-", x$FEATURE_ID)
      x <- x[, c("id", "SITE_INDEX", "FEATURE_ID", "BEC_ZONE_CODE")]
    }
    x
  }
  for (ts in c(400, 200, 100)) {
    s <- suppressMessages(femicSiteLayers(tc$r, fetch = mixed, useCache = FALSE, tileSize = ts,
                                          tileDir = tempfile("tiles_")))
    expect_identical(s, ref, info = ts)
  }
  nt <- femicNormaliseTile(mixed(terra::rast(extent = terra::ext(0, 200, 0, 100), resolution = 100,
                                           crs = "EPSG:3005")))
  expect_identical(names(nt), c("BEC_ZONE_CODE", "SITE_INDEX", "FEATURE_ID", "idKey"))
  expect_type(nt$FEATURE_ID, "double")
  expect_identical(terra::crs(nt), terra::crs("EPSG:3005"))
})

test_that("tile overlaps: deduplicated only on the exact ID and geometry", {
  # text IDs that are one double apart: P1 (x 0-240, in both tiles) and P2 (x 240-400)
  r <- terra::rast(nrows = 1, ncols = 4, xmin = 0, xmax = 400, ymin = 0, ymax = 100,
                   crs = "EPSG:3005", vals = 1:4)
  v <- terra::vect(c("POLYGON ((0 0, 240 0, 240 100, 0 100, 0 0))",
                     "POLYGON ((240 0, 400 0, 400 100, 240 100, 240 0))"), crs = "EPSG:3005")
  v$BEC_ZONE_CODE <- c("BWBS", "SBS")
  v$SITE_INDEX <- c(15, 20)
  v$FEATURE_ID <- c("9007199254740992", "9007199254740993")
  msgs <- testthat::capture_messages(
    s <- femicSiteLayers(r, fetch = tieServer(v), useCache = FALSE, tileSize = 200,
                         tileDir = tempfile("tiles_")))
  expect_identical(s$bec, c("BWBS", "BWBS", "SBS", "SBS"))
  expect_true(any(grepl("VRI: 2 polygons from 2 tiles \\(1 duplicates", msgs)))
  # the same ID with another geometry (two parts of one feature) is kept
  nv <- femicNormaliseTile(v)
  nv$idKey <- "c:1"
  expect_identical(nrow(femicDedupeTiles(rbind(nv, nv[1]))), 2)
  expect_identical(nrow(femicDedupeTiles(rbind(nv, nv))), 2)
})

test_that("supplied polygons are not deduplicated by FEATURE_ID", {
  r <- terra::rast(nrows = 1, ncols = 2, xmin = 0, xmax = 200, ymin = 0, ymax = 100,
                   crs = "EPSG:3005", vals = 1:2)
  v <- terra::vect(c("POLYGON ((0 0, 100 0, 100 100, 0 100, 0 0))",
                     "POLYGON ((100 0, 200 0, 200 100, 100 100, 100 0))"), crs = "EPSG:3005")
  v$BEC_ZONE_CODE <- "BWBS"
  v$SITE_INDEX <- 15
  v$FEATURE_ID <- 5  # two fragments of one feature
  s <- femicSiteLayers(r, vect = v)
  expect_identical(s$bec, c("BWBS", "BWBS"))
  expect_identical(s$siteIndex, c(15, 15))
})

test_that("a tile without a CRS: a failed attempt when fetched; deleted and refetched when saved", {
  noCrs <- function(tr) { x <- toyVRI(); terra::crs(x) <- ""; x }
  expect_error(suppressMessages(femicSiteLayers(toyRaster(), fetch = noCrs, useCache = FALSE,
                                                tileSize = 200, tileDir = tempfile("tiles_"),
                                                attempts = 2L, wait = 0)),
               "failed after 2 attempts.*no CRS")
  td <- tempfile("tiles_")
  srv <- tileServer()
  ref <- suppressMessages(femicSiteLayers(toyRaster(), fetch = srv$fetch, useCache = FALSE,
                                          tileSize = 200, tileDir = td))
  f1 <- sort(list.files(td, full.names = TRUE))[1]
  x <- terra::unwrap(readRDS(f1))
  terra::crs(x) <- ""
  saveRDS(terra::wrap(x), f1)
  srv2 <- tileServer()
  msgs <- testthat::capture_messages(
    s <- femicSiteLayers(toyRaster(), fetch = srv2$fetch, useCache = FALSE, tileSize = 200,
                         tileDir = td))
  expect_true(any(grepl("could not be read \\(VRI polygons have no CRS\\); deleting", msgs)))
  expect_length(srv2$st$calls, 1L)
  expect_identical(s, ref)
})

test_that("attempts: the number of tries is `attempts`, with attempts - 1 waits", {
  srv <- tileServer(fail = function(x, y, attempt) TRUE)
  msgs <- character(0)
  expect_error(withCallingHandlers(
    femicSiteLayers(toyRaster(), fetch = srv$fetch, useCache = FALSE, tileSize = 400,
                    tileDir = tempfile("tiles_"), attempts = 3L, wait = 0),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") }),
    "failed after 3 attempts")
  expect_length(srv$st$calls, 3L)
  expect_identical(sum(grepl("retrying", msgs)), 2L)
})

test_that("becDefault is over non-NA cells, the same tiled or untiled", {
  # 2 x 4 cells: SBS on column 1, no polygon on column 2 (forest), BWBS on columns 3-4,
  # which are NA in pixelGroupMap (their tile is skipped when tiled)
  r <- terra::rast(nrows = 2, ncols = 4, xmin = 0, xmax = 400, ymin = 0, ymax = 200,
                   crs = "EPSG:3005", vals = c(1, 2, NA, NA, 3, 4, NA, NA))
  v <- terra::vect(c("POLYGON ((0 0, 100 0, 100 200, 0 200, 0 0))",
                     "POLYGON ((200 0, 400 0, 400 200, 200 200, 200 0))"), crs = "EPSG:3005")
  v$BEC_ZONE_CODE <- c("SBS", "BWBS")
  v$SITE_INDEX <- c(18, 15)
  v$FEATURE_ID <- c(1, 2)
  one <- suppressMessages(femicSiteLayers(r, fetch = tieServer(v), useCache = FALSE,
                                          tileSize = 400, tileDir = tempfile("tiles_")))
  two <- suppressMessages(femicSiteLayers(r, fetch = tieServer(v), useCache = FALSE,
                                          tileSize = 200, tileDir = tempfile("tiles_")))
  expect_identical(one$becDefault, "SBS")
  expect_identical(two$becDefault, "SBS")
  expect_identical(femicSiteLayers(r, vect = v)$becDefault, "SBS")
  expect_identical(one$bec[c(1, 5)], c("SBS", "SBS"))
  expect_identical(one$bec[c(3, 4)], c("BWBS", "BWBS"))  # BWBS is the zone of most cells
  # the classifier takes it
  f <- makeFemicClassifier(two, moduleCrosswalk(), "40")
  cd <- data.table::data.table(pixelGroup = 1:4, speciesCode = factor("Pinu_con"), age = 40L, B = 5000L)
  res <- suppressMessages(f(toyInventory(cd, r), cd, r))
  expect_true(all(startsWith(res$curveID, "40|SBS_PL|")))
  # no forest cell with a zone: makeFemicClassifier stops
  expect_error(makeFemicClassifier(list(bec = c("SBS", NA), siteIndex = c(1, 2), becDefault = NA_character_),
                                   moduleCrosswalk(), "40"), "no non-NA cell")
})

test_that("an unreadable or invalid saved tile is deleted and fetched again", {
  td <- tempfile("tiles_")
  srv <- tileServer()
  ref <- suppressMessages(femicSiteLayers(toyRaster(), fetch = srv$fetch, useCache = FALSE,
                                          tileSize = 200, tileDir = td))
  files <- sort(list.files(td, full.names = TRUE))
  expect_length(files, 4L)
  writeLines("not an rds", files[1])                       # unreadable
  bad <- toyVRI()
  bad$BEC_ZONE_CODE <- NULL
  saveRDS(terra::wrap(bad), files[2])                       # readable, lacks a column
  srv2 <- tileServer()
  msgs <- testthat::capture_messages(
    s <- femicSiteLayers(toyRaster(), fetch = srv2$fetch, useCache = FALSE, tileSize = 200,
                         tileDir = td, wait = 0))
  expect_identical(sum(grepl("could not be read.*deleting it and fetching the tile again", msgs)), 2L)
  expect_length(srv2$st$calls, 2L)
  expect_identical(sum(grepl("from disk", msgs)), 2L)
  expect_identical(s, ref)
  expect_length(list.files(td), 4L)
  # a fetch result without the VRI columns is a failed attempt and is never saved
  noCols <- function(tr) { x <- toyVRI(); x$SITE_INDEX <- NULL; x }
  td2 <- tempfile("tiles_")
  expect_error(suppressMessages(femicSiteLayers(toyRaster(), fetch = noCols, useCache = FALSE,
                                                tileSize = 200, tileDir = td2, attempts = 2L,
                                                wait = 0)),
               "VRI tile 1/4.*failed after 2 attempts.*lacks column\\(s\\) SITE_INDEX.*4 of 4 tiles are not saved yet \\(0 saved")
  expect_length(list.files(td2), 0L)
})

test_that("a tile whose file cannot be written is used but not counted as saved", {
  td <- tempfile("tiles_")
  dir.create(td)
  r <- toyRaster()
  tiles <- femicVRITiles(r, rep(TRUE, 16), tileSize = 200)
  dir.create(femicTileFile(td, tiles[1, ], terra::crs(r)))  # a folder where tile 1's file goes
  srv <- tileServer(fail = function(x, y, attempt) x == 1e6 + 200 && y == 1e6 + 200)  # tile 2
  msgs <- character(0)
  expect_error(withCallingHandlers(
    femicSiteLayers(r, fetch = srv$fetch, useCache = FALSE, tileSize = 200, tileDir = td,
                    attempts = 1L, wait = 0),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") }),
    "VRI tile 2/4.*4 of 4 tiles are not saved yet \\(0 saved")
  expect_true(any(grepl("VRI tile 1/4.*could not be saved", msgs)))
  expect_true(any(grepl("VRI tile 1/4.*fetched, not saved", msgs)))
  expect_length(list.files(td, pattern = "^tile_"), 0L)  # no temporary file left
  # without the failing tile, the run completes with the unsaved tile in memory
  good <- tileServer()
  s <- suppressMessages(femicSiteLayers(r, fetch = good$fetch, useCache = FALSE, tileSize = 200,
                                        tileDir = td, wait = 0))
  expect_identical(s, femicSiteLayers(r, vect = toyVRI()))
})

test_that("the tile file name does not depend on R's number formatting options", {
  b <- c(xmin = 1000000, xmax = 1000100, ymin = 2000000, ymax = 2000100)
  f0 <- femicTileFile("d", b, "crs")
  withr::local_options(list(scipen = -9))
  expect_identical(femicTileFile("d", b, "crs"), f0)
  withr::local_options(list(scipen = 100))
  expect_identical(femicTileFile("d", b, "crs"), f0)
})
