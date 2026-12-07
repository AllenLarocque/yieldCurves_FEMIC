library(data.table)

# A 1-row raster of n cells; cohorts and site per cell given directly.
lineRaster <- function(vals) {
  terra::rast(nrows = 1, ncols = length(vals), xmin = 0, xmax = 100 * length(vals),
              ymin = 0, ymax = 100, crs = "EPSG:3005", vals = vals, names = "pixelGroup")
}

test_that("classifier: site-index levels by the 35th/65th percentiles of each stratum", {
  n <- 11L  # one stratum, SI 10..20: cut points 13.5 and 16.5 (quantile type 7)
  r <- lineRaster(seq_len(n))
  cd <- data.table(pixelGroup = seq_len(n), speciesCode = factor("Popu_tre"), age = 40L, B = 5000L)
  site <- list(bec = rep("BWBS", n), siteIndex = as.numeric(10:20))
  f <- makeFemicClassifier(site, moduleCrosswalk(), "40")
  res <- expectMeetsClassifierContract(f, toyInventory(cd, r), cd, r)
  lv <- rep(c("L", "M", "H"), c(4, 3, 4))
  expect_identical(res$curveID, paste0("40|BWBS_AT|", lv))
  expect_identical(res$stratum, paste0("BWBS_AT|", lv))
})

test_that("classifier: levels are computed per stratum over the current pixels", {
  r <- lineRaster(1:6)
  cd <- data.table(pixelGroup = 1:6, speciesCode = factor(rep(c("Popu_tre", "Pice_gla"), each = 3)),
                   age = 40L, B = 5000L)
  site <- list(bec = rep("BWBS", 6), siteIndex = c(10, 20, 30, 1, 2, 3))
  f <- makeFemicClassifier(site, moduleCrosswalk(), "40")
  res <- f(toyInventory(cd, r), cd, r)
  expect_identical(res$curveID, paste0("40|", rep(c("BWBS_AT|", "BWBS_SW|"), each = 3),
                                       c("L", "M", "H")))
  # succession: pixel 3 turns to Pice_gla and is now ranked within BWBS_SW
  cd2 <- copy(cd)[pixelGroup == 3L, speciesCode := factor("Pice_gla", levels = levels(cd$speciesCode))]
  res2 <- f(toyInventory(cd2, r), cd2, r)
  expect_identical(res2$curveID[c(3, 4)], c("40|BWBS_SW|H", "40|BWBS_SW|L"))
  expect_identical(res2$curveID[1:2], c("40|BWBS_AT|L", "40|BWBS_AT|H"))
})

test_that("classifier: NA site index is M; cut points from known values; all NA is M", {
  r <- lineRaster(1:8)
  cd <- data.table(pixelGroup = 1:8, speciesCode = factor(rep(c("Popu_tre", "Pinu_con"), c(5, 3))),
                   age = 40L, B = 5000L)
  site <- list(bec = rep("SBS", 8), siteIndex = c(10, 12, 14, 16, NA, NA, NA, NA))
  f <- makeFemicClassifier(site, moduleCrosswalk(), "40")
  res <- expectMeetsClassifierContract(f, toyInventory(cd, r), cd, r)
  # AT: cut points of 10,12,14,16 are 12.1 / 13.9: L L H H, and the NA pixel M
  expect_identical(res$curveID[1:5], paste0("40|SBS_AT|", c("L", "L", "H", "H", "M")))
  expect_identical(res$curveID[6:8], rep("40|SBS_PL|M", 3))
})

test_that("classifier: pixels without a BEC zone take the most common zone, with a message", {
  r <- toyRaster()
  cd <- data.table(pixelGroup = 1:16, speciesCode = factor("Pinu_con"), age = 60L, B = 4000L)
  site <- femicSiteLayers(r, vect = toyVRI())  # cell 4 has no polygon; 8 BWBS, 7 SBS
  f <- makeFemicClassifier(site, moduleCrosswalk(), "40")
  inv <- toyInventory(cd, r)
  expect_message(res <- f(inv, cd, r), "1 pixel\\(s\\) have no VRI BEC zone.*BWBS")
  expect_identical(res$curveID[4L], "40|BWBS_PL|M")  # no site index: M
  expect_identical(res$curveID[1L], "40|BWBS_PL|H")  # all other SI 15: on both cut points, H
  expect_silent(f(inv, cd, r))  # reported once while the count is unchanged
  expectMeetsClassifierContract(f, inv, cd, r)
})

test_that("classifier: NA keys where there is no leading species; contract holds", {
  r <- lineRaster(c(1, 1, 2, NA, 3))
  cd <- data.table(pixelGroup = c(1L, 1L, 2L, 3L),
                   speciesCode = factor(c("Popu_tre", "Pice_gla", "Pice_mar", "Pinu_con")),
                   age = c(50L, 50L, 10L, 30L), B = c(6000L, 4000L, 0L, 3000L))
  site <- list(bec = rep("BWBS", 5), siteIndex = c(12, 14, 16, 18, 20))
  f <- makeFemicClassifier(site, moduleCrosswalk(), "40")
  inv <- toyInventory(cd, r)
  res <- expectMeetsClassifierContract(f, inv, cd, r)
  expect_identical(res$pixelIndex, c(1L, 2L, 3L, 5L))
  expect_true(is.na(res$curveID[3L]) && is.na(res$stratum[3L]))
  # a stratum of one pixel (BWBS_PL) is on both cut points: H, as FEMIC
  expect_identical(res$curveID[c(1, 2, 4)], c("40|BWBS_AT+SW|L", "40|BWBS_AT+SW|H", "40|BWBS_PL|H"))
})

test_that("classifier: a species missing from the crosswalk stops, naming it", {
  r <- lineRaster(1:2)
  cd <- data.table(pixelGroup = 1:2, speciesCode = factor(c("Pinu_con", "Abie_xyz")),
                   age = 40L, B = 5000L)
  f <- makeFemicClassifier(list(bec = c("BWBS", "BWBS"), siteIndex = c(10, 12)),
                           moduleCrosswalk(), "40")
  expect_error(f(toyInventory(cd, r), cd, r), "Abie_xyz")
})

test_that("classifier: its environment holds only its data and helpers, parent globalenv", {
  f <- makeFemicClassifier(list(bec = c("BWBS", NA), siteIndex = c(10, NA)), moduleCrosswalk(), "40")
  e <- environment(f)
  expect_identical(parent.env(e), globalenv())
  expect_setequal(ls(e, all.names = TRUE),
                  c("bec", "siteIndex", "crosswalk", "unit", "becDefault", "becFilledReported",
                    "femicStratum", "femicSiLevel", "checkCrosswalkCovers"))
  for (h in c("femicStratum", "femicSiLevel", "checkCrosswalkCovers"))
    expect_identical(environment(get(h, envir = e)), e)
  expect_error(makeFemicClassifier(list(bec = c(NA, NA), siteIndex = c(1, 2)), moduleCrosswalk(), "40"),
               "BEC")
  expect_error(makeFemicClassifier(list(bec = "BWBS", siteIndex = 1), moduleCrosswalk(), NA), "unit")
  r <- lineRaster(1:3)
  cd <- data.table(pixelGroup = 1:3, speciesCode = factor("Pinu_con"), age = 40L, B = 5000L)
  expect_error(f(toyInventory(cd, r), cd, r), "another raster")
})

test_that("femicSiLevel: FEMIC's bands", {
  expect_identical(femicSiLevel(10:20), rep(c("L", "M", "H"), c(4, 3, 4)))
  expect_identical(femicSiLevel(c(NA, NA)), c("M", "M"))
  # NA pixels are M and do not move the cut points (those of 10, 12, 14, 16)
  expect_identical(femicSiLevel(c(10, 12, 14, 16, NA, NA, NA)), c("L", "L", "H", "H", "M", "M", "M"))
  # 1:21: cut points exactly 8 and 14; a value on a cut point takes the higher level
  lv <- femicSiLevel(1:21)
  expect_identical(lv[c(7, 8, 13, 14, 15)], c("L", "M", "M", "H", "H"))
  expect_identical(lv, rep(c("L", "M", "H"), c(7, 6, 8)))
  # all equal: on both cut points, H (as FEMIC)
  expect_identical(femicSiLevel(c(5, 5, 5)), c("H", "H", "H"))
  expect_identical(femicSiLevel(7), "H")
})

test_that("classifier: missing BEC takes the site layer's most common zone, not the stands'", {
  # only cells 4 and 5 carry stands; cell 5 has no BEC; the site layer's mode is SBS
  r <- lineRaster(c(NA, NA, NA, 1, 2))
  cd <- data.table(pixelGroup = 1:2, speciesCode = factor("Pinu_con"), age = 40L, B = 5000L)
  site <- list(bec = c("SBS", "SBS", "SBS", "BWBS", NA), siteIndex = c(1, 2, 3, 15, 15))
  f <- makeFemicClassifier(site, moduleCrosswalk(), "40")
  expect_message(res <- f(toyInventory(cd, r), cd, r), "1 pixel.*SBS")
  expect_identical(res$curveID, c("40|BWBS_PL|H", "40|SBS_PL|H"))
  # no current stand has a zone: still classified from the site layer
  r2 <- lineRaster(c(NA, 1, 2))
  f2 <- makeFemicClassifier(list(bec = c("BWBS", NA, NA), siteIndex = c(10, 12, 14)),
                            moduleCrosswalk(), "40")
  res2 <- suppressMessages(expectMeetsClassifierContract(f2, toyInventory(cd, r2), cd, r2))
  expect_identical(res2$stratum, c("BWBS_PL|L", "BWBS_PL|H"))
})

test_that("classifier: an empty inventory comes back typed (character keys)", {
  r <- lineRaster(c(NA_integer_, NA_integer_))
  cd <- data.table(pixelGroup = 1L, speciesCode = factor("Pinu_con"), age = 40L, B = 5000L)
  f <- makeFemicClassifier(list(bec = c("BWBS", "BWBS"), siteIndex = c(10, 12)), moduleCrosswalk(), "40")
  inv <- toyInventory(cd, r)
  expect_identical(nrow(inv), 0L)
  res <- expectMeetsClassifierContract(f, inv, cd, r)
  expect_identical(nrow(res), 0L)
})
