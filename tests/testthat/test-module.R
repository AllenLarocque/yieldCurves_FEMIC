suppressPackageStartupMessages(library(SpaDES.core))

makeSim <- function(params = list()) {
  simInit(times = list(start = 1, end = 1), modules = "yieldCurves_FEMIC",
          params = list(yieldCurves_FEMIC = params, .globals = list(verbose = FALSE)),
          paths = list(modulePath = moduleParent(), inputPath = tempfile("in_"),
                       outputPath = tempfile("out_")))
}

test_that("init stops on an unknown or unset femicUnit, listing the units (offline)", {
  expect_error(spades(makeSim(list(femicUnit = "99")), debug = FALSE), "\\(40\\).*got 99")
  expect_error(spades(makeSim(), debug = FALSE), "\\(40\\)")
  expect_error(spades(makeSim(list(femicUnit = "40", curveSet = "both")), debug = FALSE),
               "curveSet")
})

test_that("metadata: yieldCurves, curveFallbacks and standClassifier (functions) are created", {
  md <- moduleMetadata(module = "yieldCurves_FEMIC", path = moduleParent())
  oo <- md$outputObjects
  expect_setequal(oo$objectName, c("yieldCurves", "curveFallbacks", "standClassifier"))
  expect_identical(oo$objectClass[oo$objectName == "curveFallbacks"], "function")
  expect_identical(oo$objectClass[oo$objectName == "standClassifier"], "function")
  expect_setequal(md$inputObjects$objectName, c("pixelGroupMap", "cohortData", "femicSitePolygons"))
  expect_identical(md$version, numeric_version("0.2.2"))
})

test_that("init finds the module's data folder when the module path has several folders", {
  empty <- tempfile("emptyModules_")
  dir.create(empty)
  sim <- simInit(times = list(start = 1, end = 1), modules = "yieldCurves_FEMIC",
                 params = list(yieldCurves_FEMIC = list(femicUnit = "99"),
                               .globals = list(verbose = FALSE)),
                 paths = list(modulePath = c(empty, moduleParent()), inputPath = tempfile("in_"),
                              outputPath = tempfile("out_")))
  # reaching the unit check means data/femicUnits.csv was read from the right folder
  expect_error(spades(sim, debug = FALSE), "\\(40\\).*got 99")
})

# A simulation whose bundle files (the fixture) are already in a temporary inputPath
# (fixtureInputPath(), helper-isolation.R: no download, no shared folder) and whose VRI
# polygons are supplied (no WFS query): init runs offline.
offlineSim <- function(objects) {
  inp <- fixtureInputPath("40")
  simInit(times = list(start = 1, end = 1), modules = "yieldCurves_FEMIC",
          params = list(yieldCurves_FEMIC = list(femicUnit = "40"), .globals = list(verbose = FALSE)),
          paths = list(modulePath = moduleParent(), inputPath = inp, outputPath = tempfile("out_"),
                       cachePath = tempfile("cache_")),
          objects = objects)
}

test_that("init sets standClassifier from the VRI site layers; it classifies stands (offline)", {
  withr::local_options(list(reproducible.verbose = -1, reproducible.useCache = FALSE))
  r <- toyRaster(rep(1:2, 8))
  cd <- data.table::data.table(pixelGroup = 1:2, speciesCode = factor(c("Popu_tre", "Pinu_con")),
                               age = 40L, B = 5000L)
  sim <- suppressMessages(spades(offlineSim(list(pixelGroupMap = r, cohortData = cd,
                                                 femicSitePolygons = toyVRI())), debug = FALSE))
  expect_true(is.function(sim$standClassifier))
  expect_identical(parent.env(environment(sim$standClassifier)), globalenv())
  ## the fixture's 10 AUs, not the full 30-AU bundle
  expect_identical(data.table::uniqueN(sim$yieldCurves$curveID), 10L)
  res <- suppressMessages(
    expectMeetsClassifierContract(sim$standClassifier, toyInventory(cd, r), cd, r))
  expect_true(all(grepl("^40\\|(BWBS|SBS)_(AT|PL)\\|[LMH]$", res$curveID)))
})

test_that("init stops naming a cohortData species missing from the crosswalk (offline)", {
  withr::local_options(list(reproducible.verbose = -1, reproducible.useCache = FALSE))
  r <- toyRaster(rep(1L, 16))
  cd <- data.table::data.table(pixelGroup = 1L, speciesCode = factor("Fake_sp"), age = 40L, B = 1L)
  expect_error(suppressMessages(spades(offlineSim(list(pixelGroupMap = r, cohortData = cd,
                                                       femicSitePolygons = toyVRI())), debug = FALSE)),
               "Fake_sp")
  expect_error(suppressMessages(spades(offlineSim(list(femicSitePolygons = toyVRI())), debug = FALSE)),
               "pixelGroupMap")
})

test_that("init publishes the zone-first fallbacks and warns about AUs the crosswalk cannot give (offline)", {
  withr::local_options(list(reproducible.verbose = -1, reproducible.useCache = FALSE))
  r <- toyRaster(rep(1:2, 8))
  cd <- data.table::data.table(pixelGroup = 1:2, speciesCode = factor(c("Popu_tre", "Pinu_con")),
                               age = 40L, B = 5000L)
  objs <- list(pixelGroupMap = r, cohortData = cd, femicSitePolygons = toyVRI())
  ## the fixture's AUs can all be given: no such warning, and no memory-leak warning
  w <- character()
  sim <- withCallingHandlers(suppressMessages(spades(offlineSim(objs), debug = FALSE)),
                             warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") })
  expect_false(any(grepl("no LandR species maps to|memory leak", w)))
  expect_true(is.function(sim$curveFallbacks))
  expect_identical(names(formals(sim$curveFallbacks)), c("curveID", "available"))
  expect_identical(environment(sim$curveFallbacks), globalenv())
  expect_identical(as.character(sim$curveFallbacks("40|ESSF_BL|M", c("40|ESSF_SW|M", "40|BWBS_SB|M"))),
                   c("40|ESSF_BL|L", "40|ESSF_BL|H", "40|ESSF_SW|M"))
  ## a crosswalk that cannot give SW (a copy of the module without Pice_gla): init warns, naming
  ## the SW AUs (the bundle's tables are not edited)
  mp <- tempfile("modules_")
  dest <- file.path(mp, "yieldCurves_FEMIC")
  dir.create(dest, recursive = TRUE)
  file.copy(file.path(moduleRoot(), c("yieldCurves_FEMIC.R", "R", "data")), dest, recursive = TRUE)
  cwf <- file.path(dest, "data", "speciesCrosswalk.csv")
  cw <- data.table::fread(cwf)
  data.table::fwrite(cw[speciesCode != "Pice_gla"], cwf)
  s2 <- offlineSim(objs)
  SpaDES.core::modulePath(s2) <- mp
  ## the fixture's SW AUs: BWBS_SW L, M, ESSF_SW M and BWBS_AT+SW L, M, H
  expect_warning(suppressMessages(spades(s2, debug = FALSE)),
                 "6 AU\\(s\\) of unit 40 have species codes that no LandR species maps to.*BWBS_SW\\|L; SW")
})

test_that("tests are isolated: no shared input folder, temporary cache, no URL fetched", {
  expect_null(getOption("reproducible.inputPaths"))
  expect_null(getOption("reproducible.destinationPathShared"))
  expect_true(startsWith(normalizePath(getOption("reproducible.cachePath"), mustWork = FALSE),
                         normalizePath(tempdir())))
  expect_true(startsWith(normalizePath(getOption("reproducible.tempPath"), mustWork = FALSE),
                         normalizePath(tempdir())))
  remap <- getOption("reproducible.urlRemap")
  expect_true(is.function(remap))
  units <- readFemicUnits(file.path(moduleRoot(), "data", "femicUnits.csv"))
  u <- femicBundleUrls(femicUnitInfo("40", units))
  expect_true(all(startsWith(vapply(u, remap, ""), "file://")))
  expect_true(all(file.exists(sub("^file://", "", vapply(u, remap, "")))))
  expect_identical(remap("https://example.org/x.csv"), "http://127.0.0.1:9/blocked/x.csv")
  ## femicDownload() follows the remap, as prepInputs() would
  expect_identical(femicResolveUrl(u[["au"]]), remap(u[["au"]]))
})
