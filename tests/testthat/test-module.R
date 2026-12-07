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
  expect_identical(md$version, numeric_version("0.2.0"))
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

# A simulation whose bundle files are already in inputPath (no download) and whose VRI
# polygons are supplied (no WFS query): init runs offline.
offlineSim <- function(objects) {
  inp <- tempfile("in_")
  units <- readFemicUnits(file.path(moduleRoot(), "data", "femicUnits.csv"))
  args <- femicPrepArgs(femicUnitInfo("40", units), inp)
  for (nm in names(args)) {
    dir.create(args[[nm]]$destinationPath, recursive = TRUE, showWarnings = FALSE)
    file.copy(file.path(testthat::test_path("fixtures", "tsa40"), femicBundleFiles()[[nm]]),
              file.path(args[[nm]]$destinationPath, args[[nm]]$targetFile))
  }
  simInit(times = list(start = 1, end = 1), modules = "yieldCurves_FEMIC",
          params = list(yieldCurves_FEMIC = list(femicUnit = "40"), .globals = list(verbose = FALSE)),
          paths = list(modulePath = moduleParent(), inputPath = inp, outputPath = tempfile("out_"),
                       cachePath = tempfile("cache_")),
          objects = objects)
}

test_that("init sets standClassifier from the VRI site layers; it classifies stands (offline)", {
  withr::local_options(list(reproducible.verbose = -1, reproducible.useCache = FALSE,
                            reproducible.destinationPathShared = NULL))
  r <- toyRaster(rep(1:2, 8))
  cd <- data.table::data.table(pixelGroup = 1:2, speciesCode = factor(c("Popu_tre", "Pinu_con")),
                               age = 40L, B = 5000L)
  sim <- suppressMessages(spades(offlineSim(list(pixelGroupMap = r, cohortData = cd,
                                                 femicSitePolygons = toyVRI())), debug = FALSE))
  expect_true(is.function(sim$standClassifier))
  expect_identical(parent.env(environment(sim$standClassifier)), globalenv())
  expect_true(nrow(sim$yieldCurves) > 0L)
  res <- suppressMessages(
    expectMeetsClassifierContract(sim$standClassifier, toyInventory(cd, r), cd, r))
  expect_true(all(grepl("^40\\|(BWBS|SBS)_(AT|PL)\\|[LMH]$", res$curveID)))
})

test_that("init stops naming a cohortData species missing from the crosswalk (offline)", {
  withr::local_options(list(reproducible.verbose = -1, reproducible.useCache = FALSE,
                            reproducible.destinationPathShared = NULL))
  r <- toyRaster(rep(1L, 16))
  cd <- data.table::data.table(pixelGroup = 1L, speciesCode = factor("Fake_sp"), age = 40L, B = 1L)
  expect_error(suppressMessages(spades(offlineSim(list(pixelGroupMap = r, cohortData = cd,
                                                       femicSitePolygons = toyVRI())), debug = FALSE)),
               "Fake_sp")
  expect_error(suppressMessages(spades(offlineSim(list(femicSitePolygons = toyVRI())), debug = FALSE)),
               "pixelGroupMap")
})
