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

test_that("metadata: yieldCurves and curveFallbacks (a function) are created", {
  md <- moduleMetadata(module = "yieldCurves_FEMIC", path = moduleParent())
  oo <- md$outputObjects
  expect_setequal(oo$objectName, c("yieldCurves", "curveFallbacks"))
  expect_identical(oo$objectClass[oo$objectName == "curveFallbacks"], "function")
  expect_identical(md$version, numeric_version("0.1.0"))
})
