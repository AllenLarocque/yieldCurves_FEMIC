units <- function() readFemicUnits(file.path(moduleRoot(), "data", "femicUnits.csv"))

test_that("unknown femicUnit stops listing the known units", {
  expect_error(femicUnitInfo("99", units()), "one of .*\\(40\\).*got 99")
  expect_error(femicUnitInfo(NA_character_, units()), "\\(40\\)")
  expect_error(femicUnitInfo(c("40", "41"), units()), "\\(40\\)")
})

test_that("TSA 40 bundle URLs and source are pinned to the instance commit", {
  info <- femicUnitInfo("40", units())
  base <- paste0("https://raw.githubusercontent.com/UBC-FRESH/femic-tsa40-instance/",
                 "d6c2f50e4a93e0f0a8f54898866f724325f11bc9/data/model_input_bundle/")
  expect_identical(femicBundleUrls(info),
                   c(au = paste0(base, "au_table.csv"), curves = paste0(base, "curve_table.csv"),
                     points = paste0(base, "curve_points_table.csv")))
  expect_identical(femicSource(info), "FEMIC femic-tsa40-instance@d6c2f50")
})
