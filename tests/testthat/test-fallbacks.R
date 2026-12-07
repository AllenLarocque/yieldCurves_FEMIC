library(data.table)

fixtureIDs <- function() unique(femicYieldCurves(fixtureBundle(), "40", source = fixtureSource)$curveID)

test_that("a stratum that is not a unit (40|BWBS_BL|M) gets the generic curve, reported", {
  av <- fixtureIDs()
  cand <- curveFallbacksFEMIC("40|BWBS_BL|M", av)
  expect_identical(as.character(cand), c("40|BWBS_BL|L", "40|BWBS_BL|H"))
  expect_identical(attr(cand, "reason"), c("site index", "site index"))
  r <- integrationSchemas::resolveCurves(c("40|BWBS_BL|M", "40|BWBS_AT|L"), c(5, 100), av,
                                         fallbacks = curveFallbacksFEMIC)
  expect_equal(nrow(r), 1L)
  expect_identical(r$curveID, "40|BWBS_BL|M")
  expect_identical(r$reason, "generic")
  expect_identical(r$usedCurveID, "40|BWBS_AT|L")  # the requested curve with most area
})

test_that("40|BWBS_AT+SW|L: other levels, then the leading species alone", {
  av <- fixtureIDs()
  cand <- curveFallbacksFEMIC("40|BWBS_AT+SW|L", av)
  expect_identical(as.character(cand),
                   c("40|BWBS_AT+SW|M", "40|BWBS_AT+SW|H",
                     "40|BWBS_AT|L", "40|BWBS_AT|M", "40|BWBS_AT|H"))
  expect_identical(attr(cand, "reason"),
                   c("site index", "site index", rep("leading species", 3L)))
  r <- integrationSchemas::resolveCurves("40|BWBS_AT+SW|L", 1, av, fallbacks = curveFallbacksFEMIC)
  expect_equal(nrow(r), 0L)  # present in the fixture
  noMix <- av[!grepl("+", av, fixed = TRUE)]
  r <- integrationSchemas::resolveCurves("40|BWBS_AT+SW|L", 1, noMix, fallbacks = curveFallbacksFEMIC)
  expect_identical(r$usedCurveID, "40|BWBS_AT|L")
  expect_identical(r$reason, "leading species")
})

test_that("same species in another BEC zone comes after the other levels", {
  av <- fixtureIDs()
  cand <- curveFallbacksFEMIC("40|BWBS_SW|H", av)
  expect_identical(as.character(cand), c("40|BWBS_SW|M", "40|BWBS_SW|L", "40|ESSF_SW|M"))
  expect_identical(attr(cand, "reason"), c("site index", "site index", "zone"))
  r <- integrationSchemas::resolveCurves("40|BWBS_SW|H", 1, setdiff(av, c("40|BWBS_SW|M", "40|BWBS_SW|L")),
                                         fallbacks = curveFallbacksFEMIC)
  expect_identical(r$usedCurveID, "40|ESSF_SW|M")
  expect_identical(r$reason, "zone")
})

test_that("a mixed stratum's leading species is tried in its zone, then in other zones", {
  av <- fixtureIDs()
  cand <- curveFallbacksFEMIC("40|ESSF_SW+AT|L", av)
  expect_identical(as.character(cand),
                   c("40|ESSF_SW+AT|M", "40|ESSF_SW+AT|H",
                     "40|ESSF_SW|L", "40|ESSF_SW|M", "40|ESSF_SW|H",
                     "40|BWBS_SW|L", "40|BWBS_SW|M"))
  expect_identical(attr(cand, "reason"),
                   c("site index", "site index", rep("leading species", 3L),
                     rep("leading species, zone", 2L)))
})

test_that("other units' curves are never candidates; non-FEMIC IDs have none", {
  av <- c(fixtureIDs(), "41|ESSF_SW|M", "41|BWBS_AT+SW|L", "Pice_gla|med|1_01")
  cand <- curveFallbacksFEMIC("40|BWBS_SW|H", av)
  expect_false(any(startsWith(cand, "41|")))
  expect_length(curveFallbacksFEMIC("Pice_gla|med|1_01", av), 0L)
  expect_length(curveFallbacksFEMIC("40|BWBS|M", av), 0L)
  expect_length(curveFallbacksFEMIC("40|BWBS_SW|H", character()), 2L)
  expect_identical(attr(curveFallbacksFEMIC("40|x", av), "reason"), character())
})
