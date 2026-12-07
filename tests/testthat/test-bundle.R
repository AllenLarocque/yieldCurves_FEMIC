library(data.table)

test_that("readFemicBundle reads the three tables with character IDs and no index column", {
  b <- fixtureBundle()
  expect_named(b, c("au", "curves", "points"))
  expect_false("V1" %in% names(b$au))
  expect_false("V1" %in% names(b$points))
  expect_type(b$au$au_id, "character")
  expect_type(b$au$managed_curve_id, "character")
  expect_type(b$points$curve_id, "character")
  expect_equal(nrow(b$au), 10L)
  expect_error(readFemicBundle(tempfile()), "missing")
})

test_that("the unmanaged curves validate and carry FEMIC's points", {
  b <- fixtureBundle()
  yc <- femicYieldCurves(b, "40", source = fixtureSource)
  expect_silent(integrationSchemas::validateYieldCurves(yc))
  expect_named(yc, names(integrationSchemas::yieldCurvesColumns()))
  expect_type(yc$age, "integer")
  ids <- paste("40", b$au$stratum_code, b$au$si_level, sep = "|")
  expect_setequal(unique(yc$curveID), ids)
  expect_true("40|BWBS_AT+SW|L" %in% yc$curveID)
  # rows ordered by au_id, then age
  auOf <- setNames(b$au$au_id, ids)[yc$curveID]
  expect_identical(order(as.numeric(auOf), yc$age), seq_len(nrow(yc)))
  # volumes equal the points of each AU's unmanaged curve; age 0 added at volume 0
  for (i in seq_len(nrow(b$au))) {
    p <- b$points[curve_id == b$au$unmanaged_curve_id[i]][order(x)]
    got <- yc[curveID == ids[i]]
    expect_equal(got[age > 0L, age], as.integer(p$x))
    expect_equal(got[age > 0L, volume], p$y)
    expect_equal(got[age == 0L, volume], 0)
  }
  expect_equal(nrow(yc), nrow(b$points[curve_id %in% b$au$unmanaged_curve_id]) + nrow(b$au))
  expect_equal(unique(yc$source), fixtureSource)
  expect_equal(unique(yc$native), "volume")
  expect_equal(unique(yc$utilisation), "12.5/10/30")
  expect_equal(unique(yc$volumeBasis), "net")
  expect_equal(unique(yc$conversion), "none (VDYP7/TIPSY via FEMIC)")
  expect_true(all(is.na(yc$biomass)) && all(is.na(yc$volumeTotal)))
  expect_identical(attr(yc, "managedMissing"), character())
})

test_that("curveSet = 'managed' takes managed_curve_id", {
  b <- fixtureBundle()
  yc <- femicYieldCurves(b, "40", curveSet = "managed", source = fixtureSource)
  integrationSchemas::validateYieldCurves(yc)
  p <- b$points[curve_id == "4021000"][order(x)]  # TIPSY curve of BWBS_AT L
  got <- yc[curveID == "40|BWBS_AT|L"]
  expect_equal(got$age, as.integer(p$x))          # starts at 0: nothing added
  expect_equal(got$volume, p$y)
  # BWBS_SB L has no TIPSY curve: its managed_curve_id is the unmanaged one
  p2 <- b$points[curve_id == "4001001"][order(x)]
  expect_equal(yc[curveID == "40|BWBS_SB|L" & age > 0L, volume], p2$y)
})

test_that("an AU whose managed curve is missing keeps its unmanaged curve and says so", {
  b <- fixtureBundle()
  b$points <- b$points[curve_id != "4022000"]       # managed curve of BWBS_AT M (AU 4002000)
  expect_message(yc <- femicYieldCurves(b, "40", curveSet = "managed", source = fixtureSource),
                 "4002000.*40\\|BWBS_AT\\|M.*unmanaged")
  p <- b$points[curve_id == "4002000"][order(x)]
  expect_equal(yc[curveID == "40|BWBS_AT|M" & age > 0L, volume], p$y)
  expect_identical(attr(yc, "managedMissing"), "4002000")
  # the unmanaged set does not need managed curves
  expect_silent(femicYieldCurves(b, "40", source = fixtureSource))
})

test_that("bad bundles stop with the reason", {
  b <- fixtureBundle()
  b1 <- b; b1$points <- b1$points[curve_id != "4001000"]
  expect_error(femicYieldCurves(b1, "40", source = fixtureSource), "4001000")
  b2 <- b; b2$points <- copy(b2$points)[, x := as.numeric(x)][1L, x := 1.5]
  expect_error(femicYieldCurves(b2, "40", source = fixtureSource), "whole years")
  expect_error(femicYieldCurves(b, "41", source = fixtureSource), "tsa 40")
  b3 <- b; b3$au <- copy(b3$au)[2L, si_level := "L"]
  expect_error(femicYieldCurves(b3, "40", source = fixtureSource), "40\\|BWBS_AT\\|L")
  expect_error(femicYieldCurves(b, "40", curveSet = "both", source = fixtureSource))
})

test_that("integer64 and double curve IDs (as fread gives for long IDs) give the same table", {
  b <- fixtureBundle()
  ref <- femicYieldCurves(b, "40", source = fixtureSource)
  b64 <- b
  b64$points <- copy(b$points)[, curve_id := bit64::as.integer64(curve_id)]
  b64$au <- copy(b$au)[, unmanaged_curve_id := as.numeric(unmanaged_curve_id)]
  expect_identical(femicYieldCurves(b64, "40", source = fixtureSource), ref)
  expect_identical(idToCharacter(bit64::as.integer64("4001000001")), "4001000001")
  expect_identical(idToCharacter(c(4001000001, NA)), c("4001000001", NA))
})

test_that("managed: AUs without a TIPSY curve are named in a message; unused unmanaged points are not needed", {
  b <- fixtureBundle()
  expect_message(femicYieldCurves(b, "40", curveSet = "managed", source = fixtureSource),
                 "1 AU\\(s\\) have no TIPSY.*4001001 \\(40\\|BWBS_SB\\|L\\)")
  b$points <- b$points[curve_id != "4001000"]   # unmanaged curve of BWBS_AT L, unused under managed
  yc <- suppressMessages(femicYieldCurves(b, "40", curveSet = "managed", source = fixtureSource))
  expect_true("40|BWBS_AT|L" %in% yc$curveID)
  expect_error(femicYieldCurves(b, "40", source = fixtureSource), "4001000")
})
