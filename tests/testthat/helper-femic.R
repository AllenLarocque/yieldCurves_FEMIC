# Make the module's helpers available to unit tests (SpaDES sources R/ itself in a run).
local({
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  for (f in list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE))
    source(f, local = FALSE)
})

moduleRoot <- function() normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
moduleParent <- function() {
  root <- moduleRoot()
  stopifnot(file.exists(file.path(root, "yieldCurves_FEMIC.R")))
  dirname(root)
}

# The trimmed TSA 40 bundle in fixtures/tsa40 (see fixtures/README.md).
fixtureBundle <- function() readFemicBundle(testthat::test_path("fixtures", "tsa40"))
fixtureSource <- "FEMIC femic-tsa40-instance@d6c2f50"

# The module's species crosswalk.
moduleCrosswalk <- function() readSpeciesCrosswalk(file.path(moduleRoot(), "data", "speciesCrosswalk.csv"))

# A 4 x 4 raster in BC Albers (100 m cells) and two VRI polygons: the west half is
# BWBS with site index 15, the east half SBS with site index 20, except that the
# north-east cell (column 4, row 1) lies in no polygon.
toyRaster <- function(vals = 1:16) {
  terra::rast(nrows = 4, ncols = 4, xmin = 1e6, xmax = 1e6 + 400, ymin = 1e6, ymax = 1e6 + 400,
              crs = "EPSG:3005", vals = vals, names = "pixelGroup")
}
toyVRI <- function() {
  west <- "POLYGON ((1000000 1000000, 1000200 1000000, 1000200 1000400, 1000000 1000400, 1000000 1000000))"
  east <- "POLYGON ((1000200 1000000, 1000400 1000000, 1000400 1000300, 1000300 1000300, 1000300 1000400, 1000200 1000400, 1000200 1000000))"
  v <- terra::vect(c(west, east), crs = "EPSG:3005")
  v$BEC_ZONE_CODE <- c("BWBS", "SBS")
  v$SITE_INDEX <- c(15, 20)
  v
}

# The standClassifier contract checks of standInventory_LandR's applyStandClassifier()
# (Task 2), restated here (code is not shared across repositories): the result is a
# valid stand inventory with the same rows, order and other columns, character stratum
# and curveID, and a non-blank curveID on every pixel with age and leadingSpecies; the
# classifier leaves cohortData and pixelGroupMap unchanged.
expectMeetsClassifierContract <- function(classifier, inv, cohortData, pixelGroupMap) {
  cdBefore <- data.table::copy(cohortData)
  pgBefore <- terra::values(pixelGroupMap, mat = FALSE)
  res <- classifier(data.table::copy(inv), cohortData, pixelGroupMap)
  testthat::expect_true(data.table::is.data.table(res))
  testthat::expect_silent(integrationSchemas::validateStandInventory(res))
  testthat::expect_identical(res$pixelIndex, inv$pixelIndex)
  testthat::expect_type(res$stratum, "character")
  testthat::expect_type(res$curveID, "character")
  others <- setdiff(names(integrationSchemas::standInventoryColumns()), c("stratum", "curveID"))
  for (nm in others) testthat::expect_identical(res[[nm]], inv[[nm]], info = nm)
  plannable <- !is.na(res$age) & !is.na(res$leadingSpecies)
  testthat::expect_false(any(plannable & (is.na(res$curveID) | !nzchar(trimws(res$curveID)))))
  testthat::expect_identical(cohortData, cdBefore)
  testthat::expect_identical(terra::values(pixelGroupMap, mat = FALSE), pgBefore)
  invisible(res)
}

# A stand inventory for the pixels of `pixelGroupMap` whose group is in cohortData,
# as standInventory_LandR builds it (leading species by summed B, B-weighted age).
toyInventory <- function(cohortData, pixelGroupMap, year = 1L) {
  cd <- data.table::as.data.table(cohortData)[, list(pixelGroup, speciesCode = as.character(speciesCode), age, B = as.numeric(B))]
  sp <- cd[, list(B = sum(B)), by = list(pixelGroup, speciesCode)]
  data.table::setorderv(sp, c("pixelGroup", "B", "speciesCode"), c(1L, -1L, 1L))
  lead <- sp[, list(leadingSpecies = speciesCode[1L]), by = pixelGroup]
  grp <- cd[, list(totB = sum(B), wAge = sum(B * age)), by = pixelGroup][lead, on = "pixelGroup"]
  grp[, age := ifelse(totB > 0, wAge / totB, NA_real_)]
  grp[totB <= 0, leadingSpecies := NA_character_]
  pg <- terra::values(pixelGroupMap, mat = FALSE)
  pix <- data.table::data.table(pixelIndex = seq_along(pg), pixelGroup = as.integer(pg))[!is.na(pixelGroup)]
  out <- grp[pix, on = "pixelGroup", nomatch = NULL][, list(
    pixelIndex = as.integer(pixelIndex), standID = as.integer(pixelGroup), year = as.integer(year),
    age = as.numeric(age), leadingSpecies = as.character(leadingSpecies))]
  out[, yearsSinceDisturbance := NA_integer_]
  out <- data.table::rbindlist(list(integrationSchemas::newStandInventory(), out), use.names = TRUE, fill = TRUE)
  data.table::setorderv(out, "pixelIndex")
  integrationSchemas::validateStandInventory(out, pixelGroupMap)
}
