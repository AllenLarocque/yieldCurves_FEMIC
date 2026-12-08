defineModule(sim, list(
  name = "yieldCurves_FEMIC",
  description = paste(
    "Yield-curve provider for BC management units modelled with UBC FRESH's FEMIC:",
    "reads one unit's FEMIC model-input bundle (au_table, curve_table,",
    "curve_points_table, from the unit's public femic-tsa<NN>-instance repository",
    "at a pinned commit) into the shared yieldCurves table of integrationSchemas",
    "(curveID <unit>|<stratum_code>|<si_level>; net merchantable volume, m3/ha,",
    "12.5 cm+ utilisation), publishes a zone-first fallback rule for missing curves",
    "as curveFallbacks, and a standClassifier for standInventory_LandR that puts each",
    "LandR stand in a FEMIC analysis unit: BEC zone and site index from BC's VRI",
    "(static), leading species from the LandR cohorts (each classification)."
  ),
  keywords = c("yield curves", "FEMIC", "VDYP7", "TIPSY", "harvest planning", "British Columbia"),
  authors = c(
    person(c("Allen"), "Larocque", role = c("aut", "cre"),
           email = "38874024+AllenLarocque@users.noreply.github.com")
  ),
  childModules = character(0),
  version = list(yieldCurves_FEMIC = "0.2.2"),
  spatialExtent = terra::ext(rep(0, 4)),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = list("README.md"),
  reqdPkgs = list("data.table", "bit64", "reproducible", "SpaDES.core", "terra", "sf", "bcdata (>= 0.5.3)", "digest",
                  "AllenLarocque/integrationSchemas@10e542c34c326820d4dd20d374f117730c82744a (>= 0.5.0)"),
  parameters = bindrows(
    defineParameter("femicUnit", "character", NA_character_, NA, NA,
                    paste("The FEMIC management unit whose curves are read, e.g. \"40\" for",
                          "TSA 40. Must be a unit listed in the module's data/femicUnits.csv",
                          "(instance repository and pinned commit per unit); init stops",
                          "listing those units otherwise. No default: the study area chooses it.")),
    defineParameter("curveSet", "character", "unmanaged", NA, NA,
                    paste("Which curve of each analysis unit to use: \"unmanaged\" (default;",
                          "FEMIC's unmanaged_curve_id, VDYP7 natural stands) or \"managed\"",
                          "(managed_curve_id, TIPSY, for all stands; AUs without a TIPSY curve",
                          "in FEMIC, or whose managed curve has no points, keep their",
                          "unmanaged curve, with a message naming them).")),
    defineParameter("vriTileSize", "numeric", 50000, 0, NA,
                    paste("Side of the square tiles in which the VRI is read from the BC WFS,",
                          "in the CRS units of pixelGroupMap (metres when projected), rounded",
                          "to whole cells. Only tiles holding a non-NA cell of pixelGroupMap",
                          "are read; each tile is retried on failure and saved under",
                          "inputPath(sim)/yieldCurves_FEMIC/vriTiles, so a rerun after a failure",
                          "reads only the missing tiles. Not used when femicSitePolygons is",
                          "supplied."))
  ),
  inputObjects = bindrows(
    expectsInput("pixelGroupMap", "SpatRaster",
                 desc = paste("LandR pixel groups. Its geometry (CRS, extent, cells) is used at",
                              "init to read the VRI BEC zone and site index of each cell; the",
                              "classifier is called with the current map.")),
    expectsInput("cohortData", "data.table",
                 desc = paste("LandR cohorts. Optional at init: when present, its species are",
                              "checked against data/speciesCrosswalk.csv (init stops naming",
                              "any species missing from it); the classifier reads the current",
                              "cohorts at each call.")),
    expectsInput("femicSitePolygons", "SpatVector",
                 desc = paste("Optional VRI polygons with columns BEC_ZONE_CODE and SITE_INDEX",
                              "(e.g. a local copy of VEG_COMP_LYR_R1_POLY). When NULL",
                              "(default), they are read from the BC WFS (bcdata) for the",
                              "extent of pixelGroupMap, and cached."))
  ),
  outputObjects = bindrows(
    createsOutput("yieldCurves", "data.table",
                  desc = paste("Yield curves of the FEMIC unit",
                               "(integrationSchemas::yieldCurvesColumns()): one row per curve",
                               "and age, curveID <unit>|<stratum_code>|<si_level>, volume =",
                               "FEMIC net merchantable volume (m3/ha), ordered by AU then age.")),
    createsOutput("curveFallbacks", "function",
                  desc = paste("function(curveID, available) (makeCurveFallbacksFEMIC():",
                               "curveFallbacksFEMIC() with the module's crosswalk): candidate",
                               "curves for a missing curveID, best first, zone first (same stratum",
                               "at another site-index level; in the same zone the leading species",
                               "alone, then the same genus, then the same species group; then the",
                               "species combination, then the leading species, in another zone),",
                               "for integrationSchemas::resolveCurves(fallbacks = ).")),
    createsOutput("standClassifier", "function",
                  desc = paste("standClassifier(standInventory, cohortData, pixelGroupMap) for",
                               "standInventory_LandR: fills stratum",
                               "<BEC>_<speciesCombo>|<si_level> and curveID",
                               "<unit>|<BEC>_<speciesCombo>|<si_level> (makeFemicClassifier())."))
  )
))

doEvent.yieldCurves_FEMIC <- function(sim, eventTime, eventType) {
  switch(
    eventType,
    init = {
      sim <- InitFEMIC(sim)
    },
    warning(noEventWarning(sim))
  )
  return(invisible(sim))
}

InitFEMIC <- function(sim) {
  cs <- P(sim)$curveSet
  if (length(cs) != 1L || is.na(cs) || !cs %in% c("unmanaged", "managed"))
    stop("curveSet must be \"unmanaged\" or \"managed\", got ", paste(format(cs), collapse = ", "))
  ## this module's folder: the module path may hold several folders (moduleDir(), R/moduleDir.R)
  units <- readFemicUnits(file.path(moduleDir(modulePath(sim), currentModule(sim)), "data",
                                    "femicUnits.csv"))
  info <- femicUnitInfo(P(sim)$femicUnit, units)
  bundle <- prepFemicBundle(info, inputPath = inputPath(sim))
  sim$yieldCurves <- femicYieldCurves(bundle, unit = info$unit, curveSet = cs,
                                      source = femicSource(info))
  crosswalk <- readSpeciesCrosswalk(file.path(moduleDir(modulePath(sim), currentModule(sim)),
                                              "data", "speciesCrosswalk.csv"))
  sim$curveFallbacks <- makeCurveFallbacksFEMIC(crosswalk)
  ## AUs whose species codes no LandR species maps to: no stand is ever classed into them
  bad <- femicUnproducibleAUs(bundle, crosswalk)
  if (nrow(bad))
    warning("yieldCurves_FEMIC: ", nrow(bad), " AU(s) of unit ", info$unit, " have species codes ",
            "that no LandR species maps to in data/speciesCrosswalk.csv, so no stand can be given ",
            "their curve exactly (only as a fallback): ",
            paste0(bad$au_id, " (", bad$stratum_code, "|", bad$si_level, "; ", bad$codes, ")",
                   collapse = ", "), call. = FALSE)
  ## classifier: init runs at priority 1 (.first()), before standInventory_LandR's first build
  ## (inventoryPriority, default 2), and the module order puts this module first because
  ## standInventory_LandR expects the standClassifier created here.
  if (is.null(sim$pixelGroupMap))
    stop("yieldCurves_FEMIC: pixelGroupMap is needed at init to read the VRI site layers")
  if (!is.null(sim$cohortData)) checkCrosswalkCovers(sim$cohortData$speciesCode, crosswalk)
  site <- femicSiteLayers(sim$pixelGroupMap, vect = sim$femicSitePolygons,
                          cachePath = cachePath(sim), tileSize = P(sim)$vriTileSize,
                          tileDir = file.path(inputPath(sim), "yieldCurves_FEMIC", "vriTiles"))
  sim$standClassifier <- makeFemicClassifier(site, crosswalk, info$unit)
  invisible(sim)
}
