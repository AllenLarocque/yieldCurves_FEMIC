defineModule(sim, list(
  name = "yieldCurves_FEMIC",
  description = paste(
    "Yield-curve provider for BC management units modelled with UBC FRESH's FEMIC:",
    "reads one unit's FEMIC model-input bundle (au_table, curve_table,",
    "curve_points_table, from the unit's public femic-tsa<NN>-instance repository",
    "at a pinned commit) into the shared yieldCurves table of integrationSchemas",
    "(curveID <unit>|<stratum_code>|<si_level>; net merchantable volume, m3/ha,",
    "12.5 cm+ utilisation), and publishes the FEMIC fallback rule for missing curves",
    "as curveFallbacks."
  ),
  keywords = c("yield curves", "FEMIC", "VDYP7", "TIPSY", "harvest planning", "British Columbia"),
  authors = c(
    person(c("Allen"), "Larocque", role = c("aut", "cre"),
           email = "38874024+AllenLarocque@users.noreply.github.com")
  ),
  childModules = character(0),
  version = list(yieldCurves_FEMIC = "0.1.0"),
  spatialExtent = terra::ext(rep(0, 4)),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = list("README.md"),
  reqdPkgs = list("data.table", "bit64", "reproducible", "SpaDES.core",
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
                          "unmanaged curve, with a message naming them)."))
  ),
  inputObjects = bindrows(
  ),
  outputObjects = bindrows(
    createsOutput("yieldCurves", "data.table",
                  desc = paste("Yield curves of the FEMIC unit",
                               "(integrationSchemas::yieldCurvesColumns()): one row per curve",
                               "and age, curveID <unit>|<stratum_code>|<si_level>, volume =",
                               "FEMIC net merchantable volume (m3/ha), ordered by AU then age.")),
    createsOutput("curveFallbacks", "function",
                  desc = paste("curveFallbacksFEMIC(curveID, available): candidate curves for a",
                               "missing curveID, best first (same stratum at another site-index",
                               "level; same species in another BEC zone; leading species alone),",
                               "for integrationSchemas::resolveCurves(fallbacks = )."))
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
  sim$curveFallbacks <- curveFallbacksFEMIC
  invisible(sim)
}
