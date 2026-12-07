# FEMIC analysis units for LandR stands.
#
# FEMIC (femic src/femic/pipeline/vri.py, tsa.py) puts a VRI stand in the analysis
# unit <BEC zone>_<leading species>[+<second species>] at site-index level L, M or H.
# Here the BEC zone and site index are the VRI's, per cell (R/femicSite.R); the
# species come from the stand's LandR cohorts at each classification, so a stand's
# unit follows succession and regeneration.

# Reads the module's species crosswalk (columns speciesCode = LandR code, vriCode =
# VRI species code, type = "conifer" or "broadleaf").
readSpeciesCrosswalk <- function(path) {
  cw <- data.table::fread(path, colClasses = "character")
  checkSpeciesCrosswalk(cw, path)
}

checkSpeciesCrosswalk <- function(cw, what = "species crosswalk") {
  cw <- data.table::as.data.table(cw)
  miss <- setdiff(c("speciesCode", "vriCode", "type"), names(cw))
  if (length(miss))
    stop("yieldCurves_FEMIC: ", what, " lacks column(s) ", paste(miss, collapse = ", "))
  cw <- cw[, list(speciesCode = as.character(speciesCode), vriCode = as.character(vriCode),
                  type = as.character(type))]
  if (anyNA(cw) || any(!nzchar(trimws(unlist(cw)))))
    stop("yieldCurves_FEMIC: ", what, " has NA or blank entries")
  if (anyDuplicated(cw$speciesCode))
    stop("yieldCurves_FEMIC: ", what, " lists a LandR species twice: ",
         paste(unique(cw$speciesCode[duplicated(cw$speciesCode)]), collapse = ", "))
  bad <- setdiff(cw$type, c("conifer", "broadleaf"))
  if (length(bad))
    stop("yieldCurves_FEMIC: ", what, " type must be \"conifer\" or \"broadleaf\", got ",
         paste(bad, collapse = ", "))
  cw
}

# Stops naming the LandR species of `speciesCode` that the crosswalk lacks.
checkCrosswalkCovers <- function(speciesCode, crosswalk) {
  sp <- sort(unique(as.character(speciesCode)))
  gap <- setdiff(sp, crosswalk$speciesCode)
  if (length(gap))
    stop("yieldCurves_FEMIC: LandR species not in the species crosswalk ",
         "(data/speciesCrosswalk.csv): ", paste(gap, collapse = ", "),
         ". Add each with its VRI species code and type (conifer or broadleaf).",
         call. = FALSE)
  invisible(TRUE)
}

# femicStratum(cohortData, crosswalk): the species part of each pixel group's FEMIC
# stratum. The cohorts' B is summed by VRI species (crosswalk); the leading species is
# the one with the largest summed B (ties: first VRI code in C-locale order). A stand
# is treed-mixed when neither conifers nor broadleaves hold 75 % or more of its B
# (BCLCS uses crown cover; biomass is the LandR analogue); its speciesCombo is then
# "<leading>+<second>" (second species by B), as FEMIC appends SPECIES_CD_2 for
# BCLCS_LEVEL_4 "TM" stands. Pixel groups with no B (sum 0) get NA.
# Returns data.table(pixelGroup, speciesCombo), one row per pixel group of cohortData.
femicStratum <- function(cohortData, crosswalk) {
  cd <- data.table::as.data.table(cohortData)
  miss <- setdiff(c("pixelGroup", "speciesCode", "B"), names(cd))
  if (length(miss))
    stop("yieldCurves_FEMIC: cohortData lacks column(s) ", paste(miss, collapse = ", "))
  cd <- cd[, list(pixelGroup = as.integer(pixelGroup),
                  speciesCode = as.character(speciesCode), B = as.numeric(B))]
  if (anyNA(cd$B)) stop("yieldCurves_FEMIC: NA in cohortData B")
  checkCrosswalkCovers(cd$speciesCode, crosswalk)
  cd[crosswalk, on = "speciesCode", `:=`(vriCode = i.vriCode, type = i.type)]
  sp <- cd[, list(B = sum(B)), by = list(pixelGroup, vriCode, type)]
  data.table::setorderv(sp, c("pixelGroup", "B", "vriCode"), c(1L, -1L, 1L))
  out <- sp[, {
    tot <- sum(B)
    if (!(tot > 0)) {
      list(speciesCombo = NA_character_)
    } else {
      con <- sum(B[type == "conifer"]) / tot
      mixed <- max(con, 1 - con) < 0.75 && length(vriCode) > 1L
      list(speciesCombo = if (mixed) paste0(vriCode[1L], "+", vriCode[2L]) else vriCode[1L])
    }
  }, by = pixelGroup]
  data.table::setorderv(out, "pixelGroup")
  out[]
}

# Site-index level of each value of `si` (one stratum's current pixels), as FEMIC's
# assign_si_levels_from_stratum_quantiles (femic tsa.py): the cut points are the 35th
# and 65th percentiles of the stratum's non-NA site indexes, by linear interpolation
# (stats::quantile type 7, the default of pandas' describe()/quantile()). The bands
# are applied in turn with inclusive bounds, later ones overwriting: L for x <= q35,
# M for q35 <= x <= q65, H for x >= q65; so a value exactly on a cut point takes the
# higher level, and a stratum whose values are all equal is H. Pixels with no site
# index (NA) are M; a stratum with no site index at all is M. Percentiles are over
# pixels (FEMIC's are over VRI stands, each stand counting once).
femicSiLevel <- function(si) {
  si <- as.numeric(si)
  lvl <- rep("M", length(si))
  ok <- !is.na(si)
  if (!any(ok)) return(lvl)
  q <- stats::quantile(si[ok], c(0.35, 0.65), type = 7, names = FALSE)
  x <- si[ok]
  l <- rep(NA_character_, length(x))
  l[x <= q[1L]] <- "L"
  l[x >= q[1L] & x <= q[2L]] <- "M"
  l[x >= q[2L]] <- "H"
  lvl[ok] <- l
  lvl
}

# makeFemicClassifier(site, crosswalk, unit): a standClassifier for
# standInventory_LandR (standClassifier(standInventory, cohortData, pixelGroupMap)).
# Each pixel with a leading species gets
#   stratum = "<BEC>_<speciesCombo>|<si level>", curveID = "<unit>|<BEC>_<speciesCombo>|<si level>",
# BEC and site index from `site` (femicSiteLayers()) at the pixel, speciesCombo from
# femicStratum() of its pixel group, si level by femicSiLevel() over the current
# pixels of each <BEC>_<speciesCombo> stratum. Pixels with no BEC zone (no VRI
# polygon) take site$becDefault (femicSiteLayers(): the most common BEC zone over the
# non-NA cells of pixelGroupMap; for a site list without it, over all cells with a
# zone; ties: first alphabetically), with a message giving their
# number (when it changes). Pixels without a leading species get NA.
#
# The function's environment is a new environment whose parent is the global
# environment, holding the site vectors, crosswalk, unit and copies of the helpers it
# calls (their environments reset to it), so it carries no module or simList
# environment.
makeFemicClassifier <- function(site, crosswalk, unit) {
  if (!is.list(site) || !all(c("bec", "siteIndex") %in% names(site)) ||
      length(site$bec) != length(site$siteIndex))
    stop("yieldCurves_FEMIC: site must be list(bec, siteIndex) of equal lengths (femicSiteLayers())")
  if (length(unit) != 1L || is.na(unit) || !nzchar(trimws(unit)))
    stop("yieldCurves_FEMIC: unit must be one FEMIC unit, e.g. \"40\"")
  crosswalk <- checkSpeciesCrosswalk(crosswalk)
  if (all(is.na(site$bec)))
    stop("yieldCurves_FEMIC: no cell of pixelGroupMap has a VRI BEC zone; ",
         "the FEMIC classifier needs them")
  env <- new.env(parent = globalenv())
  env$bec <- as.character(site$bec)
  env$siteIndex <- as.numeric(site$siteIndex)
  env$crosswalk <- crosswalk
  env$unit <- as.character(unit)
  # the zone for cells without one: site$becDefault (femicSiteLayers(): over the non-NA
  # cells of pixelGroupMap); for a site list without it, over all cells with a zone
  if (!is.null(site$becDefault)) {
    env$becDefault <- as.character(site$becDefault)[1L]
  } else {
    tab <- table(env$bec[!is.na(env$bec)])
    env$becDefault <- names(tab)[tab == max(tab)][1L]  # names are sorted: ties go to the first
  }
  if (is.na(env$becDefault))
    stop("yieldCurves_FEMIC: no non-NA cell of pixelGroupMap has a VRI BEC zone; ",
         "the FEMIC classifier needs them")
  env$becFilledReported <- NA_integer_
  for (h in c("femicStratum", "femicSiLevel", "checkCrosswalkCovers")) {
    fn <- get(h, mode = "function")
    environment(fn) <- env
    assign(h, fn, envir = env)
  }
  classifier <- function(standInventory, cohortData, pixelGroupMap) {
    if (terra::ncell(pixelGroupMap) != length(bec))
      stop("yieldCurves_FEMIC classifier: pixelGroupMap has ", terra::ncell(pixelGroupMap),
           " cells but the site layers have ", length(bec),
           "; they were made for another raster")
    inv <- data.table::copy(data.table::as.data.table(standInventory))
    px <- inv$pixelIndex
    has <- !is.na(inv$leadingSpecies)
    pg <- as.integer(terra::values(pixelGroupMap, mat = FALSE)[px])
    strat <- femicStratum(cohortData, crosswalk)
    combo <- strat$speciesCombo[match(pg, strat$pixelGroup)]
    combo[!has] <- NA_character_
    if (any(has & is.na(combo)))
      stop("yieldCurves_FEMIC classifier: ", sum(has & is.na(combo)), " pixel(s) have a ",
           "leading species in the inventory but no biomass in cohortData")
    b <- bec[px]
    fill <- has & is.na(b)
    if (any(fill)) {
      b[fill] <- becDefault
      if (!identical(becFilledReported, sum(fill))) {
        message("yieldCurves_FEMIC: ", sum(fill), " pixel(s) have no VRI BEC zone; ",
                "given the unit's most common zone in the VRI site layer (forest cells), ", becDefault)
        becFilledReported <<- sum(fill)
      }
    }
    s <- ifelse(has, paste0(b, "_", combo), NA_character_)
    lvl <- rep(NA_character_, length(s))
    si <- siteIndex[px]
    for (k in unique(s[has])) {
      i <- which(s == k)
      lvl[i] <- femicSiLevel(si[i])
    }
    # as.character: ifelse() on zero rows gives logical(0), and the keys must be character
    inv[, stratum := as.character(ifelse(has, paste0(s, "|", lvl), NA_character_))]
    inv[, curveID := as.character(ifelse(has, paste0(unit, "|", s, "|", lvl), NA_character_))]
    inv[]
  }
  environment(classifier) <- env
  classifier
}
