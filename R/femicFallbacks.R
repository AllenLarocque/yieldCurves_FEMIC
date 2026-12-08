# Fallback order for FEMIC curve IDs ("<unit>|<stratum_code>|<si_level>", where
# stratum_code is "<BEC zone>_<species>", species being one VRI code or two joined by
# "+", e.g. "BWBS_AT+SW"). This module's rule, zone first like FEMIC's own matching of
# strata outside its units (not FEMIC's lexical rule itself). Published by the module as
# sim$curveFallbacks (makeCurveFallbacksFEMIC()), for
# integrationSchemas::resolveCurves(fallbacks = ).

# Splits FEMIC curve IDs into unit, zone, species, lead (first species) and si;
# NULL for an ID that is not of that form.
parseFemicCurveID <- function(id) {
  p <- strsplit(id, "|", fixed = TRUE)[[1L]]
  if (length(p) != 3L || any(!nzchar(p))) return(NULL)
  us <- regexpr("_", p[2L], fixed = TRUE)
  if (us < 2L || us == nchar(p[2L])) return(NULL)
  species <- substring(p[2L], us + 1L)
  list(unit = p[1L], zone = substring(p[2L], 1L, us - 1L), species = species,
       lead = strsplit(species, "+", fixed = TRUE)[[1L]][1L], si = p[3L])
}

# Candidates for the curve of a stand whose curveID is missing, best first, with
# attribute "reason" (same length). Zone first (yield-curve slot spec, FEMIC decision 5,
# revised 2026-12-07):
#  1. same stratum at site-index level M, then L, then H (the ID's own level left out;
#     built from the ID, may be absent from `available`)          reason "site index";
#  2. mixed strata only: the leading species alone in the same zone (AT+SW -> AT),
#     (built from the ID)                                          reason "leading species";
#  3. same zone, a single-species stratum of the same genus as the leading species (first
#     letter of the VRI code: S for SB, SW, SX, SE), from `available` reason "genus";
#  4. same zone, a single-species stratum of the same species group (conifer or broadleaf,
#     the crosswalk's `type`) as the leading species, from `available`
#                                                                   reason "species group";
#  5. the species combination in another BEC zone of the unit, from `available`
#                                                                   reason "zone";
#  6. mixed strata only: the leading species alone in another zone of the unit, from
#     `available`                                                   reason "leading species, zone".
# Within each step: the ID's own site-index level first, then M, then the other level(s)
# (L before H); then, in steps 3 and 4, the species in the order of their first row in
# the crosswalk (rows sorted by LandR code: firs, larches, spruces, pines, ...; codes not
# in it after, alphabetically); in steps 5 and 6, zones alphabetically; last, by ID.
# Steps 3 and 4 skip the leading species itself (steps 1 and 2 have it); step 4 needs the
# leading species in `crosswalk` and is skipped otherwise (and when crosswalk is NULL).
# Only IDs of the same unit are candidates. resolveCurves() takes the first candidate
# present in `available`, and with none the generic curve. An ID that is not of the FEMIC
# form has no candidates.
#   crosswalk  NULL or the species crosswalk (readSpeciesCrosswalk(): speciesCode, vriCode,
#              type); the module passes its own (makeCurveFallbacksFEMIC())
curveFallbacksFEMIC <- function(curveID, available, crosswalk = NULL) {
  stopifnot(length(curveID) == 1L, !is.na(curveID))
  none <- structure(character(), reason = character())
  p <- parseFemicCurveID(curveID)
  if (is.null(p)) return(none)
  available <- unique(as.character(available[!is.na(available)]))
  ap <- lapply(available, parseFemicCurveID)
  ok <- !vapply(ap, is.null, logical(1L))
  available <- available[ok]
  ap <- ap[ok]
  field <- function(nm) vapply(ap, `[[`, character(1L), nm)
  aUnit <- field("unit"); aZone <- field("zone"); aSp <- field("species"); aSi <- field("si")
  if (!length(available)) aUnit <- aZone <- aSp <- aSi <- character()

  levels <- unique(c(p$si, "M", "L", "H"))
  spOrder <- if (is.null(crosswalk)) character() else unique(as.character(crosswalk$vriCode))
  spType <- if (is.null(crosswalk)) character() else
    stats::setNames(as.character(crosswalk$type), as.character(crosswalk$vriCode))
  rank <- function(x, ref) {
    r <- match(x, ref)
    r[is.na(r)] <- length(ref) + 1L
    r
  }
  ordered <- function(i, bySpecies = FALSE) {
    i <- i[order(rank(aSi[i], levels), if (bySpecies) rank(aSp[i], spOrder) else integer(length(i)),
                 if (bySpecies) aSp[i] else character(length(i)), aZone[i], available[i])]
    available[i]
  }
  sameUnit <- aUnit == p$unit
  pure <- !grepl("+", aSp, fixed = TRUE)
  id <- function(sp, si) paste(p$unit, paste0(p$zone, "_", sp), si, sep = "|")

  c1 <- id(p$species, setdiff(c("M", "L", "H"), p$si))
  mixed <- p$lead != p$species
  c2 <- if (mixed) id(p$lead, levels) else character()
  inZone <- sameUnit & aZone == p$zone & pure & aSp != p$lead
  c3 <- ordered(which(inZone & substr(aSp, 1L, 1L) == substr(p$lead, 1L, 1L)), bySpecies = TRUE)
  c4 <- character()
  leadType <- unname(spType[p$lead])
  if (length(leadType) && !is.na(leadType)) {
    aType <- unname(spType[aSp])
    c4 <- ordered(which(inZone & !is.na(aType) & aType == leadType), bySpecies = TRUE)
  }
  c5 <- ordered(which(sameUnit & aSp == p$species & aZone != p$zone))
  c6 <- if (mixed) ordered(which(sameUnit & aSp == p$lead & aZone != p$zone)) else character()
  out <- c(c1, c2, c3, c4, c5, c6)
  reason <- c(rep("site index", length(c1)), rep("leading species", length(c2)),
              rep("genus", length(c3)), rep("species group", length(c4)),
              rep("zone", length(c5)), rep("leading species, zone", length(c6)))
  keep <- !duplicated(out) & out != curveID
  structure(out[keep], reason = reason[keep])
}

# makeCurveFallbacksFEMIC(crosswalk): the function(curveID, available) the module publishes
# as sim$curveFallbacks: curveFallbacksFEMIC() with the module's species crosswalk (its
# vriCode and type). The crosswalk and a copy of curveFallbacksFEMIC() (whose environment
# is a new environment, parent the global environment, holding only a copy of
# parseFemicCurveID()) are written into the function's body, and the function's
# environment is the global environment: it carries no module or simList environment, and
# SpaDES' memory-leak check (an environment much larger than the function) does not apply.
makeCurveFallbacksFEMIC <- function(crosswalk) {
  cw <- checkSpeciesCrosswalk(crosswalk)
  cw <- list(vriCode = cw$vriCode, type = cw$type)
  env <- new.env(parent = globalenv())
  parse <- parseFemicCurveID
  environment(parse) <- env
  assign("parseFemicCurveID", parse, envir = env)
  impl <- curveFallbacksFEMIC
  environment(impl) <- env
  fallbacks <- eval(bquote(function(curveID, available) .(impl)(curveID, available, crosswalk = .(cw))))
  environment(fallbacks) <- globalenv()
  attr(fallbacks, "srcref") <- NULL
  fallbacks
}

# femicUnproducibleAUs(bundle, crosswalk): the bundle's (readFemicBundle()) AUs whose stratum_code holds a
# species code that no LandR species maps to in the crosswalk, so the classifier can
# never give a stand that stratum exactly. data.table(au_id, stratum_code, si_level,
# codes) (codes: the missing codes, "+"-joined); zero rows when all can be produced.
femicUnproducibleAUs <- function(bundle, crosswalk) {
  au <- data.table::as.data.table(bundle$au)
  sp <- sub("^[^_]*_", "", as.character(au$stratum_code))
  codes <- strsplit(sp, "+", fixed = TRUE)
  miss <- vapply(codes, function(x) paste(setdiff(x, crosswalk$vriCode), collapse = "+"), character(1L))
  bad <- nzchar(miss)
  data.table::data.table(au_id = au$au_id[bad], stratum_code = as.character(au$stratum_code[bad]),
                         si_level = as.character(au$si_level[bad]), codes = miss[bad])
}
