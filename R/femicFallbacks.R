# Fallback order for FEMIC curve IDs ("<unit>|<stratum_code>|<si_level>", where
# stratum_code is "<BEC zone>_<species>", species being one VRI code or two joined by
# "+", e.g. "BWBS_AT+SW"). Published by the module as sim$curveFallbacks, for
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
# attribute "reason" (same length). The order (yield-curve slot spec, FEMIC decision 5):
#  1. same stratum at site-index level M, then L, then H (the ID's own level left out;
#     built from the ID, may be absent from `available`)      reason "site index";
#  2. same species combination in another BEC zone of the unit, from `available`
#     (own level first, then M, L, H; zones sorted)           reason "zone";
#  3. for a mixed stratum, the leading species alone (AT+SW -> AT) in the same zone,
#     own level first, then M, L, H (built from the ID)       reason "leading species";
#  4. then the leading species alone in another zone of the unit, from `available`,
#     ordered as in 2                                         reason "leading species, zone".
# Only IDs of the same unit are candidates. resolveCurves() takes the first candidate
# present in `available`, and with none the generic curve. An ID that is not of the
# FEMIC form has no candidates.
curveFallbacksFEMIC <- function(curveID, available) {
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
  # available IDs of this unit with species `sp` in a zone other than the ID's,
  # ordered by level (own, M, L, H, others), then zone, then ID
  otherZones <- function(sp) {
    i <- which(aUnit == p$unit & aSp == sp & aZone != p$zone)
    rk <- match(aSi[i], levels)
    rk[is.na(rk)] <- length(levels) + 1L
    i <- i[order(rk, aZone[i], available[i])]
    available[i]
  }
  id <- function(sp, si) paste(p$unit, paste0(p$zone, "_", sp), si, sep = "|")

  c1 <- id(p$species, setdiff(c("M", "L", "H"), p$si))
  c2 <- otherZones(p$species)
  c3 <- c4 <- character()
  if (p$lead != p$species) {
    c3 <- id(p$lead, levels)
    c4 <- otherZones(p$lead)
  }
  out <- c(c1, c2, c3, c4)
  reason <- c(rep("site index", length(c1)), rep("zone", length(c2)),
              rep("leading species", length(c3)), rep("leading species, zone", length(c4)))
  keep <- !duplicated(out) & out != curveID
  structure(out[keep], reason = reason[keep])
}
