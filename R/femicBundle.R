# FEMIC model-input bundle -> yieldCurves.
#
# A FEMIC instance repository (UBC-FRESH/femic-tsa<NN>-instance) commits, for one
# management unit, three tables under data/model_input_bundle/: au_table.csv (one row
# per analysis unit: stratum_code, si_level and its curve IDs), curve_table.csv (curve
# ID and type) and curve_points_table.csv (curve_id, x = age, y = net merchantable
# volume, m3/ha). The functions here locate a unit's bundle, read it, and turn it
# into the shared yieldCurves table of integrationSchemas.

# The bundle's files, named by the element of the bundle list each one fills.
femicBundleFiles <- function() {
  c(au = "au_table.csv", curves = "curve_table.csv", points = "curve_points_table.csv")
}

# Reads the module's table of FEMIC units (columns unit, repo, commit), all character.
readFemicUnits <- function(path) {
  u <- data.table::fread(path, colClasses = "character")
  miss <- setdiff(c("unit", "repo", "commit"), names(u))
  if (length(miss)) stop("FEMIC units table ", path, " lacks column(s): ", paste(miss, collapse = ", "))
  if (anyDuplicated(u$unit)) stop("FEMIC units table ", path, " lists a unit twice")
  u
}

# The row of `units` for `unit`, as a list(unit, repo, commit); stops listing the
# known units when `unit` is not among them.
femicUnitInfo <- function(unit, units) {
  if (length(unit) != 1L || is.na(unit) || !nzchar(trimws(unit)) ||
      !as.character(unit) %in% units$unit) {
    stop("femicUnit must be one of the FEMIC units with a pinned bundle (",
         paste(sort(units$unit), collapse = ", "), "); got ",
         if (length(unit) == 1L) format(unit) else paste0("length ", length(unit)),
         call. = FALSE)
  }
  r <- units[units$unit == as.character(unit)]
  list(unit = r$unit, repo = r$repo, commit = r$commit)
}

# The raw.githubusercontent.com URL of each bundle file at the unit's pinned commit,
# named as femicBundleFiles().
femicBundleUrls <- function(info) {
  f <- femicBundleFiles()
  stats::setNames(sprintf("https://raw.githubusercontent.com/UBC-FRESH/%s/%s/data/model_input_bundle/%s",
                          info$repo, info$commit, f), names(f))
}

# The `source` value of the unit's curves: "FEMIC <repo>@<first 7 of commit>".
femicSource <- function(info) paste0("FEMIC ", info$repo, "@", substr(info$commit, 1L, 7L))

# Reads the three bundle tables from directory `dir` (offline; the module fetches
# them with prepInputs()). Returns list(au, curves, points) of data.tables, normalised
# by normaliseFemicBundle().
readFemicBundle <- function(dir) {
  f <- femicBundleFiles()
  paths <- file.path(dir, f)
  if (!all(file.exists(paths)))
    stop("FEMIC bundle file(s) missing in ", dir, ": ", paste(f[!file.exists(paths)], collapse = ", "))
  normaliseFemicBundle(lapply(stats::setNames(paths, names(f)), data.table::fread))
}

# Normalises a bundle read by data.table::fread(): drops pandas' unnamed row-index
# column, checks the columns used here, and turns curve and AU IDs into character
# (fread reads the long curve IDs of some tables as integer64).
normaliseFemicBundle <- function(bundle) {
  need <- list(au = c("au_id", "stratum_code", "si_level", "unmanaged_curve_id", "managed_curve_id"),
               curves = c("curve_id"),
               points = c("curve_id", "x", "y"))
  miss <- setdiff(names(need), names(bundle))
  if (length(miss)) stop("FEMIC bundle lacks table(s): ", paste(miss, collapse = ", "))
  out <- lapply(stats::setNames(names(need), names(need)), function(nm) {
    d <- data.table::copy(data.table::as.data.table(bundle[[nm]]))
    idx <- names(d) %in% c("V1", "")
    if (any(idx)) d <- d[, !idx, with = FALSE]
    lack <- setdiff(need[[nm]], names(d))
    if (length(lack)) stop("FEMIC ", femicBundleFiles()[[nm]], " lacks column(s): ",
                           paste(lack, collapse = ", "))
    for (col in intersect(names(d), c("au_id", "curve_id", "unmanaged_curve_id",
                                      "managed_curve_id", "untreated_curve_id",
                                      "treated_curve_id")))
      data.table::set(d, j = col, value = idToCharacter(d[[col]]))
    d
  })
  out
}

# IDs as character without scientific notation; NA and "" stay NA.
idToCharacter <- function(x) {
  if (inherits(x, "integer64")) {
    if (!requireNamespace("bit64", quietly = TRUE)) stop("bit64 is needed to read FEMIC curve IDs")
    out <- as.character(x)
  } else if (is.double(x)) {
    if (any(!is.na(x) & x != round(x))) stop("FEMIC IDs must be whole numbers")
    out <- ifelse(is.na(x), NA_character_, formatC(x, format = "f", digits = 0))
  } else {
    out <- trimws(as.character(x))
  }
  out[!is.na(out) & !nzchar(out)] <- NA_character_
  out
}

# Builds the yieldCurves table of one FEMIC unit.
#
# bundle: list(au, curves, points), as from readFemicBundle() or normaliseFemicBundle().
# unit: the unit name used as the first part of curveID (e.g. "40"); it must match
#   au_table's tsa column when that column is present.
# curveSet: "unmanaged" uses each AU's unmanaged_curve_id (VDYP7 natural stands);
#   "managed" uses managed_curve_id, and an AU whose managed curve has no points
#   keeps its unmanaged curve, with a message naming it.
# source: the `source` column value (see femicSource()).
#
# curveID is "<unit>|<stratum_code>|<si_level>"; age is FEMIC's x as integer; volume is
# y. FEMIC's points are kept as they are (no interpolation); where a curve has no
# point at age 0, a row with age 0 and volume 0 is added. Rows are ordered by au_id,
# then age. The result passes integrationSchemas::validateYieldCurves(). The AUs whose
# managed curve was missing are in attribute "managedMissing" (character au_id).
femicYieldCurves <- function(bundle, unit, curveSet = c("unmanaged", "managed"), source) {
  curveSet <- match.arg(curveSet)
  if (length(unit) != 1L || is.na(unit) || !nzchar(trimws(unit))) stop("unit must be one non-empty string")
  unit <- as.character(unit)
  if (length(source) != 1L || is.na(source) || !nzchar(source)) stop("source must be one non-empty string")
  bundle <- normaliseFemicBundle(bundle)
  au <- bundle$au
  pts <- bundle$points

  if ("tsa" %in% names(au)) {
    tsa <- unique(as.character(au$tsa))
    num <- suppressWarnings(as.numeric(c(tsa, unit)))
    same <- if (!anyNA(num)) all(num[seq_along(tsa)] == num[length(num)]) else all(tsa == unit)
    if (!same) stop("FEMIC au_table is for tsa ", paste(tsa, collapse = ", "), ", not unit ", unit)
  }
  if (anyNA(au$stratum_code) || anyNA(au$si_level) || anyNA(au$unmanaged_curve_id))
    stop("FEMIC au_table has NA stratum_code, si_level or unmanaged_curve_id")
  au[, curveID := paste(unit, stratum_code, si_level, sep = "|")]
  if (anyDuplicated(au$curveID))
    stop("FEMIC au_table has several AUs for curveID(s): ",
         paste(unique(au$curveID[duplicated(au$curveID)]), collapse = ", "))

  have <- unique(pts$curve_id)
  au[, femicCurve := unmanaged_curve_id]
  managedMissing <- character()
  if (curveSet == "managed") {
    noManaged <- is.na(au$managed_curve_id) | !au$managed_curve_id %in% have
    if (any(noManaged)) {
      managedMissing <- au$au_id[noManaged]
      message("yieldCurves_FEMIC: no points for the managed curve of AU(s) ",
              paste0(au$au_id[noManaged], " (", au$curveID[noManaged], ", curve ",
                     au$managed_curve_id[noManaged], ")", collapse = ", "),
              "; they keep their unmanaged curve")
    }
    au[!noManaged, femicCurve := managed_curve_id]
    noTipsy <- !noManaged & au$managed_curve_id == au$unmanaged_curve_id
    if (any(noTipsy))
      message("yieldCurves_FEMIC: curveSet = \"managed\": ", sum(noTipsy), " AU(s) have no TIPSY ",
              "curve in FEMIC (managed_curve_id = unmanaged_curve_id) and keep their VDYP7 curve: ",
              paste0(au$au_id[noTipsy], " (", au$curveID[noTipsy], ")", collapse = ", "))
  }
  # the curves used must have points (an unmanaged curve only where it is used)
  noPoints <- !au$femicCurve %in% have
  if (any(noPoints))
    stop("FEMIC curve_points_table has no points for the unmanaged curve of AU(s) ",
         paste0(au$au_id[noPoints], " (curve ", au$femicCurve[noPoints], ")", collapse = ", "))

  if (anyNA(pts$x) || anyNA(pts$y)) stop("FEMIC curve_points_table has NA x or y")
  if (any(abs(pts$x - round(pts$x)) > 1e-9))
    stop("FEMIC curve_points_table has ages (x) that are not whole years in curve(s): ",
         paste(utils::head(unique(pts$curve_id[abs(pts$x - round(pts$x)) > 1e-9]), 5L), collapse = ", "))
  sel <- pts[curve_id %in% au$femicCurve, list(curve_id, age = as.integer(round(x)), volume = as.numeric(y))]
  sel <- au[, list(au_id, curveID, curve_id = femicCurve)][sel, on = "curve_id", allow.cartesian = TRUE]
  noZero <- sel[, list(zero = any(age == 0L)), by = c("au_id", "curveID", "curve_id")][zero == FALSE]
  if (nrow(noZero))
    sel <- data.table::rbindlist(list(sel, noZero[, list(au_id, curveID, curve_id, age = 0L, volume = 0)]),
                                 use.names = TRUE)
  # au_id order: numerically where every au_id is a number, else as text
  auNum <- suppressWarnings(as.numeric(sel$au_id))
  ord <- if (!anyNA(auNum)) order(auNum, sel$age) else order(sel$au_id, sel$age)
  sel <- sel[ord]

  out <- data.table::data.table(
    curveID = sel$curveID,
    age = sel$age,
    volume = sel$volume,
    biomass = NA_real_,
    source = source,
    volumeTotal = NA_real_,
    native = "volume",
    conversion = "none (VDYP7/TIPSY via FEMIC)",
    utilisation = "12.5/10/30",
    volumeBasis = "net"
  )
  integrationSchemas::validateYieldCurves(out)
  data.table::setattr(out, "managedMissing", managedMissing)
  out
}

# The prepInputs() arguments of each bundle file of a unit, named as femicBundleFiles():
# list(url, targetFile, destinationPath). The stored file name and folder include the
# instance repository and the full commit, so a different pin (a bumped commit, another
# unit) never reads another pin's file, also through reproducible's shared input folder,
# which keeps files by name.
femicPrepArgs <- function(info, inputPath) {
  urls <- femicBundleUrls(info)
  f <- femicBundleFiles()
  dest <- file.path(inputPath, "yieldCurves_FEMIC", info$repo, info$commit)
  lapply(stats::setNames(names(f), names(f)), function(nm) {
    list(url = urls[[nm]], targetFile = paste(info$repo, info$commit, f[[nm]], sep = "_"),
         destinationPath = dest)
  })
}

# The last failed download's message, re-raised by prepFemicBundle() (see femicDownload()).
femicState <- new.env(parent = emptyenv())

# The URL prepInputs() downloads `url` from: the `reproducible.urlRemap` mirror when one
# is configured for it, else `url` itself. prepInputs() resolves the mirror in its own
# frame and does not hand it to a dlFun, so the same (internal) resolver is called here;
# without it (another reproducible version) the original URL is used.
femicResolveUrl <- function(url) {
  remap <- get0(".remapUrlEarly", envir = asNamespace("reproducible"), inherits = FALSE)
  if (is.null(remap)) return(url)
  out <- tryCatch(remap(url, verbose = 0), error = function(e) url)
  if (is.character(out) && length(out) == 1L && !is.na(out) && nzchar(out)) out else url
}

# Downloads `url` (or its configured mirror, femicResolveUrl()) to `destFile`, through a
# unique temporary file in the same folder (a failed or concurrent download leaves no
# partial destFile), and returns the file read with data.table::fread(). The dlFun of
# prepFemicBundle(): reproducible's generic download names the file after the URL, which is
# the same for every pin. A failed download stops naming the URL and the error of
# download.file(), and also gives that as a message, because reproducible re-tries a failed
# dlFun in other frames and may report a later, unrelated error.
femicDownload <- function(url, destFile) {
  src <- femicResolveUrl(url)
  tmp <- tempfile(paste0(basename(destFile), "."), tmpdir = dirname(destFile), fileext = ".part")
  on.exit(unlink(tmp), add = TRUE)
  why <- character()
  status <- withCallingHandlers(
    tryCatch(utils::download.file(src, tmp, mode = "wb", quiet = TRUE),
             error = function(e) { why <<- c(why, conditionMessage(e)); -1L }),
    warning = function(w) { why <<- c(why, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (!identical(as.integer(status), 0L) || !file.exists(tmp)) {
    msg <- paste0("yieldCurves_FEMIC: download of ", src,
                  if (!identical(src, url)) paste0(" (mirror of ", url, ")"),
                  " failed: ", if (length(why)) paste(unique(why), collapse = "; ")
                  else paste("download.file() status", status))
    message(msg)
    assign("lastDownloadError", msg, envir = femicState)
    stop(msg, call. = FALSE)
  }
  if (!file.rename(tmp, destFile)) stop("yieldCurves_FEMIC: cannot write ", destFile, call. = FALSE)
  data.table::fread(destFile)
}

# Fetches a unit's bundle with prepInputs(), one call per file (arguments from
# femicPrepArgs()), under inputPath, and returns it normalised (as readFemicBundle()).
prepFemicBundle <- function(info, inputPath) {
  args <- femicPrepArgs(info, inputPath)
  normaliseFemicBundle(lapply(args, function(a) {
    fileUrl <- a$url  # read by the quoted dlFun, evaluated with this frame as parent
    femicState$lastDownloadError <- NULL
    tryCatch(
      reproducible::prepInputs(url = fileUrl, targetFile = a$targetFile,
                               fun = data.table::fread, destinationPath = a$destinationPath,
                               dlFun = quote(femicDownload(fileUrl, file.path(destinationPath, targetFile)))),
      error = function(e) {
        # reproducible re-tries a failed dlFun in other frames, and its final error can be
        # unrelated; report the download's own error instead
        real <- femicState$lastDownloadError
        stop(if (is.null(real)) conditionMessage(e) else real, call. = FALSE)
      })
  }))
}
