# Static site attributes from BC's Vegetation Resources Inventory (VRI).
#
# FEMIC assigns a stand to an analysis unit by its VRI BEC zone, leading species
# and site index. Here the BEC zone (BEC_ZONE_CODE) and site index (SITE_INDEX)
# come once, at init, from the VRI rank-1 layer
# WHSE_FOREST_VEGETATION.VEG_COMP_LYR_R1_POLY (BC WFS, through bcdata), rasterised
# to the cells of pixelGroupMap. The species come from LandR's cohorts at each
# classification (R/femicClassifier.R).

femicVRILayer <- function() "WHSE_FOREST_VEGETATION.VEG_COMP_LYR_R1_POLY"

# The raster's extent as a polygon in BC Albers (EPSG:3005), for the WFS query. The
# extent's edges are densified (200 vertices per side) before projecting, so that the
# projected polygon follows the curved edges of the extent instead of cutting across
# them between the four corners (which would leave edge cells outside the query).
femicAOI <- function(rasterToMatch) {
  e <- terra::ext(rasterToMatch)
  interval <- min(e$xmax - e$xmin, e$ymax - e$ymin) / 200
  p <- terra::as.polygons(e, crs = terra::crs(rasterToMatch))
  p <- terra::densify(p, interval = interval, equalize = TRUE, flat = TRUE)
  terra::project(p, "EPSG:3005")
}

# Fetches the VRI polygons intersecting the extent of `rasterToMatch` (one tile, see
# femicFetchTiles()) from the BC WFS, with the two columns used (BEC_ZONE_CODE,
# SITE_INDEX; the WFS always adds id and FEATURE_ID), as a SpatVector in BC Albers
# (EPSG:3005). As timberSupply::bcLayer() does, with bcdata::select() so only those
# columns are downloaded. A tile with no polygon gives an empty SpatVector. Network
# access: not called by the tests.
femicFetchVRI <- function(rasterToMatch) {
  for (p in c("bcdata", "sf"))
    if (!requireNamespace(p, quietly = TRUE))
      stop("yieldCurves_FEMIC: package ", p, " is needed to read the VRI from the BC WFS")
  aoi <- sf::st_as_sf(femicAOI(rasterToMatch))
  q <- bcdata::bcdc_query_geodata(femicVRILayer())
  q <- bcdata::filter(q, bcdata::INTERSECTS(aoi))
  q <- bcdata::select(q, BEC_ZONE_CODE, SITE_INDEX)
  v <- bcdata::collect(q)
  if (nrow(v) == 0L) return(suppressWarnings(terra::vect(sf::st_sf(BEC_ZONE_CODE = character(0),
                                                  SITE_INDEX = numeric(0),
                                                  geometry = sf::st_sfc(crs = 3005)))))
  terra::vect(v)
}

# Rasterises VRI polygons to the cells of `rasterToMatch`, each cell taking the polygon
# with the largest overlap: the polygons are rasterised (by sub-cell centre) on a grid
# `fact` times finer in each direction (default 5: 25 sub-cells per cell,
# terra::disagg), and each cell takes the polygon covering most of its sub-cells
# (terra::aggregate, fun = "modal", on the polygon's row number; sub-cells in no polygon
# are left out, so a cell partly covered takes the polygon covering it; ties go to the
# polygon listed first, in femicCanonicalVRI() order). Both attributes come from that one polygon: BEC_ZONE_CODE and
# its SITE_INDEX (not a modal value of each), so a cell's BEC zone and site index
# always belong together. Cells with no polygon on any sub-cell get NA. Blank BEC codes
# are NA; SITE_INDEX <= 0 is NA (no site index).
# Returns list(bec = character, siteIndex = numeric), one element per cell.
femicRasteriseSite <- function(v, rasterToMatch, fact = 5L) {
  if (!inherits(v, "SpatVector")) v <- terra::vect(v)
  miss <- setdiff(c("BEC_ZONE_CODE", "SITE_INDEX"), names(v))
  if (length(miss))
    stop("yieldCurves_FEMIC: VRI polygons lack column(s) ", paste(miss, collapse = ", "))
  tmpl <- terra::rast(rasterToMatch)  # geometry only
  n <- terra::ncell(tmpl)
  if (nrow(v) == 0L)
    return(list(bec = rep(NA_character_, n), siteIndex = rep(NA_real_, n)))
  if (!terra::same.crs(v, tmpl)) v <- terra::project(v, terra::crs(tmpl))
  v <- femicCanonicalVRI(v)  # ties go to the first polygon: same order however fetched
  v$femicRow <- seq_len(nrow(v))
  fine <- terra::disagg(tmpl, fact = fact)
  rowFine <- terra::rasterize(v, fine, field = "femicRow", touches = FALSE)
  rowCell <- terra::aggregate(rowFine, fact = fact, fun = "modal", na.rm = TRUE)
  idx <- as.integer(terra::values(rowCell, mat = FALSE))
  if (length(idx) != n) stop("yieldCurves_FEMIC: site rasterisation changed the cell count")
  bec <- trimws(as.character(v$BEC_ZONE_CODE))
  bec[!is.na(bec) & !nzchar(bec)] <- NA_character_
  si <- suppressWarnings(as.numeric(v$SITE_INDEX))
  si[!is.na(si) & si <= 0] <- NA_real_
  list(bec = bec[idx], siteIndex = si[idx])
}

# ---- Tiled WFS fetch -------------------------------------------------------------
#
# The VRI over a whole management unit is hundreds of thousands of polygons (TSA 40:
# 758,018 records, 76 WFS pages); one failed page used to lose the whole download. So
# the area is fetched in tiles: each tile is retried, and saved to disk when done, so a
# rerun fetches only the tiles still missing.

# Tiles of the raster geometry `r` that hold at least one cell where `needed` is TRUE:
# a regular grid aligned to the raster's cells, each tile `tileSize` (in the raster's
# CRS units, metres for a projected raster) rounded to whole cells, clipped to the
# raster's extent. Returns a matrix with one row per tile (xmin, xmax, ymin, ymax),
# ordered by row of tiles from the north-west.
femicVRITiles <- function(r, needed, tileSize = 50000) {
  if (length(tileSize) != 1L || is.na(tileSize) || tileSize <= 0)
    stop("yieldCurves_FEMIC: vriTileSize must be a positive number, got ", format(tileSize))
  k <- max(1L, as.integer(round(tileSize / max(terra::res(r)))))
  m <- terra::rast(r)
  terra::values(m) <- as.integer(needed)
  agg <- if (k > 1L) terra::aggregate(m, fact = k, fun = "max", na.rm = TRUE) else m
  keep <- which(terra::values(agg, mat = FALSE) %in% 1L)
  e <- terra::ext(r)
  out <- t(vapply(keep, function(i) {
    te <- as.vector(terra::ext(agg, cells = i))
    c(xmin = max(te[["xmin"]], e$xmin), xmax = min(te[["xmax"]], e$xmax),
      ymin = max(te[["ymin"]], e$ymin), ymax = min(te[["ymax"]], e$ymax))
  }, numeric(4)))
  if (!length(keep)) out <- matrix(numeric(0), ncol = 4,
                                   dimnames = list(NULL, c("xmin", "xmax", "ymin", "ymax")))
  out
}

# The file a tile's VRI polygons are saved in: keyed by the layer, the columns, the
# tile bounds and the CRS.
femicTileFile <- function(tileDir, bounds, crs) {
  # format() under the default scipen, so the name does not depend on session options
  # (and stays the name used by version 0.2.1)
  op <- options(scipen = 0)
  on.exit(options(op))
  key <- paste(femicVRILayer(), "BEC_ZONE_CODE,SITE_INDEX",
               paste(format(bounds, digits = 15), collapse = ","), crs, sep = "|")
  file.path(tileDir, paste0("vri_", digest::digest(key, algo = "xxhash64", serialize = FALSE),
                            ".rds"))
}

# Stops unless `v` is a tile of VRI polygons: a SpatVector, and, when it has features,
# polygons with columns BEC_ZONE_CODE and SITE_INDEX. (An empty tile may have lost its
# columns in terra::wrap().)
femicCheckTile <- function(v) {
  if (!inherits(v, "SpatVector")) stop("not a SpatVector")
  if (nrow(v) == 0L) return(invisible(TRUE))
  miss <- setdiff(c("BEC_ZONE_CODE", "SITE_INDEX"), names(v))
  if (length(miss)) stop("VRI tile lacks column(s) ", paste(miss, collapse = ", "))
  if (terra::geomtype(v) != "polygons") stop("VRI tile is not polygons")
  invisible(TRUE)
}

# VRI polygons in a canonical form that does not depend on how they were fetched (one
# query or tiles, in whatever order the WFS answered): each feature kept once, then
# ordered. A feature's key is its FEATURE_ID (compared as a number, exactly); without
# one, its WFS id; without either, its geometry (WKT) and attributes. Order: by
# FEATURE_ID, then id, then that geometry key. femicRasteriseSite() gives tie cells to
# the polygon listed first, so this order also makes ties independent of the tiling.
femicCanonicalVRI <- function(v) {
  n <- nrow(v)
  if (n == 0L) return(v)
  fid <- if ("FEATURE_ID" %in% names(v)) as.numeric(v$FEATURE_ID) else rep(NA_real_, n)
  wid <- if ("id" %in% names(v)) as.character(v$id) else rep(NA_character_, n)
  wid[!is.na(wid) & !nzchar(wid)] <- NA_character_
  gk <- rep(NA_character_, n)
  needG <- is.na(fid) & is.na(wid)
  if (any(needG))
    gk[needG] <- paste(terra::geom(v[which(needG)], wkt = TRUE), v$BEC_ZONE_CODE[needG],
                       v$SITE_INDEX[needG])
  dup <- logical(n)
  i1 <- !is.na(fid)
  dup[i1] <- duplicated(fid[i1])
  i2 <- !i1 & !is.na(wid)
  dup[i2] <- duplicated(wid[i2])
  dup[needG] <- duplicated(gk[needG])
  keep <- which(!dup)
  keep <- keep[order(fid[keep], wid[keep], gk[keep], method = "radix", na.last = TRUE)]
  v[keep]
}

# Fetches the VRI polygons of each tile with `fetch` (called with a values-less raster
# of the tile's extent), reusing tiles already saved in `tileDir` and saving each new
# one there (atomically, through a temporary file). A failed fetch is tried again,
# `retries` attempts in all, waiting `wait`, 2 * `wait`, ... seconds in between; a tile
# that still fails stops, naming the tile and the number of tiles not yet fetched
# (a rerun resumes from the saved tiles). Progress goes to message(). Returns the
# tiles' polygons combined, with polygons that span tiles kept once (by FEATURE_ID,
# else the WFS id, else geometry and attributes), as a SpatVector.
femicFetchTiles <- function(r, tiles, fetch, tileDir, retries = 3L, wait = 30) {
  dir.create(tileDir, recursive = TRUE, showWarnings = FALSE)
  crs <- terra::crs(r)
  n <- nrow(tiles)
  parts <- vector("list", n)
  nRec <- 0
  nSaved <- 0L
  for (i in seq_len(n)) {
    b <- tiles[i, ]
    f <- femicTileFile(tileDir, b, crs)
    label <- sprintf("VRI tile %d/%d (x %s-%s, y %s-%s)", i, n, format(b[["xmin"]]),
                     format(b[["xmax"]]), format(b[["ymin"]]), format(b[["ymax"]]))
    v <- NULL
    if (file.exists(f) && !dir.exists(f)) {
      v <- tryCatch({
        x <- terra::unwrap(readRDS(f))
        femicCheckTile(x)
        x
      }, error = function(e) {
        message("yieldCurves_FEMIC: ", label, ": the saved file ", f, " could not be read (",
                conditionMessage(e), "); deleting it and fetching the tile again")
        unlink(f)
        NULL
      })
      if (!is.null(v)) {
        how <- "from disk"
        nSaved <- nSaved + 1L
      }
    }
    if (is.null(v)) {
      tr <- terra::rast(extent = terra::ext(b[["xmin"]], b[["xmax"]], b[["ymin"]], b[["ymax"]]),
                        resolution = terra::res(r), crs = crs)
      err <- NULL
      for (k in seq_len(retries)) {
        # a result without the VRI columns counts as a failed attempt
        v <- tryCatch({
          x <- fetch(tr)
          if (!inherits(x, "SpatVector")) x <- terra::vect(x)
          femicCheckTile(x)
          x
        }, error = function(e) { err <<- e; NULL })
        if (!is.null(v)) break
        if (k < retries) {
          message("yieldCurves_FEMIC: ", label, " failed (attempt ", k, " of ", retries, ": ",
                  conditionMessage(err), "); retrying in ", wait * 2^(k - 1), " s")
          Sys.sleep(wait * 2^(k - 1))
        }
      }
      if (is.null(v))
        stop("yieldCurves_FEMIC: ", label, " failed after ", retries, " attempts: ",
             conditionMessage(err), ". ", n - i + 1L, " of ", n, " tiles remain to fetch; ",
             nSaved, " are saved in ", tileDir, ", and a rerun fetches only the missing ones.",
             call. = FALSE)
      keepCols <- intersect(c("FEATURE_ID", "id", "BEC_ZONE_CODE", "SITE_INDEX"), names(v))
      v <- v[, keepCols]
      tmp <- tempfile("tile_", tmpdir = tileDir, fileext = ".rds")
      saved <- tryCatch({
        saveRDS(terra::wrap(v), tmp)
        if (!file.rename(tmp, f)) stop("file.rename() to ", f, " failed")
        TRUE
      }, error = function(e) {
        unlink(tmp)
        message("yieldCurves_FEMIC: ", label, " could not be saved (", conditionMessage(e),
                "); it is used in this run, but a rerun will fetch it again")
        FALSE
      }, warning = function(w) {
        unlink(tmp)
        message("yieldCurves_FEMIC: ", label, " could not be saved (", conditionMessage(w),
                "); it is used in this run, but a rerun will fetch it again")
        FALSE
      })
      if (saved) nSaved <- nSaved + 1L
      how <- if (saved) "fetched, saved" else "fetched, not saved"
    }
    parts[[i]] <- v
    nRec <- nRec + nrow(v)
    message("yieldCurves_FEMIC: ", label, ": ", nrow(v), " records (", how, "); ",
            i, "/", n, " tiles done, ", nRec, " records so far")
  }
  parts <- parts[vapply(parts, function(x) as.numeric(nrow(x)), 1) > 0]
  if (!length(parts))
    stop("yieldCurves_FEMIC: no VRI polygon (", femicVRILayer(), ") intersects the ",
         "cells of pixelGroupMap; the FEMIC classifier needs VRI BEC zones")
  parts <- lapply(parts, function(v) if (terra::same.crs(v, parts[[1L]])) v
                  else terra::project(v, terra::crs(parts[[1L]])))
  cols <- Reduce(intersect, lapply(parts, names))
  v <- do.call(rbind, lapply(parts, function(x) x[, cols]))
  nAll <- nrow(v)
  v <- femicCanonicalVRI(v)
  message("yieldCurves_FEMIC: VRI: ", nrow(v), " polygons from ", n, " tiles (",
          nAll - nrow(v), " duplicates across tiles dropped)")
  v
}

# Site layers of a raster geometry, given as plain values so that the cache key is
# the geometry (CRS, extent, dimensions) and the tiles fetched, not the pixel-group
# values.
femicSiteFromGeometry <- function(crs, extent, nrows, ncols, tiles, fetch, tileDir,
                                  retries = 3L, wait = 30) {
  r <- terra::rast(nrows = nrows, ncols = ncols, extent = terra::ext(extent), crs = crs)
  femicRasteriseSite(femicFetchTiles(r, tiles, fetch, tileDir, retries, wait), r)
}

# femicSiteLayers(pixelGroupMap): BEC zone and site index per cell of pixelGroupMap,
# from the VRI. `vect`: VRI polygons already at hand (SpatVector or sf with
# BEC_ZONE_CODE and SITE_INDEX); when NULL (default) they are fetched from the BC
# WFS with `fetch` (femicFetchVRI), in tiles of `tileSize` (femicVRITiles(); only
# tiles holding a non-NA cell of pixelGroupMap), each retried and saved under
# `tileDir` (femicFetchTiles()). The fetch and rasterisation are cached with
# reproducible::Cache, keyed on the raster's geometry and the tiles (not the pixel-group
# values) and the VRI layer and columns (the fetch function, tile folder and retry
# settings are left out of the key), in `cachePath` (default: reproducible's cache path
# option). Returns list(bec = character, siteIndex = numeric, one element per cell;
# becDefault = the most common zone over the non-NA cells of pixelGroupMap,
# femicAddBecDefault()).
femicSiteLayers <- function(pixelGroupMap, vect = NULL, fetch = femicFetchVRI,
                            useCache = TRUE, cachePath = NULL, tileSize = 50000,
                            tileDir = file.path(tempdir(), "femicVRITiles"),
                            retries = 3L, wait = 30) {
  if (!inherits(pixelGroupMap, "SpatRaster"))
    stop("yieldCurves_FEMIC: pixelGroupMap must be a SpatRaster, got ", class(pixelGroupMap)[1])
  if (!is.null(vect)) return(femicAddBecDefault(femicRasteriseSite(vect, pixelGroupMap),
                                                 pixelGroupMap))
  tiles <- femicVRITiles(pixelGroupMap, femicNonNACells(pixelGroupMap), tileSize)
  args <- list(crs = terra::crs(pixelGroupMap), extent = as.vector(terra::ext(pixelGroupMap)),
               nrows = terra::nrow(pixelGroupMap), ncols = terra::ncol(pixelGroupMap),
               tiles = tiles, fetch = fetch, tileDir = tileDir, retries = retries, wait = wait)
  if (!isTRUE(useCache))
    return(femicAddBecDefault(do.call(femicSiteFromGeometry, args), pixelGroupMap))
  cargs <- c(list(femicSiteFromGeometry), args,
             list(.functionName = "femicSiteLayers",
                  omitArgs = c("fetch", "tileDir", "retries", "wait"),
                  .cacheExtra = c(femicVRILayer(), "BEC_ZONE_CODE", "SITE_INDEX",
                                  "largest overlap, 5x sub-cells", "canonical polygon order")))
  if (!is.null(cachePath)) cargs$cachePath <- cachePath
  res <- do.call(reproducible::Cache, cargs)
  # without Cache's attributes
  femicAddBecDefault(list(bec = res$bec, siteIndex = res$siteIndex), pixelGroupMap)
}

# The cells of pixelGroupMap that are not NA (all cells of a raster without values).
femicNonNACells <- function(pixelGroupMap) {
  if (!terra::hasValues(pixelGroupMap)) return(rep(TRUE, terra::ncell(pixelGroupMap)))
  !is.na(terra::values(pixelGroupMap, mat = FALSE))
}

# Adds `becDefault` to the site layers: the most common BEC zone over the non-NA cells
# of pixelGroupMap (ties: first alphabetically; NA when none has a zone), the zone given
# to stands whose cell has none. Over non-NA cells only, so it is the same whether the
# VRI was fetched in tiles (all-NA tiles skipped) or at once, or supplied.
femicAddBecDefault <- function(site, pixelGroupMap) {
  b <- site$bec[femicNonNACells(pixelGroupMap)]
  b <- b[!is.na(b)]
  site$becDefault <- if (length(b)) {
    tab <- table(b)
    names(tab)[tab == max(tab)][1L]  # names are sorted: ties go to the first
  } else NA_character_
  site
}
