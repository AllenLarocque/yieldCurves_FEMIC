# Static site attributes from BC's Vegetation Resources Inventory (VRI).
#
# FEMIC assigns a stand to an analysis unit by its VRI BEC zone, leading species
# and site index. Here the BEC zone (BEC_ZONE_CODE) and site index (SITE_INDEX)
# come once, at init, from the VRI rank-1 layer
# WHSE_FOREST_VEGETATION.VEG_COMP_LYR_R1_POLY (BC WFS, through bcdata), rasterised
# to the cells of pixelGroupMap. The species come from LandR's cohorts at each
# classification (R/femicClassifier.R).

femicVRILayer <- function() "WHSE_FOREST_VEGETATION.VEG_COMP_LYR_R1_POLY"

# Fetches the VRI polygons intersecting the extent of `rasterToMatch` from the BC WFS,
# with the two columns used (BEC_ZONE_CODE, SITE_INDEX), as a SpatVector in BC Albers
# (EPSG:3005). As timberSupply::bcLayer() does, with bcdata::select() so only those
# columns are downloaded. Network access: not called by the tests.
femicFetchVRI <- function(rasterToMatch) {
  for (p in c("bcdata", "sf"))
    if (!requireNamespace(p, quietly = TRUE))
      stop("yieldCurves_FEMIC: package ", p, " is needed to read the VRI from the BC WFS")
  aoi <- sf::st_as_sf(terra::project(
    terra::as.polygons(terra::ext(rasterToMatch), crs = terra::crs(rasterToMatch)),
    "EPSG:3005"))
  q <- bcdata::bcdc_query_geodata(femicVRILayer())
  q <- bcdata::filter(q, bcdata::INTERSECTS(aoi))
  q <- bcdata::select(q, BEC_ZONE_CODE, SITE_INDEX)
  v <- bcdata::collect(q)
  if (nrow(v) == 0L)
    stop("yieldCurves_FEMIC: no VRI polygon (", femicVRILayer(), ") intersects the ",
         "extent of pixelGroupMap; the FEMIC classifier needs VRI BEC zones")
  terra::vect(v)
}

# Rasterises VRI polygons to the cells of `rasterToMatch`: each cell takes the
# polygon that contains its centre (terra::rasterize, touches = FALSE; VRI polygons
# do not overlap, so for cells of the size used, typically 250 m or less, this is
# the largest-overlap polygon in all but boundary cells). Cells whose centre is in no
# polygon get NA. Blank BEC codes are NA; SITE_INDEX <= 0 is NA (no site index).
# Returns list(bec = character, siteIndex = numeric), one element per cell.
femicRasteriseSite <- function(v, rasterToMatch) {
  if (!inherits(v, "SpatVector")) v <- terra::vect(v)
  miss <- setdiff(c("BEC_ZONE_CODE", "SITE_INDEX"), names(v))
  if (length(miss))
    stop("yieldCurves_FEMIC: VRI polygons lack column(s) ", paste(miss, collapse = ", "))
  tmpl <- terra::rast(rasterToMatch)  # geometry only
  n <- terra::ncell(tmpl)
  if (nrow(v) == 0L)
    return(list(bec = rep(NA_character_, n), siteIndex = rep(NA_real_, n)))
  if (!terra::same.crs(v, tmpl)) v <- terra::project(v, terra::crs(tmpl))
  v$femicRow <- seq_len(nrow(v))
  idx <- terra::values(terra::rasterize(v, tmpl, field = "femicRow", touches = FALSE),
                       mat = FALSE)
  bec <- trimws(as.character(v$BEC_ZONE_CODE))
  bec[!is.na(bec) & !nzchar(bec)] <- NA_character_
  si <- suppressWarnings(as.numeric(v$SITE_INDEX))
  si[!is.na(si) & si <= 0] <- NA_real_
  list(bec = bec[idx], siteIndex = si[idx])
}

# Site layers of a raster geometry, given as plain values so that the cache key is
# the geometry (CRS, extent, dimensions), not the pixel-group values.
femicSiteFromGeometry <- function(crs, extent, nrows, ncols, fetch) {
  r <- terra::rast(nrows = nrows, ncols = ncols, extent = terra::ext(extent), crs = crs)
  femicRasteriseSite(fetch(r), r)
}

# femicSiteLayers(pixelGroupMap): BEC zone and site index per cell of pixelGroupMap,
# from the VRI. `vect`: VRI polygons already at hand (SpatVector or sf with
# BEC_ZONE_CODE and SITE_INDEX); when NULL (default) they are fetched from the BC
# WFS with `fetch` (femicFetchVRI). The fetch and rasterisation are cached with
# reproducible::Cache, keyed on the raster's geometry (not its values) and the VRI
# layer and columns (the fetch function itself is left out of the key), in
# `cachePath` (default: reproducible's cache path option).
# Returns list(bec = character, siteIndex = numeric), one element per cell.
femicSiteLayers <- function(pixelGroupMap, vect = NULL, fetch = femicFetchVRI,
                            useCache = TRUE, cachePath = NULL) {
  if (!inherits(pixelGroupMap, "SpatRaster"))
    stop("yieldCurves_FEMIC: pixelGroupMap must be a SpatRaster, got ", class(pixelGroupMap)[1])
  if (!is.null(vect)) return(femicRasteriseSite(vect, pixelGroupMap))
  args <- list(crs = terra::crs(pixelGroupMap), extent = as.vector(terra::ext(pixelGroupMap)),
               nrows = terra::nrow(pixelGroupMap), ncols = terra::ncol(pixelGroupMap),
               fetch = fetch)
  if (!isTRUE(useCache)) return(do.call(femicSiteFromGeometry, args))
  cargs <- c(list(femicSiteFromGeometry), args,
             list(.functionName = "femicSiteLayers", omitArgs = "fetch",
                  .cacheExtra = c(femicVRILayer(), "BEC_ZONE_CODE", "SITE_INDEX")))
  if (!is.null(cachePath)) cargs$cachePath <- cachePath
  res <- do.call(reproducible::Cache, cargs)
  list(bec = res$bec, siteIndex = res$siteIndex)  # without Cache's attributes
}
