# yieldCurves_FEMIC

A [SpaDES](https://spades.predictiveecology.org) module that provides yield curves for one
BC management unit from UBC FRESH Lab's [FEMIC](https://github.com/UBC-FRESH/femic) model-input
bundle, as the shared `yieldCurves` table of
[integrationSchemas](https://github.com/AllenLarocque/integrationSchemas)
(`yieldCurvesColumns()`), publishes a fallback rule for stands whose curve is missing (this
module's rule, zone first like FEMIC's own matching), and
publishes a `standClassifier` for
[standInventory_LandR](https://github.com/AllenLarocque/standInventory_LandR) that puts each LandR
stand in a FEMIC analysis unit. It reads FEMIC's committed tables only; it does not run FEMIC,
VDYP7 or TIPSY.

## What it does

At `init`:

1. Looks up `femicUnit` in `data/femicUnits.csv` (columns `unit`, `repo`, `commit`: the unit's
   public FEMIC instance repository under `UBC-FRESH` and a pinned commit). An unknown or unset
   unit stops, listing the units known.
2. Fetches the unit's three bundle tables with `reproducible::prepInputs()`, one call per file:
   `au_table.csv` (one row per analysis unit, AU), `curve_table.csv`, `curve_points_table.csv`, from
   `url` = `https://raw.githubusercontent.com/UBC-FRESH/<repo>/<commit>/data/model_input_bundle/<file>`,
   read with `fun = data.table::fread`. Each file is stored as `<repo>_<commit>_<file>` in
   `file.path(inputPath(sim), "yieldCurves_FEMIC", <repo>, <commit>)`, so each pin (unit, repository
   and commit) has its own files and never reads another pin's, also through `reproducible`'s
   shared input folder (which keeps files by name). A pin's files already present, in the project
   or the shared folder, are reused; a pin not yet present is downloaded. A small `dlFun`
   (`femicDownload()`) does the download, because `reproducible`'s generic download names the file
   after the URL, which is the same for every pin. It downloads from the mirror that
   `reproducible.urlRemap` gives for the URL when one is configured (as `prepInputs()` would),
   and a failed download stops naming the URL and the download error.
3. Builds `sim$yieldCurves` (below) and sets `sim$curveFallbacks <- makeCurveFallbacksFEMIC(crosswalk)`
   (`curveFallbacksFEMIC()` with the module's species crosswalk). It warns, listing them, about
   the bundle's AUs whose stratum holds a species code that no LandR species maps to in the
   crosswalk (`femicUnproducibleAUs()`, e.g. an interior code such as `PLI`): no stand can be
   classed into such an AU, so its curve is used only as a fallback.
4. Reads the BEC zone and site index of each cell of `pixelGroupMap` from BC's VRI
   (`femicSiteLayers()`), and sets
   `sim$standClassifier <- makeFemicClassifier(site, crosswalk, femicUnit)` (below). When
   `cohortData` is already in the simList, its species are checked against the crosswalk first.

The init event runs at priority 1 (SpaDES' `.first()`), before `standInventory_LandR`'s first
`build` (priority `inventoryPriority`, default 2) at the start time, and SpaDES runs this
module's init before `standInventory_LandR`'s because that module expects the `standClassifier`
created here (module order by object dependency).

### The yield curves

One curve per AU, one row per curve and age, ordered by `au_id`, then age; validated with
`integrationSchemas::validateYieldCurves()`.

| Column | Value |
|---|---|
| `curveID` | `<unit>\|<stratum_code>\|<si_level>`, e.g. `40\|BWBS_AT\|M` or `40\|BWBS_AT+SW\|L` |
| `age` | FEMIC `x` as integer (non-whole ages stop) |
| `volume` | FEMIC `y`: net merchantable volume, m³/ha |
| `biomass`, `volumeTotal` | NA |
| `source` | `FEMIC <repo>@<first 7 characters of commit>`, e.g. `FEMIC femic-tsa40-instance@d6c2f50` |
| `native` | `volume` |
| `conversion` | `none (VDYP7/TIPSY via FEMIC)` |
| `utilisation` | `12.5/10/30` |
| `volumeBasis` | `net` |

The curve of an AU is its `unmanaged_curve_id` (VDYP7, natural stands) with
`curveSet = "unmanaged"` (default), or its `managed_curve_id` (TIPSY) for all stands with
`curveSet = "managed"`. Where FEMIC has no TIPSY curve for an AU, its `managed_curve_id` is the
unmanaged curve, so under `curveSet = "managed"` those AUs keep their VDYP7 curve, and the module
names them in a message (in TSA 40, 7 of 30 AUs). Where an AU's managed curve has no points, it
keeps its unmanaged curve and the module says so in a message (the AUs are also in attribute
`managedMissing`). An AU whose curve in use has no points stops the run (unmanaged points are
needed only for the AUs that use them).

FEMIC's points are kept as published, without interpolation: TSA 40's unmanaged curves have
points at most ages from 1 to 299 (some skip ages; `SWB_SX` L has 45 points up to 300), its
managed curves every 10 years from 0 to 350. Volumes are as FEMIC gives them, including the
occasional dip between neighbouring ages. **Where a curve has no point at age 0, a row with age 0 and volume 0 is added**, so
every curve starts at age 0.

### Fallbacks for missing curves

`curveFallbacksFEMIC(curveID, available, crosswalk)` gives the candidates for a stand whose
`curveID` has no curve, best first, with attribute `reason`, for
`integrationSchemas::resolveCurves(fallbacks = )`; the module publishes it with its crosswalk as a
two-argument function (`makeCurveFallbacksFEMIC()`). This is **this module's rule**, not FEMIC's:
FEMIC matches a stratum outside its units to the nearest unit stratum by a string distance in
which the BEC zone weighs more than the species, then computes site-index bands within the matched
stratum. The rule here keeps the same priority, zone first, but by explicit steps:

| Step | Candidates | `reason` |
|---|---|---|
| 1 | same stratum at site-index level M, then L, then H (its own level left out) | `site index` |
| 2 | mixed strata only: the leading species alone in the same zone (`AT+SW` → `AT`) | `leading species` |
| 3 | same zone: a single-species stratum of the same genus as the leading species (first letter of the VRI code: `S` for `SB`, `SW`, `SX`, `SE`) | `genus` |
| 4 | same zone: a single-species stratum of the same species group as the leading species (conifer or broadleaf, the crosswalk's `type`) | `species group` |
| 5 | the species combination in another BEC zone of the unit | `zone` |
| 6 | mixed strata only: the leading species alone in another zone of the unit | `leading species, zone` |

Within each step the stand's own site-index level comes first, then M, then the other level(s)
(L before H). Then, in steps 3 and 4, species in the order of their first row in the crosswalk
(rows sorted by LandR code: firs, larches, spruces, pines, ...; so a subalpine-fir stratum in a
zone with spruce and pine curves takes spruce, `SX` first, then `SW`, `SB`, then `PL`); in steps 5
and 6, zones alphabetically; last, by ID. The order does not depend on the order of `available`.
Steps 3 and 4 leave out the leading species itself (steps 1 and 2 cover it); step 4 is skipped
for a leading species whose code the crosswalk does not give. Only curves of the same unit are
candidates. `resolveCurves()` takes the first candidate that exists and, with none, its generic
curve (reason `generic`): a stratum is never dropped.

Examples with the 30 TSA 40 curves: `ESSF_BL|M` → `ESSF_SW|M` (species group), `SWB_PL|L` →
`SWB_SX|L` (species group; `BWBS_PL|L` only at step 5), `BWBS_AT+SB|H` → `BWBS_AT|H` (leading
species), `BWBS_BL|M` → `BWBS_SX|M` (species group), `IDF_SW|M` (a zone outside the unit) →
`BWBS_SW|M` (zone).

### The stand classifier

FEMIC puts a VRI stand in the analysis unit `<BEC zone>_<leading species>` (with
`+<second species>` for treed-mixed stands) at site-index level L, M or H. The classifier does the
same for LandR stands, with static site attributes from the VRI and the species from the LandR
cohorts at each classification, so a stand's unit follows succession and regeneration.

`standClassifier(standInventory, cohortData, pixelGroupMap)` (the contract of
`standInventory_LandR`) returns the inventory with, for each pixel with a leading species:

| Column | Value | Example |
|---|---|---|
| `stratum` | `<BEC>_<speciesCombo>\|<si>` | `BWBS_AT+SW\|M` |
| `curveID` | `<unit>\|<BEC>_<speciesCombo>\|<si>` | `40\|BWBS_AT+SW\|M` |

and NA in both where `leadingSpecies` is NA. Rows, order and other columns are unchanged;
`cohortData` and `pixelGroupMap` are not modified. An empty inventory comes back empty, with
character `stratum` and `curveID`.

- **BEC zone**: VRI `BEC_ZONE_CODE` of the polygon with the largest overlap with the cell (see
  below). Cells with no VRI polygon (or a blank code) take the most common BEC zone over the
  non-NA cells of `pixelGroupMap` at init (`becDefault` of `femicSiteLayers()`; ties: first
  alphabetically), so it does not depend on which VRI tiles were read, with a message giving their number (repeated only when the number changes).
- **speciesCombo** (`femicStratum()`): the cohorts' B is summed by VRI species (via the
  crosswalk); the leading species is the one with the most B (ties: first VRI code). When neither
  conifers nor broadleaves hold 75 % or more of the stand's B (treed-mixed), the second species
  by B is appended: `AT+SW`. Stands with no B get NA.
- **Site-index level** (`femicSiLevel()`), recomputed at each call (each year the inventory is
  classified) over the current pixels of each `<BEC>_<speciesCombo>` stratum, so a pixel's level
  can change from one year to the next when the stratum's membership changes, though its VRI site
  index does not. The bands are as FEMIC's `assign_si_levels_from_stratum_quantiles`
  (femic `tsa.py`): the cut points are the 35th and 65th percentiles of the stratum's known VRI
  `SITE_INDEX` values, by linear interpolation (`stats::quantile(type = 7)`, the default of
  pandas, which FEMIC uses). The bands are applied in turn with inclusive bounds, each
  overwriting the one before: L for SI ≤ q35, M for q35 ≤ SI ≤ q65, H for SI ≥ q65. A value
  exactly on a cut point therefore takes the higher level, and a stratum whose values are all
  equal (e.g. one pixel, or one VRI polygon) is H, as in FEMIC. Pixels with no site index (NA,
  or 0 in the VRI) are M and do not enter the percentiles; a stratum with no site index at all is
  M. (FEMIC gives stands without a site index no level; M is the choice here.)

Strata that are not among the unit's AUs (e.g. `BWBS_BL`) keep their curveID; the curve is found by
the fallback rule above.

The classifier is built by `makeFemicClassifier()` so that its environment is a new environment
whose parent is the global environment, holding only the site vectors, the crosswalk, the unit
and copies of the three helpers it calls: it does not carry the module's or the simList's
environment.

#### Approximations

| FEMIC | Here | Why |
|---|---|---|
| Treed-mixed from BCLCS level 4 (`TM`: crown cover) | neither conifers nor broadleaves ≥ 75 % of the stand's **biomass** | LandR has biomass, not crown cover |
| Leading and second species from VRI `SPECIES_CD_1/2` (by cover or basal area) | by summed cohort B | species follow LandR succession |
| SI quantiles over VRI polygons (stand-weighted) | over pixels (pixel-weighted), at each call | the stand unit here is the pixel |
| Strata outside the units matched to the nearest by a lexical rule (zone weighs more than species) | this module's zone-first rule, `curveFallbacksFEMIC()` (above) | the shared fallback mechanism; explicit steps instead of a string distance |
| SI bands computed within the matched unit stratum, from VRI stands | recomputed at each classification over the current pixels of each raw `<BEC>_<speciesCombo>` stratum (before any fallback) | species follow LandR each year, so a pixel's level can change while its site index does not |

#### VRI site layers

`femicSiteLayers(pixelGroupMap)` reads `WHSE_FOREST_VEGETATION.VEG_COMP_LYR_R1_POLY` from the BC
WFS with `bcdata` (polygons intersecting each tile, below; columns `BEC_ZONE_CODE` and
`SITE_INDEX` only, via `bcdata::select()`, plus the `id` and `FEATURE_ID` the WFS always returns;
`bcdata` 0.5.3 or later, as 0.5.2 builds an `INTERSECTS` filter the WFS rejects), as
`timberSupply::bcLayer()` does. Each tile's area of interest is its extent with the edges densified
before it is projected to BC Albers, so that the projected polygon does not cut off edge cells.

The VRI of a whole unit is large (TSA 40: about 758,000 polygons, 76 WFS pages), and one failed
page used to lose the whole download. So it is read in **tiles**: a square grid aligned to the
cells of `pixelGroupMap`, `vriTileSize` on a side (default 50 km, rounded to whole cells), keeping
only tiles that hold a non-NA cell (`femicVRITiles()`). For each tile (`femicFetchTiles()`):

- a failed query, or a result that is not valid (above), is tried again: 3 attempts in all, with
  waits of 30 s and then 60 s between them;
- the result is saved to `inputPath(sim)/yieldCurves_FEMIC/vriTiles/vri_<hash>.rds` (hash of the
  layer, columns, tile bounds and CRS, independent of R's number-formatting options), written
  through a temporary file so a failure leaves no partial tile; if the file cannot be written, the
  temporary file is removed, a message says so, and the tile is used in this run but not counted as
  saved; a saved tile is read from disk instead of the WFS, and a saved file that cannot be read or
  is not a valid tile is deleted and fetched again (with a message);
- a tile that fails all attempts stops the run, naming the tile and how many tiles are not saved
  yet; a rerun reads the saved tiles and fetches only the missing ones;
- progress (tiles done of the total, records) is given in messages.

Each tile is put in one schema as soon as it is fetched or read (`femicNormaliseTile()`):
`BEC_ZONE_CODE` (text), `SITE_INDEX` (number), `FEATURE_ID` (number, for ordering), `idKey` (the
exact text of the original `FEATURE_ID`, for comparing without lossy conversion) and the geometry,
in BC Albers. A fetched result without the two VRI columns or without a CRS counts as a failed
attempt; a saved tile that fails these checks is deleted and fetched again. The tiles are then
combined; a polygon that comes in several tiles is kept once, but only when both its ID (exactly)
and its geometry (exactly) match, so distinct polygons sharing an ID are kept. The polygons are
then put in a canonical order (`femicOrderVRI()`): by `FEATURE_ID`, then the exact ID text, then
a hash of the geometry for polygons whose ID is shared or missing. Because cells whose sub-cells
tie between two polygons go to the polygon listed first, this order makes the layers the same
whatever the tile size, the order in which the WFS answered or the column types of a tile.
Supplied `femicSitePolygons` are put in the same schema and order but never deduplicated (several
rows may share a `FEATURE_ID`). Each cell takes the polygon with the **largest overlap**: the polygons
are rasterised on a grid 5 times finer in each direction (`terra::disagg`, 25 sub-cells per cell,
by sub-cell centre), and the cell takes the polygon covering most of its sub-cells
(`terra::aggregate(fun = "modal")` on the polygon's row; sub-cells in no polygon are left out, so a
partly covered cell takes the polygon covering it; ties go to the polygon listed first). The BEC
zone and the site index both come from that polygon (not a modal value of each), so they always
belong together. The result (a BEC zone and site index per cell) is cached with `reproducible::Cache` in the simulation's cache path, keyed on the raster's
geometry (CRS, extent, dimensions) and the tiles read, not on its values. VRI polygons already at hand (e.g. a local
copy) can be given as the input `femicSitePolygons` instead.

#### Species crosswalk

`data/speciesCrosswalk.csv`: `speciesCode` (LandR), `vriCode` (VRI species code), `type`
(`conifer` or `broadleaf`). It covers Abie_las BL, Abie_bal BB, Abie_ama BA, Abie_gra BG, Betu_pap EP,
Lari_lar LT, Lari_occ LW, Pice_eng SX, Pice_eng_gla SX, Pice_gla SW, Pice_mar SB, Pice_sit SS,
Pinu_alb PA, Pinu_ban PJ, Pinu_con PL, Pinu_mon PW, Pinu_pon PY, Popu_bal AC, Popu_tre AT,
Popu_tri ACT, Pseu_men FD, Thuj_pli CW, Tsug_het HW, Tsug_mer HM (broadleaves: Betu_pap, Popu_bal,
Popu_tre, Popu_tri).

**`Pice_eng` maps to `SX` (hybrid spruce), not `SE`.** With fire, the fireSense spread fit merges
`Pice_eng_gla` into `Pice_eng`, so a hybrid spruce cohort arrives as `Pice_eng`; and in north-east
BC, LandR's Engelmann group is in effect hybrid spruce. Mapped to `SE`, those stands would lose
their exact `SX` curves (TSA 40 has no `SE` curve). The cost: a genuine Engelmann spruce stand is
put on an `SX` curve. Because of this the crosswalk no longer gives `SE`, and a unit with `SE` AUs
gets the init warning above. A LandR species not in it stops the run, naming it (at init when `cohortData`
is there, else at the first classification).

## Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `femicUnit` | `NA` | FEMIC unit to read, e.g. `"40"` (TSA 40); must be listed in `data/femicUnits.csv` |
| `curveSet` | `"unmanaged"` | `"unmanaged"` (VDYP7 natural-stand curves) or `"managed"` (TIPSY curves for all stands) |
| `vriTileSize` | `50000` | side of the tiles in which the VRI is read from the WFS, in the CRS units of `pixelGroupMap` (metres when projected) |

## Inputs

| Object | Class | Use |
|---|---|---|
| `pixelGroupMap` | `SpatRaster` | needed at init: its geometry for the VRI site layers |
| `cohortData` | `data.table` | optional at init (species checked against the crosswalk); read by the classifier at each call |
| `femicSitePolygons` | `SpatVector` | optional: VRI polygons with `BEC_ZONE_CODE` and `SITE_INDEX`; when NULL, read from the BC WFS |

The bundle tables are downloaded (see above).

## Outputs

| Object | Class | Content |
|---|---|---|
| `yieldCurves` | `data.table` | the unit's curves (see above) |
| `curveFallbacks` | `function` | `function(curveID, available)`: `curveFallbacksFEMIC()` with the module's crosswalk (`makeCurveFallbacksFEMIC()`) |
| `standClassifier` | `function` | the FEMIC stand classifier (`makeFemicClassifier()`) |

## Units

| `unit` | Instance repository | Commit |
|---|---|---|
| 40 | `UBC-FRESH/femic-tsa40-instance` | `d6c2f50e4a93e0f0a8f54898866f724325f11bc9` |

## Attribution

The yield curves are derived datasets by UBC FRESH Lab, from the FEMIC instance repositories
(e.g. <https://github.com/UBC-FRESH/femic-tsa40-instance>), licensed under the Creative Commons
Attribution 4.0 International licence (CC BY 4.0,
<https://creativecommons.org/licenses/by/4.0/>). They contain information licensed under the
Open Government Licence – British Columbia (VRI, FADM, SiteProd). FEMIC's code is MIT licensed.
The test fixtures in `tests/testthat/fixtures/` are trimmed copies of the TSA 40 tables (see the
README there).

The BEC zones and site indices come from the Vegetation Resources Inventory (VRI,
`WHSE_FOREST_VEGETATION.VEG_COMP_LYR_R1_POLY`), BC Ministry of Forests, which contains information
licensed under the Open Government Licence – British Columbia
(<https://www2.gov.bc.ca/gov/content/data/open-data/open-government-licence-bc>).

## Tests

Offline, from the fixtures and toy polygons (`prepInputs()` and the VRI WFS are not called):

`Rscript -e 'testthat::test_dir("tests/testthat")'`
