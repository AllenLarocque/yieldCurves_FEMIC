# yieldCurves_FEMIC

A [SpaDES](https://spades.predictiveecology.org) module that provides yield curves for one
BC management unit from UBC FRESH Lab's [FEMIC](https://github.com/UBC-FRESH/femic) model-input
bundle, as the shared `yieldCurves` table of
[integrationSchemas](https://github.com/AllenLarocque/integrationSchemas)
(`yieldCurvesColumns()`), and publishes FEMIC's fallback rule for stands whose curve is missing.
It reads FEMIC's committed tables only; it does not run FEMIC, VDYP7 or TIPSY.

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
3. Builds `sim$yieldCurves` (below) and sets `sim$curveFallbacks <- curveFallbacksFEMIC`.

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

`curveFallbacksFEMIC(curveID, available)` gives the candidates for a stand whose `curveID` has no
curve, best first, with attribute `reason`, for
`integrationSchemas::resolveCurves(fallbacks = curveFallbacksFEMIC)`:

| Step | Candidates | `reason` |
|---|---|---|
| 1 | same stratum at site-index level M, then L, then H (its own level left out) | `site index` |
| 2 | same species combination in another BEC zone of the unit (own level first, then M, L, H; zones sorted) | `zone` |
| 3 | mixed strata only: the leading species alone in the same zone (`AT+SW` → `AT`), own level first, then M, L, H | `leading species` |
| 4 | mixed strata only: the leading species alone in another zone of the unit, ordered as in 2 | `leading species, zone` |

Only curves of the same unit are candidates. `resolveCurves()` takes the first candidate that
exists and, with none, its generic curve (reason `generic`); a stratum that is not among the
unit's AUs, such as `40|BWBS_BL|M`, is resolved and reported that way, never dropped.

## Parameters

| Parameter | Default | Meaning |
|---|---|---|
| `femicUnit` | `NA` | FEMIC unit to read, e.g. `"40"` (TSA 40); must be listed in `data/femicUnits.csv` |
| `curveSet` | `"unmanaged"` | `"unmanaged"` (VDYP7 natural-stand curves) or `"managed"` (TIPSY curves for all stands) |

## Inputs

None from the simList. The bundle tables are downloaded (see above).

## Outputs

| Object | Class | Content |
|---|---|---|
| `yieldCurves` | `data.table` | the unit's curves (see above) |
| `curveFallbacks` | `function` | `curveFallbacksFEMIC` |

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

## Tests

Offline, from the fixtures (`prepInputs()` is not called):

`Rscript -e 'testthat::test_dir("tests/testthat")'`
