# Changelog

All notable changes to FloodDepth are recorded here.

## [Unreleased]

### Added
- **Example dataset** (`examples/`, 1 MB, in the repository and not in the plugin zip): an invented flood with a known
  answer - DEM, Sentinel-2 bands during and before the flood, and 12 marks - with steps to follow and the results to
  expect. `examples/make_example.py` makes it; `tests/test_example.py` runs it.

### Documentation
- `LICENSE` holds the full text of the GNU General Public License version 3, so that GitHub and other services
  recognise it. The licence is unchanged: version 3 or any later version.
- Contributing guide, code of conduct, support notes, and issue and pull request templates.
- The DOI of 0.8.0 is in `CITATION.cff` and the README; the README's test counts are brought up to date.

## [0.8.0] — 2026-12-08

Statistics for reporting the results: ensembles counted member by member, recorded runs, and new benchmarks.

### Added
- **Ensemble members kept**: an uncertainty run writes `ensemble_members.npz`. It holds every member's wet mask and
  depth, the window and the seed. `run.json` gives the per-member area and volume.
- **Exposure counted member by member**:
  - each building, road or place is tested in every member; `fd_p_exp` is the share of members in which it is
    flooded;
  - the report gives the ensemble P10 / P50 / P90 of every count;
  - the expected count is the sum of the member probabilities;
  - optional minimum share of a footprint that must be flooded (`fd_wetshr`).
- **Run record**: `run.json` records the software versions (FloodDepth, Python, NumPy, GDAL, SciPy, QGIS), the
  machine (CPU, cores, RAM) and the analysis grid.
- **Lake level from DEMs that mask water as NoData** (GEM-15): when the smallest extent lies on NoData, the fill
  starts from the valid ground around it (up to 16 cells) and the report says so; dates whose shoreline lies inside
  the masked water give no level. The reported water area is the mapped extent.
- **Lake level from mapped extents**: a DEM-error ensemble of the shoreline levels (default 50 members). It gives
  P10-P90 for each level and for the change since the first date; one error field per member serves all dates.
- **Lake and reservoir levels**: spill levels under DEM error (default 20 members), P10-P90 in the report.
- **Warning** when the best-estimate volume lies outside the ensemble's P10-P90. Depths cut at zero bias the
  members of a shallow flood upward.
- **Benchmarks**:
  - `benchmarks/ensemble_stats.py`: convergence over 20 / 50 / 100 / 200 members and three seeds, and
    sensitivity to DEM sigma and correlation length;
  - `benchmarks/sen1floods11_holdout.py`: leave-one-event-out test of the tuned Sentinel-2 settings.
  - `benchmarks/fwdet_baseline.py`: FloodDepth's depth surface against an FwDET-style baseline (nearest edge, edge
    level at the wet cell, no screening or smoothing) on known water surfaces, including GLO-30 HAND read from the
    AWS open-data buckets.

### Changed
- **Default ensemble size 50** (was 20). 20 members lost 3-7 points of P10-P90 coverage and moved the median volume
  by 4-6 % between seeds (DOCUMENTATION § 9.6).
- **Correlated DEM error** is scaled to its theoretical standard deviation. The sample one fell short when the
  window was smaller than the correlation length.
- **Documentation**:
  - § 9.2 Sen1Floods11 tables rerun with the current classifier (Sentinel-2 CSI 0.759; 0.737 was 0.4.1), plus the
    hold-out results;
  - § 9.4 case studies rerun with 100 members;
  - new § 9.6 on ensemble size and error model;
  - the spill level under DEM error: the members shift below the error-free level over a broad crest and above
    it along a long narrow channel (the text said below only).

### Fixed
- **Lake level series**: NoData in an extent raster (cloud, no image) counted as dry ground, so the edge of a cloud
  inside the lake was read as waterline and pulled the shoreline level down. It is now unknown and left out, as
  NoData in the DEM already was. Found on a Lake Baringo scene where the level fell 5 m.

## [0.7.0] — 2026-12-03

The 0.6 and 0.7 features in one release.

### Added
- **Lake and reservoir levels** (Processing > FloodDepth > Water levels, and the Raster menu): from a DEM and a water
  body, the fill level of every cell (the lowest water level that reaches it over the ground), extents, areas and
  volumes at chosen levels, the level-area-volume curve, spill levels and sills toward other water bodies or out of
  the area, barriers (dams, dykes, embankments) burnt in at their crest level, an optional bathymetry for volumes,
  the level at which each building, road or place first floods, and the level after an added volume or at a
  mapped area. Outputs: `fill_level.tif`, `depth_top.tif`, `lake_levels.gpkg`, `stage_area_volume.csv`, an HTML
  report and a 3D scene.
- **Lake level from mapped extents (dates)**: level, area and volume change of a lake from extents mapped on
  several dates (polygons with a date field or dated masks), with the shoreline level and its P10-P90, the
  area-matched level, flags for dates at the DEM's own water surface or with inconsistent levels, and an optional
  comparison with satellite altimetry (Copernicus C3S lake water level netCDF, or a CSV such as DAHITI or
  Hydroweb). Outputs: `lake_series.csv`, `.gpkg`, `.json`, an HTML report and a 3D scene.
- **Export to Civil 3D (LandXML, DXF)**: adaptive TINs of the ground and the water surface (or the highest lake
  level), flood edges or shorelines as feature lines, water-surface contours and spill labels; DXF R12 on `FD-*`
  layers. The TIN builder is the one of the LandXML Road & Terrain GIS Tools plugin.
- **Check depths against observed marks**: bias, MAE, RMSE and the share of marks inside the run's P10-P90 against
  high-water marks, surveyed levels or reported depths; each mark is matched to the nearest flooded cell within a
  search radius; HTML table.
- **3D viewer** from the LandXML Road & Terrain GIS Tools plugin: measure, comments pinned in the scene (exported
  and merged between copies), saved views, foldable panels; FloodDepth's drape, rising water and credits kept.
- **Connected rising water**: the level fills only ground the water can reach from the mapped water or the water
  body (on by default). **Named levels** on the slider: a lake run's levels and spill, or a series' dates, with
  previous / next and Play stepping through them.
- **P90 shell** in the 3D scene: the ground the water would cover with the depth at its P90, faint, off at start.
- **Algal blooms**: water is grown from the mapped water into connected cells with MNDWI > 0 and SWIR1
  reflectance < 0.04, where NDWI calls bloom-covered water land. Sen1Floods11 pooled CSI 0.759 with and without
  the rule; the report notes the share it adds.

### Changed
- Report maps at print resolution: up to 1,800 px, small frames supersampled to about 2,000 px, JPEG quality 92;
  lake and series maps draw their shorelines at the fine resolution.
- Exposure, lake, lake series and marks reports: numbered sections, a contents box from four sections, footer with
  the version and date. Series charts on absolute level axes with round ticks and year-month dates.
- User guide: sections 19-22 for the new tools; worked examples and the technical reference are now 23-30; the
  Nyando tables, recipes and exposure counts refreshed from the current code (67.4 km², 1,910 buildings).

### Added (developed as 0.6)
- **Exposure: buildings, roads and places by depth** (Processing > FloodDepth > Impact, and the Raster menu):
  counts buildings (polygons or points, e.g. Google Open Buildings, OSM) and places, and measures road length,
  in each depth class (0.5 / 1 / 2 m by default) of a run. With the run's uncertainty rasters (found next to
  `depth.tif`) every count is repeated with the P10 and P90 depths, and the expected count is the sum of flood
  probabilities. Outputs: the layers with `fd_depth`, `fd_p10`, `fd_p90`, `fd_prob`, `fd_class`, `fd_flooded`
  (roads: flooded length and its low / high / expected values) and an HTML summary in the report style.
  Nyando: 505,757 Open Buildings footprints in about 25 s.
- **Export to Google Earth (KMZ)**: depth classes in the run's colours, the flood edge, places with depth,
  P10-P90 and flood probability in their pop-ups, and the depth raster as an image overlay (off by default).
- **Rising water in the 3D scene**: one constant level over the terrain, coloured by depth; slider, typed level
  and Play (a sweep from the lowest ground to 1 m above the mapped water levels), with the level, the area below
  it and the deepest point. A what-if view, not the mapped flood; the mapped water is hidden while it is on.
- User guide: sections 17 (Exposure) and 18 (KMZ), *Rising water* in section 8, the Copernicus GFM comparison
  for Nyando (sections 19 and 22) and a pre-event-image check in the QC list. Sections 17-24 are now 19-26.
- `tools/guide/`: the scripts that rebuild the guide's case runs, recipe checks, map layouts and dialog
  screenshots.

### Fixed
- **Dark drapes from image files**: QGIS draws 8-bit multiband images without a stretch, so Copernicus Browser
  *Raw* bands draped almost black in the 3D scene. An image file is now stretched 2-98 % (one stretch for all
  bands); web basemaps and WMS are kept as drawn, unless they come back dark.

### Checked, unchanged
- **Nyando against Copernicus GFM** (Sentinel-1, 6 May 2024): GFM sees 6.6 km² of flood and excludes 45 % of
  the area (vegetation, built-up land); 86 % of its flood lies in FloodDepth's water. It does not support
  MNDWI-only, so the default index stays (DOCUMENTATION 9.4a).

### Earlier in this cycle
- **User guide button** on the Raster toolbar next to the FloodDepth button, and **Help › User guide (open)** in
  the Processing Toolbox (every tool dialog's Help button still opens that tool's section).
- `metadata.txt` has no bare % (the plugin repository's parser rejects it; the 0.5.0 package was corrected
  before approval); `tests/test_metadata.py` reads it the same way.
- Developer configuration (`.flake8` and similar) is no longer packaged: the repository's security scan marks a
  plugin that ships one as "Validated (configured)". The lint rules are unchanged and still run in CI.

## [0.5.0] — 2026-12-01 (first QGIS plugin repository release)

Archived on Zenodo: version DOI [10.5281/zenodo.24721637](https://doi.org/10.5281/zenodo.24721637); all versions
[10.5281/zenodo.24721636](https://doi.org/10.5281/zenodo.24721636).

Out of experimental: tested on QGIS 3.44 and 4.2, on the Nyando and Mai Mahiu events, on the 446 Sen1Floods11
chips and in two rounds of user trials. Interpretation of the depths remains the user's responsibility: they are
terrain-based estimates, not a hydraulic model (see the report's warnings and the guide's limitations).

### Added (from the first trial review)
- **Basemap drape in the 3D scene**: any map layer (Esri World Imagery or Google Satellite added as an XYZ
  layer, a drone orthophoto, a WMS) is rendered over the scene at up to 4096 px and draped on the terrain as a
  texture at its own resolution - no longer limited to the mesh cell - with its attribution in the corner
  (from the layer, or typed). Quick flood depth and Export 3D scene.
- **Places in the 3D scene**: a point layer (towns, schools, hospitals, gauges) shown as pins with their names.
- **Refined depth** (`depth_refined.tif`, 2x by default, up to 4x): the water surface interpolated bilinearly
  to a finer grid minus the DEM read on that grid; the flood edge is the 0.5 contour of the interpolated
  mask, so the staircase edge of 30 m cells becomes a smooth one.
- **Cloud and shadow masks from the image download**: a Sentinel-2 Scene Classification (SCL), cloud mask
  (CLM) or cloud probability (CLP) file given with the bands masks cloud, cirrus and cloud shadow.
- Loaded rasters are shown with **bilinear resampling** (continuous rasters; classes stay crisp); every
  output of a run is **loaded into the map in its own layer group** (on by default).

### Changed (from the first trial review)
- **Radar and optical files given together**: the optical bands are used and the Sentinel-1 files ignored, with a
  note (choose the SAR index to use the radar). Before, the radar won and the run used one SAR threshold.
- **Helper files picked with the inputs are ignored** (`.ovr` pyramids, `.aux.xml`, world files ...), with a note;
  they used to stop the run.
- **A web map layer in the DEM field** (Esri / Google XYZ, WMS) is refused with a pointer to the basemap option.
- **Basemap drape**: a render that comes back as one flat colour (no tiles) is retried once, then not used (the
  satellite image is draped); the viewer's *Ground colour* list has **Basemap (draped image)** next to the satellite
  image (*As exported*), so the two can be switched; areas the basemap does not cover take the image colours.
- **No more water on bright land, haze and thin cloud**: pixels brighter in SWIR1 than open water ever is
  (B11 > 0.15) are left out of the threshold and of the water (cut-off swept 0.10-0.25 on the 446
  Sen1Floods11 chips; with the shadow rule below the pooled CSI goes from 0.737 to 0.759 and false alarms
  from 15.7 % to 9.3 %; `docs/validation/sen1floods11_review_2026-12.json`).
  Mai Mahiu 12 May 2024 in water mode no longer maps cloud edges as 1.4 km2 of water with depths of 113 m.
- **Cloud shadow**: when the threshold is uncertain (eta < 0.65), within 1.5 km of cloud only NDWI > 0 counts
  as water (shadowed land keeps NIR above green; shadowed water stays above 0).
- **The DEM field refuses an image**: an 8-bit file with 3+ bands, or a file named like a satellite product
  (Sentinel, B03, NDWI ...), is refused with the reason instead of giving depths of tens of metres.
- **A band given twice** (two downloads of one date) keeps the finer copy, then the larger one, with one note.
- **Prepare DEM** is several times faster and no longer runs out of memory: threaded warp with working memory
  sized to the free RAM, fast DEFLATE, 512 px tiles, a straight copy when no reprojection is needed, and the
  audit reads a central window instead of the whole raster (a whole GEM UTM zone failed allocating 15 GB).
  Draw a clip extent for a DEM that prepares in seconds; the tool says so when the output is very large.
- Progress text is sent once per step (the log showed "Warping the DEM" a hundred times).
- **Report maps are sharper**: small frames are supersampled to about 1600 px - the image backdrop at its own
  detail, depth and flood edge interpolated bilinearly.

### Added
- **Interactive 3D scene** (`scene3d.html`, written by Quick flood depth; on by default): the terrain draped
  with the satellite image (or a hillshade), permanent water and doubtful cells painted on it, the water
  surface coloured by depth, **mud and debris** (flood-trace erosion / deposition) as their own surface,
  the flood edge, connectivity features and area of interest. One offline HTML file (WebGL 2, the
  LandXML Road & Terrain viewer): rotate, layers and opacity, vertical exaggeration, click to read level
  and depth, views, PNG and A3 export. **Export 3D scene** rebuilds it from a run folder with extra
  layers, another level of detail or exaggeration. The report links to it.
- **Evidence map in the report** (mud and debris in brown) and a **mud and debris colour** among the
  map colours; `evidence.tif` uses the chosen colours.
- **Raster menu and toolbar.** *Raster > FloodDepth* lists Quick Flood Depth, Flood Depth over
  Time, Prepare DEM, Classify Water, Compare Flood Extents and the User Guide; one button on the
  Raster toolbar opens Quick flood depth on a click and lists the other tools on its arrow.
- **User guide installed with the plugin** (`help/user-guide.html`, offline): opened from the menu
  and from every tool's Help button at the tool's section. PDF in `docs/user-guide/`.
- **DEM tiles.** Quick flood depth and the time-series tool take *More DEM tiles*; tiles are
  combined into a virtual mosaic (`core/dem.py`), and when they come in several coordinate systems
  (the Google GEM 15 m DTM ships Kenya in four UTM zones) the one covering the area best is used.
- **Prepare DEM** tool: merge tiles, clip with a buffer, reproject to the local UTM zone with
  bilinear (or cubic) resampling, float32; a DEM already in the target CRS keeps its cells. Nearest
  neighbour is not offered.
- **DEM check** in every run and in Prepare DEM: repeated rows / columns (nearest-neighbour
  resampling upstream) and whole-metre storage on flat ground are reported (after QEHT's DEM audit).
- **Google GEM 15 m DTM** DEM-error preset (2.0 m) from the file name.
- **Map colours**: depth ramp (Blues, Viridis, Yellow-green-blue, Magma), the depth at its dark
  end, and the colours of permanent water, the flood edge and doubtful cells, for the report maps
  and the loaded depth layer (advanced parameters; saved in run.json).
- **Memory check** before the DEM is read: a warning above half the free memory, a refusal with
  advice above 90 % (about 64 bytes per analysis cell, measured).
- **Flood depth over time (several image dates)**: a new tool. Image files of several dates are
  grouped by the date in their names; each date runs Quick flood depth in its own folder with the
  same DEM and settings, then `max_depth.tif` (deepest water seen on any date), `dates_flooded.tif`,
  `first_date_flooded.tif`, `series.csv` and `series.html` (area, depth and volume over time with
  P10-P90, charts spaced by time, the maximum-depth map). Failed dates are reported and skipped;
  dates mixing sensors / indices are flagged. Nyando 30 Apr - 6 May 2024 (S2 False color, S2 Raw,
  S1 Raw): 3 dates in 48 s.
- **Evidence class 5, "doubtful - ground above the water surface"**: mapped flood cells whose
  ground lies above the estimated surface (depth 0; wet soil, crops, vegetation or DSM artefacts),
  in `evidence.tif` and in pink on the report's depth map.
- **Optional SciPy acceleration** (`core/accel.py`): connected components, box filters, the
  nearest-edge transform and the FFT use SciPy when it is importable; the NumPy / GDAL paths are
  kept and tested against it, and CI runs every suite both ways (`FLOODDEPTH_NO_SCIPY=1`).
- **Uncertainty members run in parallel threads** (CPU count - 1, at most 8; `FLOODDEPTH_THREADS`).
  Each member has its own random stream, so results do not depend on the thread count. Correlated
  DEM noise uses FFT-friendly sizes. Nyando quick run 52 -> 24 s on 2 cores.
- Note when the pre-event image is a rendered colour composite (the Raw bands give a cleaner
  permanent-water mask).

### Changed
- **Large DEMs and images are read in windows.** The DEM (and HAND, permanent-water rasters) is
  read only over the analysis grid, not whole: a 16 384 x 16 384 tile went from 5.3 s and 1.1 GB to
  0.3 s for a 2 000 x 2 000 area; a whole 32 768 x 32 768 GEM tile (4.3 GB as float32) no longer
  has to fit in memory. With an area of interest the image is read only around it (the area plus
  half its size each side, for the threshold); Nyando with a 30 % x 30 % AOI: 37 s -> 14 s.
- **Water surface per flood cluster.** FillNodata runs on the boxes around groups of flood
  patches instead of one box over all of them (identical result; 14x faster on two distant
  patches, the Juba layout).
- **Report and series page in the LandXML Road & Terrain look**: title band with the run facts,
  numbered sections with contents, indigo / teal / amber cards, tabular figures, A4 print layout
  with page numbers and a footer.
- **QGIS 3.44 to 4.x**: minimum version 3.44; Processing enums in their `Qgis.*` form
  (`ProcessingSourceType`, `ProcessingParameterFlag`, `ProcessingNumberParameterType`,
  `CrsWktVariant`, `ShaderInterpolationMethod`).
- Quick flood depth dialog: pre-event image and mode next to the image, area of interest earlier,
  connectivity features last; shorter help.
- CI: QGIS smoke test on QGIS 3.44.15 and 4.2.3 (Docker), flake8 (`.flake8`, 130 columns) and
  Bandit; `tools/dev/run_tests.sh` runs the same locally.

### Fixed
- **Flood polygons are valid geometries.** 8-connected regions touched themselves at cell corners, and
  QGIS zonal statistics, clip and dissolve refused them; they are now split at the corner.
- Step-by-step depth tools on a whole large DEM now stop with advice (area of interest) instead of
  trying to read it all.
- Unused imports, ambiguous names and lambdas flagged by flake8.
- **Copernicus Browser Sentinel-1 'Raw' in UINT16** (linear backscatter x 65535) was read as dB,
  so every pixel looked bright and no water was found (Nyando 6 May 2024). Now scaled to linear.
- **Bright-cloud test scaled band by band.** In a Copernicus Browser uint16 export (reflectance
  x 65535) a dark blue band (dry soil) sits below 12000 and was read as x 10000, 6.5 times too
  bright, so clear land was masked as cloud. The scale is now decided once per scene from the
  brightest optical band. Juba (3 Dec 2023, clear): cloud mask 60.7 % -> 0.2 %, flooded area
  16.7 -> 20.7 km2.
- The report said a pre-event image was used when its bands were not found.
- **Pre-event image without SWIR1** (a Browser 'False color' export) was rejected because the
  post-event index (NDWI + MNDWI) needs SWIR1; it now falls back to NDWI for permanent water.

### Performance
- **Water-surface interpolation up to 50x faster on large grids.** `gdal.FillNodata` was asked to
  search the whole window for every cell; the search now stops at twice the farthest flood
  cell's distance to its waterline (+10 cells). Surface unchanged to millimetres. Quick run:
  Nyando 220 -> 52 s, Juba (7.8 M cells) 288 -> 33 s. Same cap in the method cross-validation.
- Per-stage run times in `run.json` (`timings`) and in the report.

### Changed
- **Report redesigned.** Maps are framed on the main flood area (the smallest window holding 80 %
  of the flooded cells) with an overview inset, scale bar and north arrow, drawn over the
  satellite image itself (true or false colour, read from overviews) or, without one, over a
  relief-stretched hillshade with an elevation tint so flat floodplains are not a uniform grey.
  Permanent water and NoData / cloud have their own symbols. A flood-probability map sits beside
  the depth map. Page: section cards, KPIs with their P10-P90 ranges, result warnings separated
  from input notes, skipped rendered products collapsed into one line, inputs listed by file
  name per folder.
- **Report prints on A4 portrait** (about 4 pages): summary and depth map, probability map with depth
  and uncertainty, evidence / surface / classification, inputs / log / limitations. Collapsed
  sections open for printing; colours and legends print.
- Report maps are JPEG instead of PNG and embedded once: the Juba report fell from 6.5 MB to
  well under 1 MB.

## [0.4.1] — 2026-10-20

### Changed
- **Edge water level halfway up the step** to the first dry cell (capped at 1 m) instead of at
  the wet cell's ground. Depth-recovery benchmark: lower error in 7 of 8 scenarios; the
  flat-floodplain underestimate falls by 40–80 % (Nyando, water 3 m above drainage: bias −0.91 →
  −0.52 m). Advanced parameters *Edge water level* (0 = FwDET convention) and *maximum lift*.
- CI byte-compiles every file before the suites (the Processing layer is not imported by them).

### Removed
- The HAND-shaped surface trial merged from `floodplain-hand` (`core/hand.py`, `core/hydro/`,
  per-region surface choice): it did not reduce the underestimate (DOCUMENTATION.md § 9.3).

## [0.4.0] — 2026-10-20 (redesign)

The 0.3 package was audited in QGIS 3.34 before this release
([docs/AUDIT_0.3.0.md](docs/AUDIT_0.3.0.md)). Its stage tool failed on every
input, so the image-to-depth workflow had never run end to end; classification
required a single multiband file and could not read the usual downloads. 0.4.0
is a redesign on the QEHT architecture (pure core, thin Processing layer).

### Added
- **Quick flood depth** — one tool from image file(s) or a flood-extent layer and a DEM to
  depth, uncertainty and an HTML report, in a fixed output folder.
- **Band recognition** from file names and metadata: Copernicus / EO Browser Raw exports,
  Sentinel-2 SAFE / HLS, Landsat 4–9 Collection 2, multiband stacks with descriptions or
  wavelengths, 12/13-band Sentinel-2 stacks named as such, the Browser False-color composite,
  Sentinel-1 VV/VH. True-colour images and rendered SAR visualisations are refused with
  guidance. Band numbers can still be set for unnamed stacks.
- **NoData conventions**: alpha / dataMask bands, undeclared float sentinels (−3.4e38), DEMs
  with 0 fill and no declared NoData.
- **Sentinel-2 −1000 DN offset** applied from metadata, or only when every band's values lie in
  the offset DN window (Browser exports are harmonised or rescaled and are left alone).
- **Edge-based Otsu** (Donchyts et al. 2016) seeded at the physical threshold (0; −16 dB VV;
  −22 dB VH) as the default — chosen on the 446 Sen1Floods11 chips (CSI 0.61 S2, 0.45 S1 vs
  0.46 / 0.31 for tile-based); tile-based (Martinis et al. 2009) and global Otsu as options;
  a 5 × 5 speckle filter for SAR. Separability η (single Gaussian = 2/π),
  the near-optimal threshold band, a flat-maximum fix (middle of an empty-bin gap) and a
  **plausibility guard** that refuses an automatic threshold outside the range where water
  separates (NDWI/MNDWI −0.3…0.6; VV −26…−10 dB; VH −32…−16 dB).
- **NDWI + confident MNDWI** as the automatic Sentinel-2 / Landsat index (NDWI water, or MNDWI >
  max(threshold, 0.3)): Sen1Floods11 CSI 0.74 with an unbiased area (1.01), against 0.61 / bias
  1.49 for MNDWI alone.
- **Interior depth statistics** (waterline ring excluded) beside the all-cell ones in the report.
- **Permanent water** from a pre-event image, a raster (ESA WorldCover class 80, JRC occurrence
  ≥ 50 %, or given values) or polygons.
- **Flood-trace mode** (pre/post NDVI loss) for floods that drained before the overpass, with
  bare-soil index to split inundation from erosion / deposition evidence.
- **Connectivity filter**: keep only flooding connected to a river, reach or road layer.
- **Water-surface engine** (FwDET boundary method): waterline only against valid dry ground,
  robust edge-outlier screening (steep ground protected), inverse-distance surface from the
  edge (default, chosen by benchmark) or nearest-edge allocation by jump flooding in NumPy
  (exact; schedule bounded with GDAL ComputeProximity), slope-aware smoothing; HAND method
  (depth = edge HAND − HAND).
- **Uncertainty**: evidence classes (observed water, trace-inundation, trace-erosion/deposition,
  steep flow path); Monte Carlo ensemble with correlated DEM error (presets from the DEM file
  name), a water-surface error from a blocked cross-validation of the waterline,
  threshold-band and edge perturbation, extra terrain error in eroded cells → depth
  P10/P50/P90 and flood probability; coarsened automatically above 2 Mcells.
- **Compare flood extents** (CSI, hit rate, false-alarm ratio, bias, F1, agreement raster).
- **HTML run report** and `run.json`.
- Automatic grid alignment: geographic DEMs run on the WGS 84 / UTM grid; images in any CRS are
  warped; masks move between grids by area fraction.
- Tests: 7 pure suites (120 checks) and a QGIS smoke test (32 checks) on a synthetic site with a
  known answer; GitHub Actions; Bandit clean.
- Benchmarks (`benchmarks/`, not in the zip): Sen1Floods11 classification; depth recovery on real
  DEMs with imposed water surfaces.

### Changed
- Stage estimation: the per-pixel Python IDW over the whole DTM (minutes to hours) is replaced
  by whole-array operations over the flood only (seconds).
- Cleanup no longer fills dry holes by default (islands, roads and buildings are kept); water
  patch removal and hole filling are separate settings and are reported.
- Licence headers: GPL-3.0-or-later throughout (as in 0.3).

### Fixed
- `estimate_stage_dem_boundary` crashed on every input (`QgsGeometry.boundary()` does not exist).
- Image, NoData and AOI edges were sampled as the waterline.
- `compute_flood_depth` refused memory polygon layers.
- The About dialog reported version 0.1.0; metadata had no icon, tracker or provider flag.

## [0.3.0] — ChatGPT prototype
Automatic NDWI/MNDWI Otsu classification, sieve cleanup, supervised centroid classification,
DEM-boundary IDW stage, depth from a water-surface raster or a constant stage.
