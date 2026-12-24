# FloodDepth 0.8.0 — technical documentation

This document describes what FloodDepth computes, every decision it takes
automatically, the uncertainty model, how it was validated, and where it
should not be trusted. The README is the short version.

Contents

1. Workflow
2. Inputs and band recognition
3. Water classification
4. Permanent water, cloud and connectivity
5. Flood-trace mode (receded floods, erosion and deposition)
6. Water surface and depth
7. Uncertainty
8. Outputs
9. Validation
10. Limitations and good practice
11. Implementation notes
12. References

---

## 1. Workflow

```
image file(s) ──► band recognition ──► water index ──► threshold ──► cleanup ─┐
pre-event image / WorldCover / JRC / polygons ──► permanent water ────────────┤
                                                                             ▼
DEM ──► analysis grid (projected) ◄── flood extent (from the image or polygons)
                     │
                     ├─► waterline cells ─► outlier screen ─► water surface ─► depth
                     ├─► evidence classes (observed water / trace / erosion / steep)
                     └─► Monte Carlo ensemble ─► depth P10 / P50 / P90, flood probability
                                                                             ▼
                                                     report.html, run.json, rasters, GeoPackage
```

*Quick flood depth* runs all of it. The step-by-step tools expose each part for
the Graphical Modeler: (1) classify, (1b) supervised classification, (2) water
surface and depth from an extent, (3) depth from a known surface or level, and
the extent comparison.

## 2. Inputs and band recognition

**Files as downloaded.** The image input accepts one or more rasters. The core
(`core/sensors.py`) assigns roles (blue, green, red, NIR, SWIR1, SWIR2, VV, VH)
in this order of evidence:

1. Band numbers given by the user (advanced parameters) — always win.
2. One file per band: the band code in the file name — `…_B03_(Raw).tiff`
   (Copernicus / EO Browser), `…_B03_10m.jp2` (SAFE), `….B03.tif` (HLS),
   `…_SR_B3.TIF` (Landsat). The sensor family decides the table: Landsat 8/9
   B3 = green, B5 = NIR, B6 = SWIR1; Landsat 4–7 B2 = green, B4 = NIR, B5 =
   SWIR1; Sentinel-2 B03, B08 (B8A if B08 is absent), B11.
3. Band metadata: wavelength (nm or µm), `BANDNAME`, or descriptions such as
   "Green", "NIR", "SWIR1", "B3", "VV".
4. A 12- or 13-band file *named* as Sentinel-2 (L2A without B10 / L1C).
5. The Browser **False color** composite: channels are 2.5 × (B08, B04, B03),
   so NDWI is computed from channels 3 and 1 (same gain; saturated pixels are
   less reliable).

FloodDepth never guesses a band order from the band count alone. True-colour
images and rendered Sentinel-1 visualisations ("Enhanced visualization", "RGB
ratio") are refused with an explanation: their colours are display choices,
not reflectance or backscatter, and on the Nyando 6 May 2024 scene a
brightness rule classified 67 % of the image (including the black no-data
margin) as water.

**NoData.** Every reader masks: the declared NoData value, non-finite values,
undeclared float sentinels (|v| > 1e30, e.g. −3.4028e38 in GLO-30 HAND clips),
an alpha / data-mask band (declared, or the last band of a 2- or 4-band integer
raster holding only 0 and 255 — the Browser "Raw" layout), and for DEMs, exact
zeros when no NoData is declared, they cover > 0.5 % of the grid and every
other value is above 50 (a clip with 0 fill).

**Sentinel-2 offset.** Since processing baseline 04.00 (25 January 2022) L2A
digital numbers are reflectance × 10 000 + 1 000. The −1 000 offset is applied
when the file metadata declares `BOA_ADD_OFFSET`, or when the data show it:
every water-index band has its 1st percentile ≥ 1 000 and its 99th ≤ 12 000.
Browser exports are harmonised (float or byte) or rescaled (uint16 =
reflectance × 65 535, as in the Buulo Gaduud–Afmadow 3 Dec 2023 scene) and are
left alone; an offset applied to them would bias MNDWI.

**Analysis grid.** Imagery is classified on its own grid. Depth is computed on
one projected grid: a projected DEM's own lattice (cells are never shifted),
cut to the image or extent; a geographic DEM (Copernicus, HAND) on the WGS 84 /
UTM zone of the area at the DEM's resolution in metres. Masks move between
grids by area fraction (≥ 0.5 = water by default).

**Windowed reads.** Every raster (DEM, HAND, permanent water, image bands) is
read only over the window that covers the grid it is warped to, plus two
cells, so a national tile costs no more than a clip. With an area of interest
the image is cropped to the area plus half its size on each side (enough
context for the automatic threshold).

**DEM tiles.** Several DEM files are combined with `gdal.BuildVRT` in
`/vsimem` (nothing is copied). Tiles are grouped by CRS; the group covering
the analysis extent best is used (ties: the UTM zone of the extent centre). The
Google GEM 15 m DTM ships Kenya in four UTM zones (EPSG 32636, 32637, 32736,
32737) with undeclared NaN NoData; NaN is NoData for every reader.

**DEM check.** On the analysis grid (central 4 Mcells): rows or columns that
repeat their neighbour over ≥ 99 % of their cells (≥ 0.2 % of rows or columns:
nearest-neighbour resampling upstream), and the elevation storage step against
the median change per cell on the flood (whole-metre steps on flat ground round
the edge levels). The checks follow QEHT's DEM audit. *Prepare DEM* runs them on
its output. No depression filling is done anywhere: it would raise the ground
under ponded water.

**Memory.** The run needs about 64 bytes per analysis cell (measured: 15 m vs
30 m runs of the same Nyando scene). Before the DEM is read the estimate is
compared with the free memory: a warning above half of it, a refusal with
advice above 90 %.

## 3. Water classification

**Index.** NDWI = (green − NIR) / (green + NIR) (McFeeters 1996) and MNDWI =
(green − SWIR1) / (green + SWIR1) (Xu 2006). With green, NIR and SWIR1 the
automatic choice is **NDWI + confident MNDWI**: water where NDWI is above its
threshold, plus where MNDWI is above max(its threshold, 0.3). MNDWI catches
turbid and shallow flood water that NDWI misses, but alone it over-maps wet
soil and bright built-up surfaces (area bias 1.49 on Sen1Floods11); only its
confident part is added (area bias 1.01, § 9.2). With green and NIR only:
NDWI; with green and SWIR1 only: MNDWI. Sentinel-1 VV (else VH) in dB, water =
dark, after a 5 × 5 boxcar mean in linear power (speckle).

**Threshold — edge-based Otsu (default).** Following Donchyts et al. (2016):
classify with the physical threshold (0 for NDWI / MNDWI, −16 dB for VV,
−22 dB for VH), take the pixels within two cells of the resulting water / land
edges — a sample in which both classes are present in similar numbers — and
apply Otsu (1979) to that sample only. When one class is absent or the edge is
shorter than 200 pixels, the physical threshold is kept and the report says
so. Tile-based Otsu (Martinis et al. 2009; mixed tiles pooled) and global Otsu
remain as options. The choice of default is empirical (§ 9.2): on the 446
Sen1Floods11 chips edge-based Otsu scored the highest CSI; tile-based Otsu
split land classes on scenes with little water.

**Separability.** Otsu's η = σ²between / σ²total (0–1) is reported. A single
Gaussian population gives η = 2/π ≈ 0.64 (verified in `tests/test_classify.py`),
so FloodDepth calls η ≥ 0.75 *good*, 0.65–0.75 *moderate* and warns below 0.65.
Otsu's maximum can be flat when bins between the classes are empty (8-bit
data); the middle of the flat maximum is used, not its first edge.

**Threshold band.** The thresholds whose between-class variance is ≥ 95 % of
the maximum form the *near-optimal band*: the range over which the split is
almost equally good. It is reported and drives the extent part of the
uncertainty.

**Plausibility guard.** An automatic threshold outside the range where open
water separates — NDWI / MNDWI −0.3 to 0.6 (reflectance data), VV −26 to
−10 dB, VH −32 to −16 dB — is refused, as is a scene where less than 0.05 % of
pixels fall on the water side. The message explains the likely cause (no water
at that date; cloud) and points to flood-trace mode. The 12 May 2024 Mai Mahiu
image is the reference case: the 0.3 Otsu reported 7.5 % "water" in a scene
with none.

**Cleanup.** Water patches smaller than *N* image cells (default 10) are
removed. Dry holes are filled only when asked (default 0 — islands, roads and
buildings are kept). Holes touching NoData or the grid edge are never filled.
Both counts are reported. Connected components are labelled with
`gdal.Polygonize` + `gdal.RasterizeLayer` (C++), so no SciPy is needed.

**Supervised (tool 1b).** For RGB, drone and aerial images: a standardised
two-class nearest-centroid model from water and non-water training polygons.

**Algal blooms.** A bloom or floating scum raises NIR above green, so NDWI
calls the water land while SWIR1 stays as dark as water. After the threshold,
water is grown from the mapped water into connected cells with MNDWI > 0 and
SWIR1 reflectance < 0.04 (`BLOOM_SWIR_MAX`; vegetation and soil are above
0.1), away from cloud. On Sen1Floods11 the pooled CSI is 0.7586 with the rule
and 0.7587 without (0.7578 with 0.05), so it costs nothing where there is no
bloom. The share it adds is reported, with a note above 0.2 %.

**Mask values.** 1 flood water, 2 permanent water, 0 dry, 255 NoData.

## 4. Permanent water, cloud and connectivity

* **Pre-event image** (any supported product): classified the same way; its
  water is permanent water.
* **Permanent-water raster**: *auto* recognises ESA WorldCover (all values are
  WorldCover codes → class 80) and JRC Global Surface Water occurrence (values
  0–100 with many levels → ≥ 50 %); otherwise any value > 0; or give class
  values (`80,90`) or a threshold (`>=75`).
* **Permanent-water polygons.**

Permanent water is not flood (no depth is reported there), and the edge
between flood and permanent water is **not** a waterline (§ 6).

**Cloud.** Pixels whose blue reflectance exceeds 0.25 (approximate scale from
the data type) are masked and the mask is grown by two cells; cloud edges are
not waterlines. Shadows are not detected — check the image.

**Connectivity.** *Keep only flooding connected to these features* keeps the
flood regions that touch a river, reach or road layer (within a buffer). On
Mai Mahiu it removes crop-change and cloud patches unrelated to the flood path.

## 5. Flood-trace mode (receded floods, erosion and deposition)

Flash floods and debris flows drain within hours, so the optical image after
the event shows the damage, not the water. Flood-trace mode classifies the
NDVI loss between a pre- and a post-event image (dNDVI = NDVI_post − NDVI_pre,
tile-based Otsu, water side = loss). With the SWIR1, red, NIR and blue bands
the trace is split by the bare-soil index BSI = ((SWIR1 + red) − (NIR + blue))
/ ((SWIR1 + red) + (NIR + blue)) (Rikimaru et al. 2002) of the post-event image:

* BSI ≤ 0 — vegetation damaged but present: **inundation**;
* BSI > 0 — bare soil or fresh sediment: **erosion / deposition**.

A trace is not a water extent. Where the ground was scoured the pre-event DEM
no longer describes it, and the trace edge is the erosion width, not the water
width; depths there are indicative and carry extra terrain uncertainty (§ 7).

## 6. Water surface and depth

FloodDepth estimates the water-surface elevation (WSE) from the terrain along
the flood edge — the boundary method of FwDET (Cohen et al. 2018, 2019) — with
these refinements:

1. **Waterline cells** are flood cells with at least one 4-neighbour that is
   valid dry ground. Edges against NoData, the grid edge, cloud, or permanent
   water are not used: the extent stops there for reasons unrelated to the
   water level.
2. **Edge outliers.** Each waterline elevation is compared with the mean of the
   other waterline cells within 10 cells; values more than 3 robust SD (1.4826 ×
   MAD) and more than 0.5 m away are dropped (embankments, buildings, canopy
   in a DSM). Waterline cells on ground steeper than 10 % are never dropped: on
   an escarpment edge elevations change by metres per cell for real. (Without
   this protection the Mai Mahiu trace produced 130 m "depths".)
3. **Edge water level.** The waterline lies somewhere between the last wet
   cell and the first dry one, so the water level at a waterline cell is
   placed halfway up the step from its ground to the lowest dry 4-neighbour,
   lifted by at most 1 m. Taking the wet cell's own ground (depth 0 at the
   edge, as in FwDET) always underestimates; the halfway step cuts the
   flat-floodplain underestimate by 40–80 % (§ 9.3). The cap keeps a cliff,
   bank or embankment from lifting the surface. Set the share to 0 for the
   FwDET convention.
4. **Surface.** The kept edge water levels are interpolated over the flood by
   inverse distance (`gdal.FillNodata`, C++) — the default — or allocated from
   the nearest waterline cell (FwDET v1; exact Euclidean allocation by jump
   flooding in NumPy, schedule bounded with `gdal.ComputeProximity`). The
   default is empirical (§ 9.3): inverse distance was as good or better in
   every benchmark scenario.
5. **Smoothing.** A focal mean (radius 2 cells) over flood cells, applied only
   where it changes the surface by less than 0.5 m, so it never averages across
   an escarpment or gully.
6. **Depth** = WSE − DEM inside the extent. Cells where the ground is above the
   surface get depth 0 and are counted (reported share).

**HAND method.** The same procedure applied to a HAND raster gives the water
height above the drainage at the edge, and depth = edge HAND − HAND. HAND
values inside the extent are heights above the channel, not water depths;
reading them as depths inverts the result (highest "depth" at the flood edge).

**Constant level / known surface.** depth = level − DEM (bathtub) or WSE raster
− DEM, on the DEM grid, optionally limited to an extent.

All steps are whole-array NumPy or GDAL calls over the flood's bounding box.
The 0.3 per-pixel IDW took 19 s for 0.36 Mcells; the Nyando 30 m scene (2
Mcells, 71 km² of flood) now takes seconds for the surface and under a minute
including a 50-member ensemble (about 80 s of it).

## 7. Uncertainty

### 7.1 Evidence classes (`evidence.tif`)

| Code | Evidence | Meaning |
|---|---|---|
| 1 | observed water | water in the image at the overpass (ponding, standing flood) |
| 2 | trace — inundation | vegetation lost, still vegetated: water passed |
| 3 | trace — erosion / deposition | bare soil or sediment after the event: scour, deposition; DEM outdated |
| 4 | steep flow path | slope > 10 %: water flowed, did not pond |
| 5 | doubtful — ground above the water surface | a mapped flood cell whose ground is above the estimated surface (depth 0): wet soil, crops or vegetation classed as water, a DSM artefact, or a surface too low there. Replaces classes 0–2 (not 3 or 4); pink on the report's depth map |
| 0 | extent from polygons | the user's layer |

### 7.2 Monte Carlo ensemble

Each member (default 50, seed 42 — reproducible; § 9.6 shows why 20 was too
few) re-runs the surface and the depth with:

* **DEM error**: a Gaussian random field, SD σ_DEM, Gaussian correlation length
  150 m (FFT filter, scaled to its theoretical SD so that σ holds at every
  cell even when the window is smaller than the correlation length). σ_DEM is taken from the DEM file name when it names a
  product — LiDAR / drone 0.15 m, FABDEM 1.5 m, Copernicus GLO-30 and TanDEM-X
  2.0 m, ALOS AW3D30 2.5 m, SRTM 4.0 m — otherwise 2.0 m with a warning; it can
  be set.
* **Extra terrain error** (default 1 m, independent) in erosion / deposition
  cells.
* **Water-surface (method) error**: estimated from the data by a spatially
  blocked cross-validation of the waterline. Edge cells are held out in square
  blocks twice the median flood-cell distance to the edge (so a held-out cell
  is predicted from about as far as an interior cell), predicted from the rest,
  and the robust SD of the residuals is applied as a correlated field. It
  measures how far the real surface departs from what the edge can tell, which
  the DEM term does not cover; without it the P10–P90 band covered only 33–65 %
  of the true depths in the DEM benchmark (§ 9.3).
* **Extent**: for image extents the classification threshold is drawn across
  the near-optimal band and the area-fraction cut-off (image → analysis grid)
  in [0.3, 0.7]; for polygons the edge is shifted by −1, 0 or +1 cell (±2 in
  trace mode). Connectivity to the reference features is re-applied.

Members are independent (one random stream each, drawn from the seed up front)
and run in a thread pool — GDAL, NumPy and SciPy release Python's lock in the
heavy calls — so the result does not depend on the number of threads
(CPU count − 1, at most 8; `FLOODDEPTH_THREADS` overrides).

Outputs: `flood_probability.tif` (share of members flooded), `depth_p10.tif`,
`depth_p50.tif`, `depth_p90.tif` (a dry member counts as 0 m) and the P10 / P50
/ P90 of area, mean depth and volume, each over the members (one value per
member, then its percentiles; the per-member values are in `run.json`).
`ensemble_members.npz` keeps every member's wet mask (bits) and depth (cm,
uint16), with the window, the coarsening factor and the seed, so that exposure
can be counted member by member (§ 8.2). Windows above 2 Mcells are computed on a
coarser grid (factor reported); the bands do not need full resolution.

`run.json` also records the software (FloodDepth, Python, NumPy, GDAL, SciPy,
QGIS) and the machine (platform, CPU, cores, RAM) under `environment`, and the
analysis grid (bounds, cell, CRS) under `analysis_grid`.

The bands cover DEM error, extent and threshold choice, and the surface error
the edge can reveal. They do not cover a systematic bias of the method (§ 9.3,
§ 9.6: channel-type floods) or the image timing. They need not be centred on
`depth.tif`: depths are cut at zero, so where the DEM error is larger than the
depth (a shallow sheet) the members' errors add more water than they remove and
the band sits above the best estimate. The report warns when the best-estimate
volume falls outside the ensemble's P10–P90 (Nyando, § 9.4).

## 8. Outputs

| File | Content |
|---|---|
| `depth.tif` | flood depth (m), NoData outside the flood |
| `wse.tif` | water-surface elevation (DEM method) or water height above drainage (HAND) |
| `evidence.tif` | evidence class (§ 7.1), palette |
| `depth_p10/p50/p90.tif`, `flood_probability.tif` | ensemble results |
| `water_mask.tif` | classification on the image grid, palette |
| `flood_extent.gpkg` | `flood_extent` polygons (area_m2), `waterline` points (used / dropped, z, surface) |
| `report.html` | decisions, warnings, statistics, maps, limitations |
| `scene3d.html` | interactive 3D scene (WebGL 2, offline): terrain draped with the image, water by depth, mud and debris (evidence class 3) as a separate surface, flood edge, reference lines; terrain block-averaged to at most 600 000 vertices per surface (`core/scene3d.py`, viewer from the LandXML Road & Terrain GIS Tools) |
| `run.json` | everything in the report, machine-readable, incl. run time by stage (`timings`) |

The report prints on A4 portrait (about four pages).

### 8.1 Several dates (*Flood depth over time*)

The image files of several dates are grouped by the acquisition date in their
names (YYYY-MM-DD, YYYY_MM_DD or YYYYMMDD) and each date runs the quick
workflow in its own sub-folder with the same DEM, permanent water, area of
interest and settings. A date that fails (no water, refused threshold) is
reported and skipped. The per-date grids share the DEM lattice, so they are
combined without resampling on their union:

| File | Content |
|---|---|
| `max_depth.tif` | deepest water seen at each cell on any mapped date (m) |
| `dates_flooded.tif` | number of dates each cell was flooded |
| `first_date_flooded.tif` | first date flooded (1 = first date; dates in the file tags) |
| `series.csv`, `series.html` | area, depth, volume (with P10–P90), sensor / index and cloud per date; charts spaced by time; the maximum-depth map |

Dates are comparable only when they cover the same ground (give an area of
interest) and use the same kind of sensor: Sentinel-1 maps less of a shallow
flood among crops than Sentinel-2, and a rendered 'False color' image allows
NDWI only; the summary warns when the dates mix them. The maximum depth is the
deepest water *seen*, not the peak, which may fall between overpasses.

### 8.2 Exposure and KMZ (*Exposure*, *Export to Google Earth (KMZ)*)

`core/exposure.py` samples a run's `depth.tif` (and, when present, `depth_p10.tif`,
`depth_p90.tif` and `flood_probability.tif` from the same folder) under:

- **polygons** (buildings): every cell the footprint touches (GDAL `ALL_TOUCHED`,
  feature ids burnt into one raster); a footprint that keeps no cell because a
  neighbour in the same cell was burnt last is sampled at its centroid. The
  feature depth is the deepest touched cell, with the mean as well;
- **points** (places, building points): the cell under the point;
- **lines** (roads): pieces of at most half a cell, sampled at their middle and
  measured in metres (in the UTM zone of the grid centre when the grid is in
  degrees).

A feature is flooded when any cell under it is flooded or, with *minimum share*
set, when at least that share of its footprint is (`fd_wetshr` holds the share).

When the run kept `ensemble_members.npz`, every feature is tested in every
member with the same rule: `fd_p_exp` is the share of members in which it is
flooded, the counts by depth class are made in each member, and the report
gives their P10 / P50 / P90 over the members; the expected count is the sum of
`fd_p_exp` (roads: the mean flooded length). This is the probability that the
feature is flooded, not the probability of its wettest cell: a footprint wet in
different members on different cells has a higher probability than any of its
cells. Without the members file, counts are repeated with the P10 and P90
rasters (cell-wise percentiles: a bracket on the spread, not percentiles of the
count) and the expected count is the sum of each feature's highest cell
probability, a lower bound. 505,757 Open Buildings footprints over Nyando take
about 25 s.

`core/kmz.py` writes KML 2.2 in a zip: depth classes polygonised from the depth
raster (simplified to half a cell, filled with the run's depth ramp), the
`flood_extent` outline, optional places sampled as above, and the depth raster
as a PNG ground overlay in EPSG:4326 (hidden by default).

The 3D viewer's **rising water** draws one horizontal level over the terrain
mesh in its own shader, coloured by level minus ground and discarded where the
ground is above it (a constant-stage "bathtub", like *Depth from a constant
level*). The slider spans the lowest ground to 1 m above the 95th percentile of
the mapped water levels. With **connected** levels (the default) each terrain
vertex also carries its fill level (below), reduced to the mesh by the block
minimum, and a vertex is wet only when the level reaches its fill level: the
water spreads from the mapped flood or the water body over the terrain and a
hollow behind higher ground stays dry until the level tops it. Named levels
(a lake run's levels and spill, a series' dates) are stops on the slider. The
**P90 shell** is the ground plus the P90 depth where the P90 depth exceeds
2 cm, block-averaged like the water.

### 8.3 Lakes and reservoirs (*Lake and reservoir levels*, *Lake level from mapped extents*)

`core/lake.py`. The **fill level** W of a cell is the lowest still-water level
at which water from the water body reaches it: W = max(z, min over the
neighbours of W), from W = z on the water body (a minimax priority-flood,
solved by frontier relaxation in NumPy, capped at the highest level asked for;
about 0.5 s for 2.3 million cells). The extent at level L is W ≤ L; area and
volume at every level come from one sort of W (volume = the sum of L − z over
the cells with W ≤ L, or L − bed where a bathymetry is given). Barriers are
burnt into z at their crest level before the fill (a wall without one).

A **spill** to a target (another lake, a valley, the edge of the area) is the
lowest level at which the target's cells get a finite W. The sill is a cell
whose ground is within 5 mm of that level and which touches both the side
filled from the water body and the target's side (on a flat pass, the edge of
the pass on the water body's side); volumes and areas
to the spill are taken just below it, since past it the two bodies act as one.
Levels above the first spill are flagged. With *spill levels under DEM error* (default 20
members in the tool), each member adds a correlated DEM error field (§ 7.2) and
refills from the water body; the report gives each spill level's P10–P90. A sill
level carries the full DEM error, and the error also shifts it, in a direction set
by the shape of the pass. Over a broad crest the water finds the lowest of many
noisy paths, so the members fall below the error-free level; along a long, narrow
channel the water must clear the highest of many noisy cells in a row, so they
rise above it (`tests/test_lake.py` checks both on synthetic passes). Read the
P10–P90 as the spread, not as a band centred on the error-free level. Buildings, roads and places get the
lowest W under them (the level at which they first flood).

`core/lake_series.py`. For each dated extent the **shoreline level** is the
median of the midpoints between each water cell on the waterline and its dry
neighbour (P10-P90 reported); cells against NoData or the area's edge are left
out, NoData in an extent raster (cloud, no image) included: it is unknown, not dry. The **area-matched level** inverts the DEM's level-area curve, computed
from the smallest extent. Dates whose shoreline lies within 0.5 m of the DEM's
own flat water surface (the lake on the DEM's acquisition date: the most
common 0.1 m height bin under the smallest extent, when it holds 20 % of it) are flagged, as are dates
where the two levels differ by more than 1 m; both are left out of the
**altimetry offset**, the median of altimetry minus shoreline level over dates
matched within 10 days. Altimetry is read from the C3S lake water level netCDF
(netCDF4, else GDAL's multidimensional API) or a CSV whose delimiter is taken
from its header line.

**Level ensemble.** Each of 50 members (seed 42) adds one correlated DEM error
field (σ from the DEM name as in § 7.2, 150 m correlation) and re-reads every
date's shoreline level on it; one field serves all dates of a member, as one DEM
serves the whole series. The report gives each level's P10–P90 under DEM error
and the P10–P90 of its change since the first date, which keeps only the part
of the error that differs between the two shorelines. A constant offset of the
whole DEM (datum, bias) is not included: it moves every level alike and cancels
in changes; the altimetry offset measures it.

These are still-water estimates: no inflow, outflow, evaporation or wind set-up,
and a radar or photogrammetric DEM holds no information below the water surface
it was made at.

### 8.4 Civil 3D and observed marks

`core/civil3d.py` builds adaptive TINs with `core/dem_tin.py` (from the LandXML
Road & Terrain GIS Tools plugin): the DEM is refined where a plane fit departs
by more than the tolerance, within a triangle budget. LandXML 1.2 surfaces and
plan features are written northing-first with the Civil 3D feature-line code;
the DXF is R12 (POLYLINE 3D, 3DFACE, TEXT) with CRLF line ends.

`core/marks.py` samples `wse.tif`, `depth.tif` and `depth_p10/p90.tif` at each
mark, or at the nearest flooded cell within the search radius when the mark's
cell is dry. Error = run minus observed (level, or depth when only a depth is
given); an observed level becomes an observed depth with the run's ground
(run level minus run depth) for the P10-P90 check.

## 9. Validation

Three kinds of evidence, each reproducible from the repository (`tests/`,
`benchmarks/`; results in `docs/validation/`). No published report was used as
ground truth.

### 9.1 Synthetic site with a known answer (`tests/`)

A 9 km valley on a 30 m DEM (UTM 36S) with a sloping water surface 2 m above
the channel, a permanent lake, a NoData strip, and Sentinel-2 "Raw" bands
written the way the Copernicus Browser exports them (one 8-bit file per band
with an alpha band, EPSG:4326). Through real QGIS Processing
(`tests/qgis_smoke.py`, QGIS 3.34.4): depth bias −0.03 m, MAE 0.03 m;
classification CSI 0.94 (automatic and supervised); the lake gets no depth;
P10 ≤ P50 ≤ P90 everywhere. The same scene drained of water and stripped of
vegetation is refused in water mode and recovered in flood-trace mode (MAE
0.02 m, bare sediment classed as erosion / deposition). 7 pure suites, 120
checks; QGIS smoke test, 32 checks.

### 9.2 Classification — Sen1Floods11 (446 hand-labelled chips)

Bonafilia et al. (2020): 512 × 512 chips at 10 m from 11 flood events
(Bolivia, Ghana, India, Mekong, Nigeria, Pakistan, Paraguay, Somalia, Spain,
Sri Lanka, USA), Sentinel-2 L1C and Sentinel-1 (VV, VH dB), labels 1 water /
0 not water / −1 no data. Every chip goes through `imagery.classify_image` as
in the plugin; the automatic configurations give no band numbers (bands are
recognised from the chips' descriptions). A refusal (no water, implausible
threshold, too few cloud-free pixels to choose one) is scored as "no water
mapped". Scores pooled over all chips (`benchmarks/sen1floods11.py`, FloodDepth
0.8; `docs/validation/sen1floods11_results.json`):

| Configuration | CSI | F1 | Hit rate | False-alarm ratio | Area bias | Refused (with > 5 % water) |
|---|---|---|---|---|---|---|
| **S2 automatic: NDWI + confident MNDWI, edge Otsu** | **0.759** | **0.863** | 0.823 | 0.093 | 0.91 | 96 (4) |
| S2 NDWI, edge Otsu | 0.725 | 0.840 | 0.767 | 0.070 | 0.82 | 100 (5) |
| S2 MNDWI, edge Otsu | 0.662 | 0.797 | 0.922 | 0.299 | 1.31 | 46 (2) |
| S2 MNDWI, tile Otsu | 0.674 | 0.805 | 0.815 | 0.204 | 1.02 | 31 (1) |
| S2 MNDWI, global Otsu | 0.633 | 0.775 | 0.808 | 0.255 | 1.09 | 31 (1) |
| **S1 automatic: VV, speckle 5 × 5, edge Otsu** | **0.447** | 0.618 | 0.509 | 0.215 | 0.65 | 73 (8) |
| S1 VV, tile Otsu | 0.332 | 0.499 | 0.613 | 0.579 | 1.46 | 177 (27) |
| S1 VV, global Otsu | 0.301 | 0.462 | 0.641 | 0.639 | 1.77 | 189 (33) |

All Sentinel-2 rows include the SWIR1 guard (B11 reflectance above 0.15 is not
open water) and the cloud-shadow rule, both added after 0.4.1. Before them
(0.4.1) the automatic configuration scored CSI 0.737 (F1 0.849, false-alarm
ratio 0.157, area bias 1.01); the README's "0.76" is the current 0.759.

By event (automatic configurations):

| Event | S2 CSI | S2 hit | S2 FAR | S1 CSI |
|---|---|---|---|---|
| Bolivia | 0.79 | 0.92 | 0.15 | 0.50 |
| Ghana | 0.61 | 0.63 | 0.06 | 0.33 |
| India | 0.73 | 0.82 | 0.13 | 0.47 |
| Mekong | 0.93 | 0.96 | 0.03 | 0.74 |
| Nigeria | 0.89 | 0.91 | 0.03 | 0.53 |
| Pakistan | 0.39 | 0.50 | 0.37 | 0.26 |
| Paraguay | 0.57 | 0.62 | 0.14 | 0.40 |
| Somalia | 0.64 | 0.77 | 0.21 | 0.15 |
| Spain | 0.84 | 0.89 | 0.07 | 0.63 |
| Sri Lanka | 0.85 | 0.89 | 0.05 | 0.19 |
| USA | 0.79 | 0.84 | 0.07 | 0.36 |

**Tuned on the test chips, then held out.** Three Sentinel-2 settings were chosen
on these 446 chips: the confident-MNDWI level (0.3), the SWIR1 guard (0.15) and
the threshold certainty below which the shadow rule applies (η 0.65). Scoring
them on the chips they were chosen on flatters the result, so the last two were
re-chosen with each event held out in turn (`benchmarks/sen1floods11_holdout.py`;
guard 0.10 / 0.12 / 0.15 / 0.20 / 0.25 / off × shadow rule never / η < 0.65 /
always, picked by pooled CSI on the other 10 events, scored on the held-out one;
`docs/validation/sen1floods11_holdout.json`):

* every one of the 11 folds picks the same setting (guard 0.15, shadow rule
  off), so the choice does not depend on any single event;
* pooled over the held-out events: **CSI 0.761**, F1 0.865, hit rate 0.837,
  false-alarm ratio 0.106 — the same as in-sample;
* the shipped setting (shadow rule when η < 0.65) scores CSI 0.759: it gives
  up 0.003 of CSI for fewer false alarms (0.093 against 0.106) and a lower
  hit rate (0.823 against 0.837);
* across all 18 settings the pooled CSI ranges 0.737–0.761: the guard matters
  by about 0.02, the shadow rule by under 0.01.

The 0.3 confident-MNDWI level was not re-tested this way.

What this decided:

* **Edge-based Otsu** is the default for Sentinel-1 and for the NDWI part of
  Sentinel-2: per-chip Otsu on scenes with little water splits land classes
  (S1 tile Otsu false-alarm ratio 0.58).
* **NDWI + confident MNDWI** is the default index: MNDWI alone over-maps
  (area bias 1.31 — wet soil, bright built-up); NDWI alone under-maps (0.82).
  Adding the MNDWI pixels above max(threshold, 0.3) gives the highest CSI. Its
  area bias is 0.91 (9 % under-mapped, from 1.01 before the SWIR1 guard): the
  guard removes bright false water and some turbid or shallow true water. Too
  narrow an extent lowers the water surface, so depths are, if anything, low.
* The **plausibility guard** refused 96 S2 chips, of which 4 had more than
  5 % water: it refuses water-free (or cloud-covered) scenes, not flood scenes.
* **Sentinel-1** is the weaker path (CSI 0.45; hit rate 0.51 — flooded
  vegetation and urban flooding are not dark in VV). For context, an Otsu
  baseline of IoU 0.546 is reported for the Sen1Floods11 *test split*
  (Bonafilia et al. 2020, as tabulated by Garg et al. 2023); that figure uses a
  different subset and averaging and is not directly comparable with the
  pooled score here. Prefer optical imagery when it is cloud-free.

### 9.3 Depth — known water surfaces on real DEMs (`benchmarks/dem_recovery.py`)

The engine is given only an extent and a DEM; the true depth is known because
the water surface is imposed:

* **valley trend** — the DEM smoothed over 1.5 km plus an offset flooding 10 %
  or 25 % of the area (a stress test with deep water);
* **HAND** — water h = 1 m or 3 m above the drainage on GLO-30 HAND (Copernicus
  DEM, from the AWS open-data buckets): wet = HAND < h connected to the channel,
  depth = h − HAND.

Sites: Nyando / Kano plains (flat floodplain) and Mai Mahiu (escarpment,
gorge); DEMs: FABDEM, ALOS AW3D30 and TanDEM-X (from the project's national
mosaics) and Copernicus GLO-30. *Same DEM* isolates the method; *other DEM*
adds the DEM-choice error and tests the uncertainty band (P10–P90, 12 members).

Same DEM — mean absolute error and bias (m):

| Site | Scenario | True mean | Default (IDW, edge halfway, cap 1 m) | Edge at the wet cell (FwDET) | Nearest edge |
|---|---|---|---|---|---|
| Nyando | valley trend 10 % | 3.88 | 1.07 (+0.37) | 1.10 (+0.05) | 2.99 |
| Nyando | valley trend 25 % | 2.84 | 1.10 (+0.74) | 1.07 (+0.51) | 2.40 |
| Nyando | HAND 1 m | 0.67 | **0.24 (−0.06)** | 0.38 (−0.29) | 0.40 |
| Nyando | HAND 3 m | 2.26 | **0.70 (−0.52)** | 0.97 (−0.91) | 1.08 |
| Mai Mahiu | valley trend 10 % | 20.7 | 3.39 (−0.05) | 3.52 (−0.64) | 13.27 |
| Mai Mahiu | valley trend 25 % | 22.4 | 5.38 (+0.39) | 5.47 (−0.26) | 13.72 |
| Mai Mahiu | HAND 1 m | 0.59 | **0.51 (+0.09)** | 0.63 (−0.31) | 0.63 |
| Mai Mahiu | HAND 3 m | 1.73 | **1.10 (−0.81)** | 1.43 (−1.29) | 1.40 |

Other DEM (default settings) — share of true depths inside the ensemble
P10–P90:

| Site | Scenario | ALOS | TanDEM-X | other |
|---|---|---|---|---|
| Nyando | valley trend 10 % / 25 % | 87 % / 84 % | 82 % / 80 % | Copernicus 82 % / 81 % |
| Nyando | HAND 1 m / 3 m | 85 % / 80 % | 91 % / 85 % | FABDEM 66 % / 65 % |
| Mai Mahiu | valley trend 10 % / 25 % | 81 % / 85 % | 81 % / 84 % | Copernicus 96 % / 86 % |
| Mai Mahiu | HAND 1 m / 3 m | 86 % / 74 % | 89 % / 75 % | FABDEM 79 % / 60 % |

What this decided and shows:

* **Inverse distance** is the default: two to four times better than
  nearest-edge allocation where the water surface varies across a wide extent
  (valley trend), and as good or better in the HAND scenarios.
* **Edge water level halfway up the step (cap 1 m)** is the default: it lowers
  the error in 7 of 8 scenarios and cuts the flat-floodplain underestimate by
  40–80 % (Nyando HAND 3 m: bias −0.91 → −0.52 m; HAND 1 m: −0.29 → −0.06 m).
  The cost is a small overestimate in the Nyando valley-trend cases (+0.3 m).
  Uncapped, cliffs at Mai Mahiu inflated depths by 3 m.
* **Tried and dropped — a HAND-shaped surface.** HAND computed from the DEM
  (QEHT routing, streams ≥ 0.1 km²; r = 0.91–0.94 against ASF GLO-30 HAND) was
  used to interpolate the edge height above drainage instead of the edge
  elevation, chosen per flood region by cross-validation. It did not reduce the
  underestimate (Nyando HAND 3 m bias −0.91 m with either surface) and the
  cross-validation kept the elevation surface almost everywhere: the cause of
  the underestimate is where the waterline sits within the edge cells, not the
  shape of the surface.
* The **method-error term** (blocked cross-validation of the waterline) brings
  the P10–P90 coverage to about 77–95 % for valley-type floods (nominal 80 %).
* **Remaining bias — wide flat floodplains.** With water 3 m above the drainage
  over hundreds of km², depths are still about 0.5–0.8 m low and the band
  covers about 60–85 % of true depths. Treat depths of broad river-fed sheets as a
  lower estimate.
* **Coverage varies between ensembles.** The DEM errors are spatially
  correlated, so one 12-member ensemble is effectively a few independent
  samples: at Mai Mahiu the coverage of a case moved by up to ±12 points
  between random seeds (four seeds, 0.4.1 and the 0.4.2 ensemble alike). The
  ranges above are means over seeds; the depth error itself does not depend on
  the seed. In 0.4.2 each member has its own random stream and the noise field
  no longer wraps around the window edges; mean coverage was unchanged for
  valley floods and 5–8 points higher for HAND-type floods.

### 9.4 Case studies

Run with *Quick flood depth* at default settings except a 100-member ensemble
(seed 42), FloodDepth 0.8, `tools/guide/cases.py`; inputs are the project data
as downloaded (Copernicus Browser "Raw" bands, DEM clips, WorldCover). They are
demonstrations of behaviour, not accuracy assessments: there is no independent
depth measurement for these events. Ensemble ranges are P10–P90 over the
members.

| | Nyando, Kano plains (FABDEM) | Nyando (GEM 15 m DTM) | Mai Mahiu |
|---|---|---|---|
| Event / image | 5 May 2024, S2 L2A Raw (8-bit + alpha) | same | 29 Apr 2024 flash flood; S2 7 Apr / 12 May (float) |
| Mode, index | water; NDWI + confident MNDWI | same | flood trace (dNDVI), kept connected to the Main Reach |
| Threshold (η) | −0.214 (0.72) | same | −0.080 (0.51, low) |
| DEM (σ), cell | FABDEM (1.5 m), 30 m | GEM (2.0 m), 15 m | TanDEM-X (2.0 m), 31 m |
| Flooded area (ensemble) | 67.4 km² (60.5–85.9) | 63.5 km² (55.8–81.4) | 1.93 km² (1.2–3.3) |
| Mean depth, all / interior | 0.15 / 0.17 m | 0.33 / 0.40 m | 1.22 / 2.05 m |
| Interior median, P90 | 0.06, 0.37 m | 0.18, 1.08 m | 1.42, 4.68 m |
| Mean depth (ensemble) | 0.21–0.25 m | 0.40–0.50 m | 1.25–1.85 m |
| Volume (ensemble) | 10.3 Mm³ (13.3–20.4) | 21.1 Mm³ (23.0–35.7) | 2.36 Mm³ (1.5–5.8) |
| Method error (cross-validation) | 0.06 m | 0.41 m | 1.51 m |
| Evidence (km²) | observed water 48.2, doubtful 18.9, steep 0.3 | observed 40.1, doubtful 20.7, steep 2.8 | erosion / deposition 1.30, steep 0.51, inundation 0.10, doubtful 0.02 |
| Open Buildings flooded (ensemble; expected) | 1,910 (1,389–3,012; 2,108) | — | 166 (65–336; 192) |
| Run time (100 members, 2 cores) | 146 s | 222 s | 14 s |

*Nyando.* The mapped water is mostly a shallow sheet over the Ahero and West
Kano rice schemes and the fringes of the plains (interior median 0.06 m); the
coherent bodies along the Nyando reach and the south-west plains show
0.5–1.5 m. 19 km² of the extent is *doubtful* (ground above the estimated
surface: wet soil or crops classed as water, or a surface too low there); it is
kept in the area but has zero depth. The best-estimate depths and volume lie
**below** the ensemble band: depths are cut at zero, and with a DEM error (σ
1.5–2 m) far larger than the depth, the members' errors add more water than
they remove. The
band is a spread, not an interval around `depth.tif` (the report says so when
it happens). GEM gives about twice the depth of FABDEM over the same water
(§ 9.5: GEM's error here is close to the 30 m models'); neither has been
checked against measured depths. Without the permanent-water layer the 279 km²
of Winam Gulf were counted as flood with zero depth — a permanent-water source
is essential on lake shores.

*Mai Mahiu.* The post-event image shows no water and water mode refuses it.
Flood-trace mode maps the debris path from the culvert down through the town;
connectivity to the Main Reach drops unrelated change patches (crops, cloud).
Two thirds of the trace is bare soil or fresh sediment and a quarter lies on
ground steeper than 10 %. The ensemble flags it: the area varies 2.8-fold
across the threshold band (η 0.51), the method error is 1.5 m, and the deepest
cells (up to ~19 m) are in the incised gorge, where the trace edge is the gully
rim: an upper bound, not a water depth. Depth here is a geometric envelope of
the trace, not a water depth.

*Exposure.* Counted member by member (§ 8.2). With the cell-wise P10 / P90
rasters instead (0.7), the Nyando bracket was 62–5,657 buildings: each of
those rasters takes its extreme at every cell at once, which no single member
does, so the two counts bracket far more than the members' spread. Requiring a
quarter or half of the footprint flooded changes the counts by under 4 %: at
30 m most footprints lie in one or two cells.

The 0.6 Juba (Buulo Gaduud–Afmadow, Dec 2023) run is not repeated here; it
showed the uint16 × 65 535 rescale of Browser exports and the 2.0 m σ default
for an unnamed DEM.

### 9.4a Nyando against Copernicus GFM

The CEMS Global Flood Monitoring ensemble (Sentinel-1, public EODC STAC
collection `GFM`) for 6 May 2024 maps 6.6 km² of flood over the Nyando area,
with an exclusion mask over 1,140 km² (45 %) where SAR cannot see flooding
(vegetation, built-up land, radar shadow). Scored on GFM-visible cells, CSI is
low for every variant (0.05–0.10), because FloodDepth's Sentinel-2 extent holds
far more shallow water than GFM. 86 % of GFM's flood lies in FloodDepth's flood
or permanent water with the default index (88 % MNDWI-only). In a run with a
30 April pre-event image, half of it was labelled permanent, because the plain
was already flooding (GFM: 4.4 km² on 24 April). GFM's likelihood over the
default index's extra water is low (median 10 %), and MNDWI-only adds about
50 km² that GFM does not see as open water. The classifier was therefore left
unchanged. GFM cannot test the shallow water in vegetation either way.

### 9.5 Google GEM 15 m DTM (`benchmarks/dem_gem15.py`)

The truth of § 9.3 (valley-trend surface on FABDEM, 10 % and 25 % flooded),
depth estimated on ALOS, TanDEM-X and GEM warped to the same 30 m grid
(`docs/validation/dem_gem15.json`):

| Site, flooded | ALOS bias / MAE (m) | TanDEM-X bias / MAE (m) | GEM bias / MAE (m) |
|---|---|---|---|
| Nyando, 10 % | +0.46 / 1.23 | +0.62 / 1.24 | +0.38 / 1.23 |
| Nyando, 25 % | +0.76 / 1.21 | +0.95 / 1.27 | +0.82 / 1.36 |
| Mai Mahiu, 10 % | +0.89 / 4.08 | +0.80 / 3.92 | −0.16 / 3.79 |
| Mai Mahiu, 25 % | +1.06 / 6.01 | +0.92 / 5.84 | +0.14 / 5.56 |

GEM sits 3.2 m (Nyando) and 2.8 m (Mai Mahiu) above FABDEM on average (SD of
the difference 1.3 m and 3.8 m); a uniform offset does not change depths. Its
error in this test is close to the 30 m surface models'. The benefit of the
15 m cell (narrow channels, embankments) is not measured by a test whose truth
lives on a 30 m DEM. The GEM DEM-error preset is 2.0 m, as for GLO-30 and
TanDEM-X, pending an independent check.

### 9.6 Ensemble size and error model (`benchmarks/ensemble_stats.py`)

Controlled cases with a known answer on the Nyando box of § 9.3: the truth is
built on FABDEM — a *valley-trend* surface with 10 % of the box flooded (24.6
km², true mean depth 3.9 m, true volume about 95 Mm³) and a *channel* case,
water 2 m above the nearest valley-bottom cell (300–330 km², 3.6–3.7 m, about
1,130–1,180 Mm³). The engine gets the true extent and either the same DEM
(method error only) or the GEM 15 m DTM (method + DEM difference). Each
ensemble size was run with three seeds; *coverage* is the share of flooded
cells whose true depth lies inside the cell's P10–P90 band
(`docs/validation/ens_*.json`).

| Case | Members | Coverage | Mean band (m) | Volume P10 / P50 / P90 (Mm³) | Seed-to-seed SD of P50 volume (Mm³) |
|---|---|---|---|---|---|
| Valley, same DEM | 20 | 0.83 | 3.8 | 90 / 118 / 133 | 7.3 |
| | 50 | 0.88 | 4.0 | 88 / 109 / 132 | 1.9 |
| | 100 | 0.90 | 4.1 | 88 / 108 / 132 | 1.4 |
| | 200 | 0.90 | 4.1 | 88 / 107 / 131 | 1.3 |
| Valley, GEM | 20 | 0.93 | 6.0 | 44 / 119 / 136 | 7.6 |
| | 50 | 0.95 | 6.2 | 43 / 110 / 135 | 1.8 |
| | 200 | 0.96 | 6.3 | 42 / 109 / 133 | 2.1 |
| Channel, same DEM | 20 | 0.66 | 3.3 | 516 / 614 / 778 | 24 |
| | 50 | 0.69 | 3.5 | 518 / 627 / 780 | 26 |
| | 200 | 0.70 | 3.5 | 515 / 617 / 796 | 6.7 |
| Channel, GEM | 20 | 0.67 | 4.0 | 341 / 635 / 756 | 21 |
| | 50 | 0.70 | 4.2 | 338 / 651 / 764 | 32 |
| | 200 | 0.71 | 4.3 | 335 / 639 / 777 | 5.1 |

* **20 members are too few.** Coverage is 3–7 points lower than at 200, and
  the P50 volume moves by 4–6 % between seeds: the extent is drawn from a
  few discrete options, and with 20 members the median can fall on a
  different one. From 50 members the cell bands are within 1–2 points of
  their 200-member values; the volume median settles more slowly on large
  extents (channel case). The default is now 50; use 100 or more for
  published numbers, and quote the seed.
* **Valley-type floods:** the band covers 88–96 % of the true depths and the
  ensemble volume range contains the true volume (the P50 is about 13 % high).
* **Channel-type floods** (water a fixed height above the drainage, edges on
  side slopes): the band covers only about 70 %, and the estimated volume is
  about half the truth (P50 610–650 against 1,130–1,180 Mm³; P90 below the
  truth). Interpolating the surface from the edge underestimates this kind
  of flood, and the ensemble does not see that bias (§ 9.3; use HAND depth
  for it).

DEM error model, 50 members, seed 1 (coverage / mean band in m):

| Case | σ × 0.5 | σ preset | σ × 1.5 | σ × 2 | corr 50 m | corr 500 m | corr 1,500 m |
|---|---|---|---|---|---|---|---|
| Valley, same DEM (σ 1.5 m) | 0.74 / 3.1 | 0.87 / 4.0 | 0.95 / 5.1 | 0.98 / 6.1 | 0.90 / 4.5 | 0.71 / 3.1 | 0.72 / 2.9 |
| Valley, GEM (σ 2.0 m) | 0.89 / 5.2 | 0.95 / 6.0 | 0.98 / 7.1 | 0.99 / 8.1 | 0.96 / 6.6 | 0.87 / 5.1 | 0.86 / 4.9 |
| Channel, same DEM (σ 1.5 m) | 0.61 / 2.7 | 0.68 / 3.4 | 0.74 / 4.3 | 0.79 / 5.1 | 0.69 / 3.6 | 0.64 / 2.9 | 0.58 / 2.4 |
| Channel, GEM (σ 2.0 m) | 0.61 / 3.4 | 0.70 / 4.2 | 0.78 / 5.2 | 0.83 / 6.2 | 0.73 / 4.5 | 0.65 / 3.6 | 0.58 / 3.1 |

(The corr columns use the preset σ; the preset correlation is 150 m.)

Coverage rises with σ, as it must; the preset σ gives 87–95 % on valley
floods. A longer correlation length *narrows* the bands, most likely because an
error that is nearly constant over the flood moves the waterline and the
ground under it together, so the depth changes less. The 150 m default is not measured for
these DEMs; if their errors are correlated over kilometres, the bands are
too narrow by up to 16 points of coverage. None of this covers the method's
own bias on channel-type floods.

## 10. Limitations and good practice

* **Not a hydraulic model.** No flow, velocity, timing, backwater, or
  structures. For design, calibrate a hydraulic model; use FloodDepth for rapid
  assessment, damage screening and to check or seed a model.
* **The extent drives everything.** Wet soil, shadow, dark roofs or flooded
  vegetation misclassified as water raise the surface; flooded vegetation and
  urban flooding missed by dark-water SAR lower it. Read the mask before the
  depths.
* **DEMs.** Prefer a bare-earth DEM (LiDAR, FABDEM) to a surface model (GLO-30,
  ALOS, TanDEM-X): in a DSM the edge sits on canopy and roofs. Global 30 m DEMs
  smooth channels — channel depths are underestimated.
* **Wide flat floodplains.** The edge method still underestimates depth (about
  0.5–0.8 m with water 3 m above the drainage) when the water surface follows
  the drainage across a broad plain (§ 9.3).
* **Timing.** The image shows the water at the overpass, which may be before or
  after the peak.
* **Flood traces** mix inundation, scour and deposition; treat depths in
  erosion / deposition cells as indicative.

## 11. Implementation notes

* `core/` never imports QGIS; `processing_provider/` never implements the
  method. Vectors cross the boundary as WKT + CRS WKT, rasters as file paths.
* No subprocess, no pip dependency: NumPy and the GDAL / OGR bindings shipped
  with QGIS. GDAL C++ routines used: Warp, FillNodata, ComputeProximity,
  Polygonize, RasterizeLayer, BuildVRT. FillNodata's search stops at twice the
  farthest flood cell's distance to its waterline (+10 cells): its cost grows
  with the search distance for every cell of the window. It runs separately on
  each group of flood clusters (64-cell blocks, boxes padded by the search
  distance and merged when they overlap), so the dry ground between distant
  patches is not filled; every known cell a target can reach is in its box, so
  the result equals one call over the whole window.
* **Optional SciPy** (`core/accel.py`): when SciPy is importable (most QGIS
  installs ship it) connected components, box filters, the nearest-edge
  transform and the FFT use `scipy.ndimage` / `scipy.fft`; otherwise the
  NumPy / GDAL paths run. Both are tested against each other
  (`tests/test_accel.py`) and CI runs every suite both ways
  (`FLOODDEPTH_NO_SCIPY=1` forces the fallbacks). The report says which ran.
* Algorithm ids of 0.3 are kept (`classify_inundation`,
  `estimate_stage_dem_boundary`, `compute_flood_depth`,
  `compute_constant_stage_depth`).
* Copernicus Browser 'Raw' Sentinel-1 in UINT16 is linear backscatter × 65535
  and is read as such (it was read as dB before 0.4.2 and no water was found).
* Report look (`core/style.py`) shared with the LandXML Road & Terrain GIS
  Tools reports; map colours in `report.MapStyle`.
* Tests: `tools/dev/ci_pure.sh` (pure suites), `tests/qgis_smoke.py` (every tool
  through Processing on a synthetic site with a known answer, and the plugin
  shell), `tools/dev/run_tests.sh` (flake8, Bandit, both, on QGIS 3.44 and 4.2
  in Docker). Benchmarks
  (`benchmarks/`) and the example dataset (`examples/`, checked by
  `tests/test_example.py`) are in the repository but not in the plugin zip.

## 12. References

* Bonafilia, D., Tellman, B., Anderson, T., Issenberg, E. (2020). Sen1Floods11:
  a georeferenced dataset to train and test deep learning flood algorithms for
  Sentinel-1. CVPR Workshops, 210–211.
* Cohen, S., Brakenridge, G. R., Kettner, A., et al. (2018). Estimating
  floodwater depths from flood inundation maps and topography. JAWRA 54(4),
  847–858.
* Cohen, S., Raney, A., Munasinghe, D., et al. (2019). The Floodwater Depth
  Estimation Tool (FwDET v2.0) for improved remote sensing analysis of coastal
  flooding. NHESS 19, 2053–2065.
* Donchyts, G., Schellekens, J., Winsemius, H., Eisemann, E., van de Giesen, N.
  (2016). A 30 m resolution surface water mask including estimation of
  positional and thematic differences using Landsat 8, SRTM and OpenStreetMap.
  Remote Sensing 8(5), 386.
* Garg, S., Feinstein, B., Timnat, S., et al. (2023). Cross modal distillation for flood
  extent mapping. arXiv:2302.08180.
* Hawker, L., Uhe, P., Paulo, L., et al. (2022). A 30 m global map of
  elevation with forests and buildings removed (FABDEM). Environ. Res. Lett.
  17, 024016.
* Martinis, S., Twele, A., Voigt, S. (2009). Towards operational near real-time
  flood detection using a split-based automatic thresholding procedure on high
  resolution TerraSAR-X data. NHESS 9, 303–314.
* McFeeters, S. K. (1996). The use of the Normalized Difference Water Index
  (NDWI) in the delineation of open water features. IJRS 17(7), 1425–1432.
* Nobre, A. D., Cuartas, L. A., Hodnett, M., et al. (2011). Height Above the
  Nearest Drainage – a hydrologically relevant new terrain model. J. Hydrol.
  404, 13–29.
* Otsu, N. (1979). A threshold selection method from gray-level histograms.
  IEEE Trans. SMC 9(1), 62–66.
* Pekel, J.-F., Cottam, A., Gorelick, N., Belward, A. S. (2016). High-resolution
  mapping of global surface water and its long-term changes. Nature 540,
  418–422.
* Rikimaru, A., Roy, P. S., Miyatake, S. (2002). Tropical forest cover density
  mapping. Tropical Ecology 43(1), 39–47.
* Rong, G., Tan, T.-S. (2006). Jump flooding in GPU with applications to
  Voronoi diagram and distance transform. Proc. I3D 2006, 109–116.
* Xu, H. (2006). Modification of normalised difference water index (NDWI) to
  enhance open water features in remotely sensed imagery. IJRS 27(14),
  3025–3033.
* Zanaga, D., et al. (2022). ESA WorldCover 10 m 2021 v200. Zenodo.
