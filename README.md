# FloodDepth — flood extent, depth and uncertainty for QGIS

![Nyando floods, 5 May 2024: flood depth from FloodDepth on the Sentinel-2 image in the plugin's 3D scene](help/figures/cover_nyando.jpg)

[![QGIS plugin](https://img.shields.io/badge/QGIS%20plugin-FloodDepth-589632?logo=qgis)](https://plugins.qgis.org/plugins/flooddepth/)
[![tests](https://github.com/EdmondAkello/Flood-Depth/actions/workflows/tests.yml/badge.svg)](https://github.com/EdmondAkello/Flood-Depth/actions/workflows/tests.yml)
![QGIS 3.44 – 4.x](https://img.shields.io/badge/QGIS-3.44%20%E2%80%93%204.x-589632)
[![Release](https://img.shields.io/github/v/release/EdmondAkello/Flood-Depth)](https://github.com/EdmondAkello/Flood-Depth/releases)
![License GPL-3.0-or-later](https://img.shields.io/badge/license-GPL--3.0--or--later-blue)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24721636.svg)](https://doi.org/10.5281/zenodo.24721636)

FloodDepth turns a satellite image of a flood (or a flood-extent layer) and a DEM into a
flood-depth map with uncertainty bands and a printable report, in one run, entirely inside QGIS.
It also counts what the water reached, exports to Google Earth and Civil 3D, checks a run against
high-water marks, and works out lake and reservoir levels, volumes and spill points.
No external programs and no pip installs: it uses NumPy and the GDAL bindings that QGIS ships.

**Install:** in QGIS, *Plugins › Manage and Install Plugins*, search **FloodDepth**
([plugin page](https://plugins.qgis.org/plugins/flooddepth/)).

| Run report (prints to PDF) | Interactive 3D scene (one offline HTML file) |
|---|---|
| ![Run report: key figures, warnings, depth and flood-probability maps](help/figures/report_top.jpg) | ![3D scene of the Mai Mahiu flash flood: terrain, water by depth, mud and debris](help/figures/scene3d_maimahiu.jpg) |

## What it does

- **Reads the files you downloaded as they are.** Copernicus / EO Browser "Raw" bands, Sentinel-2
  SAFE, Landsat Collection 2, multiband stacks and Sentinel-1 VV / VH are recognised from their
  names and metadata.
- **Maps the water** with NDWI plus confident MNDWI (or SAR backscatter) and an edge-based Otsu
  threshold. A threshold outside the physically usual range is refused with the reason, not used.
- **Removes permanent water** using a pre-event image, ESA WorldCover, JRC occurrence or lake polygons.
- **Maps flood traces**: for floods that drained before the overpass, it maps the vegetation lost
  between two dates and splits it into inundation and erosion / deposition.
- **Estimates depth.** The water surface comes from the terrain along the flood edge (FwDET
  boundary method, with outlier screening), or from a HAND raster. Depth = surface − DEM.
- **Quantifies uncertainty.** A Monte Carlo ensemble (correlated DEM error, threshold and edge
  perturbation, method error) gives depth P10 / P50 / P90 and flood probability. An evidence layer
  says what each flooded cell is based on.
- **Writes an HTML report** that prints to A4 PDF: maps over the satellite image, every automatic
  decision, warnings and limitations.
- **Builds an interactive 3D scene** (one offline HTML file): the terrain draped with the image - or any
  basemap layer, e.g. Esri World Imagery, at its own resolution with its attribution - the water coloured by
  depth, the mud and debris a flash flood leaves behind, and labelled places (towns, schools, hospitals).
- **Gives you layers to work with**: depth, water-surface, evidence and probability GeoTIFFs and valid
  flood polygons in a GeoPackage, ready for zonal statistics, depth-class polygons, KML or DXF.
- **Handles national DEMs.** FABDEM, Copernicus GLO-30, ALOS, TanDEM-X, the **Google GEM 15 m DTM**
  or LiDAR, as one file or as tiles. Only the cells under the area are read.
- **Several dates**: depth per date, the maximum observed depth and the dates each cell flooded.
- **Counts what the water reached.** Buildings (e.g. Google Open Buildings, OSM), places and road
  length by depth class, with low and high counts from the uncertainty band.
- **Exports** to Google Earth (KMZ) and to Civil 3D or any CAD package (LandXML TIN surfaces and
  feature lines, DXF).
- **Checks itself against the ground**: bias, RMSE and P10–P90 coverage against high-water marks,
  surveyed levels or reported depths.
- **Lakes and reservoirs.** If the water stands at level L, where does it reach, how much does it
  hold, where does it spill over, and what floods first? Dams and dykes at their crest level, an
  optional bathymetry, and the level–area–volume curve. From extents mapped on several dates it
  measures how a lake's level, area and volume changed, with a check against satellite altimetry.
- **Reviews in 3D**: rising water that fills only the ground the water can reach, the dates or
  levels of a lake on the slider, measuring, comments pinned in the scene, and saved views.

## Install

*Plugins › Manage and Install Plugins*, search **FloodDepth**
([plugins.qgis.org](https://plugins.qgis.org/plugins/flooddepth/)), or *Install from ZIP* with a
[release](https://github.com/EdmondAkello/Flood-Depth/releases) zip. QGIS 3.44 to 4.x; nothing else
to install. When SciPy is present (most QGIS installs) a few steps use it; the results are the same
without it.

## Where to find it

| Place | What is there |
|---|---|
| **Raster › FloodDepth** | Quick Flood Depth, Flood Depth over Time, Prepare DEM, Export 3D Scene, Exposure, Lake and Reservoir Levels, Lake Level from Mapped Extents, Export to Civil 3D, Check Depths against Observed Marks, Export to Google Earth (KMZ), Classify Water, Compare Flood Extents, **User Guide** |
| **Raster toolbar** | **FloodDepth** (a click opens Quick Flood Depth, the arrow lists the rest) and **FloodDepth User Guide** |
| **Processing Toolbox › FloodDepth** | Every tool (batch mode, Graphical Modeler, `processing.run()`), and *Help › User guide (open)* |
| **Help** button in each dialog | That tool's section of the user guide (installed with the plugin, works offline) |

## Quick start

1. In the Copernicus Browser, open the post-event Sentinel-2 L2A scene, choose *Download ›
   Analytical* and tick the **Raw** bands B02, B03, B04, B08 and B11 (GeoTIFF). Do the same for a
   clear pre-event date if you have one.
2. Get a DEM of the area: FABDEM, GLO-30, the GEM 15 m DTM (pick a tile and add the rest under
   *More DEM tiles*) or a LiDAR DTM.
3. Click the FloodDepth button. Set the image files, the DEM, the pre-event files (or a WorldCover
   tile as *Permanent water raster*), an area of interest for a large scene, and an output folder.
4. The depth, extent and evidence layers load into the map. Open `report.html` and read
   *Check these* first.

No scene at hand? [`examples/`](examples/) has a small invented flood with a known answer, the steps
to run it and the results to expect (in the repository, not in the installed plugin).

## Tools

| Tool | Use |
|---|---|
| **Quick flood depth** | Image or extent + DEM → extent, water surface, depth, uncertainty, report |
| **Flood depth over time** | Quick flood depth per image date; maximum observed depth, dates flooded, `series.html` |
| **Prepare DEM** | Merge tiles, clip with a buffer, reproject to UTM (bilinear), check for resampling artefacts |
| **Export 3D scene** | Rebuild the interactive 3D scene of a run with your own layers and level of detail |
| **Exposure** | Buildings, places and road length by depth class, with P10–P90 counts; layers with depth fields and an HTML summary |
| **Export to Google Earth (KMZ)** | Depth classes, flood edge, places with depth and the depth image as a KMZ |
| **Lake and reservoir levels** | Extents, areas, volumes and spill levels of a lake or reservoir at chosen levels; dams and dykes; what floods first |
| **Lake level from mapped extents** | Level, area and volume change of a lake from dated extents, with an optional altimetry check |
| **Export to Civil 3D** | Ground and water-surface TINs, flood edges and lake shores as LandXML and DXF |
| **Check depths against observed marks** | Bias, RMSE and P10–P90 coverage against high-water marks or surveyed levels |
| 1. Classify water from imagery | Water mask and polygons (water or flood-trace mode) |
| 1b. Classify water from training polygons | RGB, drone or aerial images; scenes where the indices fail |
| 2. Water surface and depth from a flood extent | Polygons or a mask + DEM (or HAND) → surface and depth |
| 3. Flood depth from a water-surface raster | A known surface (hydraulic model, surveyed marks) − DEM |
| Flood depth below a constant water level | Lake level, flood mark, what-if level |
| Compare flood extents | CSI, hit rate, false alarms, bias against a reference |

The 0.3 algorithm ids are kept.

## Outputs

`depth.tif`, `depth_refined.tif` (smooth edges on a finer grid), `wse.tif`, `evidence.tif`,
`depth_p10/p50/p90.tif`, `flood_probability.tif`, `water_mask.tif`, `flood_extent.gpkg`, `report.html`
(print to PDF), `scene3d.html` (interactive 3D) and `run.json` (every number and decision). Every output
loads into the map in a layer group per run. The map colours can be set in the dialog (depth ramp,
permanent water, flood edge, doubtful cells, mud).

The lake tools write `fill_level.tif` (the lowest water level that reaches each cell),
`lake_levels.gpkg` (extents by level, spill points), `stage_area_volume.csv`, a report and a 3D
scene; the date series writes `lake_series.csv` / `.gpkg`. Civil 3D exports are `*_civil3d.xml`
(LandXML) and `*_civil3d.dxf`.

## Validation (summary)

- **Classification.** All 446 hand-labelled chips of Sen1Floods11 (11 flood events), fully
  automatic: Sentinel-2 CSI 0.76 (F1 0.86, false alarms 9 %, area 9 % low), Sentinel-1 VV CSI 0.45. A dry scene
  (Mai Mahiu, 12 May 2024) maps 0.06 km² of ponds and no flood.
- **Depth.** Known water surfaces were imposed on FABDEM, ALOS, TanDEM-X and GLO-30 + HAND at
  Nyando and Mai Mahiu, and the GEM 15 m DTM was compared with them. The P10–P90 band covers about
  77–95 % of the true depths for valley-type floods; for water standing at a height above the
  drainage the surface is underestimated and the band covers about 70 %.
- **Uncertainty.** The ensemble converges by about 50 members (the default; 20 lost 3–7 points of
  coverage). The tuned Sentinel-2 settings hold up with each flood event left out in turn (CSI 0.76).

Method, tables and scripts: [DOCUMENTATION.md](DOCUMENTATION.md) and `benchmarks/`.

## Limits

- These are **terrain-based estimates from the flood edge, not a hydraulic model**: there is no
  flow, velocity, timing or backwater.
- **The extent drives everything.** Wet soil or crops classed as water raise the surface; missed
  water lowers it. The evidence layer marks cells whose ground lies above the surface.
- **Accuracy is bounded by the DEM.** 30 m DEMs smooth channels, so channel depths come out too
  shallow. On wide flat floodplains the edge method still underestimates by about 0.5–0.8 m.
- **Lake levels are still water**: no inflow, evaporation or wind set-up, and a radar or
  photogrammetric DEM shows a lake as a flat surface at its level on the day the DEM was made, so
  volumes below that surface need a bathymetry.

## Documentation

- **User guide**: *Raster › FloodDepth › User Guide* in QGIS
  ([HTML](help/user-guide.html), [PDF](docs/user-guide/FloodDepth_User_Guide.pdf)).
- **Method and validation**: [DOCUMENTATION.md](DOCUMENTATION.md).
- **Changes**: [CHANGELOG.md](CHANGELOG.md).

## Development

    flooddepth/
      core/                  NumPy + GDAL only, no QGIS imports (testable without QGIS)
        pipeline.py          the quick workflow        dem.py      tiles, DEM check, Prepare DEM
        imagery.py, sensors.py, classify.py           bands, indices, thresholds, masks
        surface.py, uncertainty.py                    water surface, depth, ensemble, evidence
        report.py, style.py, series.py                report, its look, the time series
        scene3d.py, viewer3d.html                     the interactive 3D scene
        lake.py, lake_series.py                       lake and reservoir levels, levels from extents
        civil3d.py, dem_tin.py, marks.py, exposure.py, kmz.py   exports and checks
      processing_provider/   the only place QGIS and core meet
      plugin.py              Raster menu, toolbar buttons, user guide
      help/                  the user guide shipped with the plugin
      examples/              a small synthetic flood to try the tools on
      tests/                 pure suites + qgis_smoke.py      tools/dev/   test runners, zip builder

`bash tools/dev/run_tests.sh` runs flake8, Bandit, the 19 pure suites (384 checks, or 370
without SciPy; also on NumPy 2 in the QGIS images) and the QGIS smoke test (77 checks: every tool through
Processing, the 3D scene with a basemap and places, the menu, toolbar and guide) on QGIS 3.44 and 4.2
in Docker. GitHub Actions runs the same on every push and pull request.
`bash tools/dev/make_zip.sh` builds the plugin zip.

Bug reports, questions and changes are welcome: see [CONTRIBUTING](.github/CONTRIBUTING.md) and
[SUPPORT](.github/SUPPORT.md).

## Citation

Akello, E. (2026). *FloodDepth: flood extent, depth and uncertainty from satellite imagery and a
DEM in QGIS* (version 0.8.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.24968038

To cite every version at once use the concept DOI https://doi.org/10.5281/zenodo.24721636 (it always resolves to
the latest release). `CITATION.cff` gives the same in BibTeX / APA through GitHub's *Cite this repository*.

Copyright (C) 2026 Edmond Akello. Licensed under the GNU General Public License version 3 or, at your
option, any later version (GPL-3.0-or-later); see [LICENSE](LICENSE). Author: Edmond Akello
([ORCID 0009-0009-5901-4574](https://orcid.org/0009-0009-5901-4574)).
