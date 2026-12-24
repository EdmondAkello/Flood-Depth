# Example dataset

A small invented flood with a known answer, to try FloodDepth without downloading anything. A river winds down a valley 4.5 km long, and the flood stands up to 2.4 m deep along it. A pond beside the valley holds water before and during the flood.

| File | Holds |
|---|---|
| `dem.tif` | Ground elevation on a 30 m grid, WGS 84 / UTM zone 36S |
| `post/` | Five Sentinel-2 bands during the flood (5 May 2024), named as the Copernicus Browser exports them |
| `pre/` | The same bands before the flood (7 April 2024) |
| `marks.geojson` | 12 "surveyed" points with the flood level (`level_m`) and depth (`depth_m`) |
| `make_example.py` | The script that makes all of it, with the formulas for the ground and the water |

Nothing in it is real: the terrain, the flood, the dates and the marks are made up, and the coordinates only give the files a valid grid.

Download the repository (*Code › Download ZIP*) to get this folder; it isn't part of the installed plugin.

## Map the flood

1. *Raster › FloodDepth › Quick Flood Depth*.
2. **Satellite image file(s):** the five files in `post/`.
3. **DEM:** `dem.tif`.
4. **Pre-event image file(s):** the five files in `pre/`.
5. Choose an output folder, leave everything else as it is, and run.

You should get, within rounding:

| Result | Value |
|---|---|
| Flooded area | 3.30 km² |
| Volume | 3.83 million m³ |
| Mean / largest depth | 1.16 m / 2.41 m |
| The pond | not mapped as flood (it is in both images) |

The true depth is known everywhere, and the run comes out 0.03 m too shallow on average, with a mean error of 0.04 m. A real flood is much less tidy: here the water surface is a perfect plane and the DEM has no error.

The report warns that the DEM's vertical error isn't known from its file name and that 2 m is assumed. That is why the P10–P90 band is wide even though the depths are close.

## Check it against the marks

*Raster › FloodDepth › Check Depths against Observed Marks*, with the output folder as **Run folder**, `marks.geojson` as **Observed marks**, `level_m` as the level field and `depth_m` as the depth field. All 12 marks are scored, with a bias of −0.03 m, and all lie inside the P10–P90 band. About 80 % would be expected from a well-sized band; here it is too wide, because the DEM is exact and the tool can't know that.

## Things to try

- Leave out the `pre/` files: the run then has no pre-event image to tell the pond from the flood.
- Set **DEM vertical error** to 0.15 m, as for LiDAR, and compare the P10–P90 rasters.
- Open `scene3d.html` in the output folder.

`tests/test_example.py` checks the files and the results above.
