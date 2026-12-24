# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Make the example dataset: a small invented flood with a known answer.

A winding river valley, 4.5 km x 4.5 km, draining south. The ground rises
steadily away from the river, and the flood's water surface is a plane that
falls with the valley, so the true depth is known at every point:

    ground   z = Z0 - SLOPE * d + CROSS * (distance east-west from the river)
    water    w = Z0 - SLOPE * d + PEAK            (d = distance south)
    depth    w - z where positive, at most PEAK, zero PEAK / CROSS from the river

A pond beside the valley holds water on both dates: it is permanent water and
not flood. Files written next to this script (or into the folder given):

    dem.tif          ground on a 30 m grid, WGS 84 / UTM zone 36S
    post/, pre/      Sentinel-2 bands during and before the flood, as the
                     Copernicus Browser exports them ("Raw": reflectance x 255,
                     one GeoTIFF per band, EPSG:4326, about 10 m)
    marks.geojson    12 "surveyed" flood levels and depths

Everything is invented; the coordinates only give the files a valid grid.

    python examples/make_example.py [folder]

Needs NumPy and GDAL. The random noise has a fixed seed.
"""

import json
import os
import sys

import numpy as np

Z0, SLOPE, CROSS, PEAK = 1150.0, 0.0008, 0.006, 2.4
CELL, N = 30.0, 150
X0, Y1 = 620000.0, 9920000.0
EPSG = 32736
POND = (X0 + 700.0, Y1 - 800.0, 220.0)       # centre x, y, radius (m)
BANDS = {"B02": (0.07, 0.06), "B03": (0.07, 0.09), "B04": (0.05, 0.07),
         "B08": (0.03, 0.30), "B11": (0.02, 0.11)}       # reflectance of (water, green vegetation)
DATES = {"post": "2024-05-05", "pre": "2024-04-07"}
SEEDS = {"post": 1, "pre": 2}


def river_x(y):
    """The river winds 350 m either side of the middle of the valley."""
    return X0 + N * CELL / 2 + 350.0 * np.sin((Y1 - y) / 700.0)


def truth(x, y):
    """-> (ground, water surface, true flood depth or NaN, pond mask)."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    base = Z0 - SLOPE * (Y1 - y)
    pond = (x - POND[0]) ** 2 + (y - POND[1]) ** 2 < POND[2] ** 2
    ground = np.where(pond, Z0 + 8.0, base + CROSS * np.abs(x - river_x(y)))
    water = base + PEAK
    return ground, water, np.where(~pond & (water > ground), water - ground, np.nan), pond


def _srs(epsg):
    from osgeo import osr
    s = osr.SpatialReference()
    s.ImportFromEPSG(epsg)
    s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    return s


def _tif(path, bands, gt, epsg, dtype, nodata=None):
    from osgeo import gdal
    gdal.UseExceptions()
    rows, cols = bands[0].shape
    ds = gdal.GetDriverByName("GTiff").Create(path, cols, rows, len(bands), dtype,
                                              ["COMPRESS=DEFLATE", "PREDICTOR=2" if dtype == gdal.GDT_Byte else "PREDICTOR=3"])
    ds.SetGeoTransform(gt)
    ds.SetProjection(_srs(epsg).ExportToWkt())
    for i, a in enumerate(bands, start=1):
        ds.GetRasterBand(i).WriteArray(a)
        if nodata is not None:
            ds.GetRasterBand(i).SetNoDataValue(nodata)
    ds = None
    return path


def make(folder):
    from osgeo import gdal, osr
    gdal.UseExceptions()
    os.makedirs(folder, exist_ok=True)
    c = (np.arange(N) + 0.5) * CELL
    x, y = np.meshgrid(X0 + c, Y1 - c)
    dem = _tif(os.path.join(folder, "dem.tif"), [truth(x, y)[0].astype("float32")],
               (X0, CELL, 0, Y1, 0, -CELL), EPSG, gdal.GDT_Float32, -9999.0)

    # the images cover the DEM less 200 m on each side, on a longitude / latitude grid
    to_ll = osr.CoordinateTransformation(_srs(EPSG), _srs(4326))
    to_utm = osr.CoordinateTransformation(_srs(4326), _srs(EPSG))
    side = N * CELL
    lon0, lat1 = to_ll.TransformPoint(X0 + 200, Y1 - 200)[:2]
    lon1, lat0 = to_ll.TransformPoint(X0 + side - 200, Y1 - side + 200)[:2]
    res = 9e-5
    nx, ny = int((lon1 - lon0) / res), int((lat1 - lat0) / res)
    lon, lat = np.meshgrid(lon0 + (np.arange(nx) + 0.5) * res, lat1 - (np.arange(ny) + 0.5) * res)
    xy = np.array(to_utm.TransformPoints(np.c_[lon.ravel(), lat.ravel()].tolist()))
    _, _, depth, pond = truth(xy[:, 0].reshape(ny, nx), xy[:, 1].reshape(ny, nx))
    out = {"dem": dem}
    for name, date in DATES.items():
        water = pond | (np.isfinite(depth) if name == "post" else False)
        rng = np.random.default_rng(SEEDS[name])
        os.makedirs(os.path.join(folder, name), exist_ok=True)
        out[name] = []
        for band, (r_water, r_land) in BANDS.items():
            r = np.where(water, r_water, r_land) + rng.normal(0, 0.006, water.shape)
            p = os.path.join(folder, name, f"{date}-00_00_{date}-23_59_Sentinel-2_L2A_{band}_(Raw).tiff")
            data = np.round(np.clip(r, 0.004, 1.0) * 255).astype("uint8")
            out[name].append(_tif(p, [data, np.full(data.shape, 255, "uint8")],
                                  (lon0, res, 0, lat1, 0, -res), 4326, gdal.GDT_Byte))

    # marks: six places along the river, one near it and one towards the flood edge at each
    feats = []
    for i, d in enumerate(np.linspace(600, side - 600, 6)):
        for off in (60.0 if i % 2 else -60.0, 250.0 if i % 2 else -250.0):
            my = Y1 - d
            mx = float(river_x(my)) + off
            _, w, dep, _ = truth(mx, my)
            lo, la = to_ll.TransformPoint(mx, my)[:2]
            feats.append({"type": "Feature",
                          "geometry": {"type": "Point", "coordinates": [round(lo, 7), round(la, 7)]},
                          "properties": {"name": f"M{len(feats) + 1:02d}", "level_m": round(float(w), 2),
                                         "depth_m": round(float(dep), 2)}})
    out["marks"] = os.path.join(folder, "marks.geojson")
    with open(out["marks"], "w", encoding="utf-8", newline="\n") as f:
        json.dump({"type": "FeatureCollection", "name": "marks", "features": feats}, f, indent=1)
        f.write("\n")
    return out


if __name__ == "__main__":
    target = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    for key, value in make(target).items():
        print(key, value if isinstance(value, str) else f"{len(value)} files")
