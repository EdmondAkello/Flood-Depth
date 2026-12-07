# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Lake level from mapped extents: shoreline level, area-matched level, volume change, altimetry.

    python -m flooddepth.tests.test_lake_series
"""

import os
import tempfile

import numpy as np

from .common import check, finish
from ..core import lake as LK
from ..core import lake_series as LS
from ..core import raster as R
from . import synth as S

X0, Y0, CELL = 500000.0, 9960000.0, 10.0


def main():
    tmp = tempfile.mkdtemp()
    r, c = np.indices((80, 80)).astype("float64")
    z = 0.1 * np.hypot(r - 40, c - 40) + 100.0             # a cone: level L floods a disc of radius 10 (L - 100)
    g = R.Grid(80, 80, (X0, CELL, 0.0, Y0, 0.0, -CELL), S.utm_wkt())
    dem = os.path.join(tmp, "dem.tif")
    R.write_raster(dem, z.astype("float32"), g)

    print("\n1. Shoreline level")
    m = z <= 102.0
    lv, p10, p90, n = LS.shoreline_level(z, m)
    check("shoreline of the 102 m water is at 102 m (half a step)", abs(lv - 102.0) < 0.06 and n > 50, f"{lv:.3f} n={n}")
    check("spread is small on a clean cone", p90 - p10 < 0.12, f"{p10:.3f}-{p90:.3f}")

    print("\n2. Two dates: polygons and a mask raster")
    gp = os.path.join(tmp, "e.gpkg")
    LK._polygonize(z <= 102.0, g, gp, "e", [("d", 1)])
    from osgeo import ogr
    ds = ogr.Open(gp)
    w1 = [f.GetGeometryRef().ExportToWkt() for f in ds.GetLayerByName("e")]
    ds = None
    mask = os.path.join(tmp, "2024-05-01_water_mask.tif")
    R.write_raster(mask, np.where(z <= 103.0, 1, 0).astype("float32"), g, nodata=255, dtype="Byte")
    alt = os.path.join(tmp, "dahiti.csv")
    with open(alt, "w") as f:
        f.write("# altimetry\ndatetime;water_level;error\n2024-01-02 10:00;102.5;0.1\n2024-05-03;103.5;0.1\n")
    info = LS.run_lake_series([dem], [("2024-05-01", {"mask": mask}), ("2024-01-01", {"wkts": w1, "crs": S.utm_wkt()})],
                              os.path.join(tmp, "out"), altimetry=alt)
    rows = info["rows"]
    check("sorted by date", [x["date"] for x in rows] == ["2024-01-01", "2024-05-01"])
    from ..core.scene3d import scene_from_series
    sc = scene_from_series(os.path.join(tmp, "out"))
    page = open(sc["path"], encoding="utf-8").read()
    check("3D scene with the dates as named levels", os.path.exists(os.path.join(tmp, "out", "lake_series.json"))
          and '"stops_title":"Dates"' in page and page.count('"label":"2024-0') == 2)
    check("shoreline levels 102 and 103 m", abs(rows[0]["shore_level"] - 102) < 0.06 and abs(rows[1]["shore_level"] - 103) < 0.06,
          f"{rows[0]['shore_level']:.3f}, {rows[1]['shore_level']:.3f}")
    check("area-matched levels agree within a cell's rise", abs(rows[0]["area_level"] - 102) < 0.1
          and abs(rows[1]["area_level"] - 103) < 0.1, f"{rows[0]['area_level']:.3f}, {rows[1]['area_level']:.3f}")
    cone = np.pi * (10 * (103 - 100) * CELL / CELL) ** 2 * CELL * CELL / 3 * 1.0
    exact = (np.pi * (300.0 ** 2) * 3.0 / 3 - np.pi * (200.0 ** 2) * 2.0 / 3) / 1e6
    check("volume change close to the cone's (within 5 %)", abs(rows[1]["d_volume_mcm"] - exact) / exact < 0.05,
          f"{rows[1]['d_volume_mcm']:.4f} vs {exact:.4f} ({cone:.0f})")
    check("altimetry matched within 10 days; offset +0.5 m", abs(info["altimetry_offset_m"] - 0.5) < 0.07
          and info["altimetry_pairs"] == 2, str(info.get("altimetry_offset_m")))
    for k in ("csv", "html", "gpkg", "fill_level"):
        check(f"{k} written", os.path.exists(info["outputs"][k]))
    txt = open(info["outputs"]["html"], encoding="utf-8").read()
    check("report with level chart and shorelines map", "Level change" in txt and "Shorelines" in txt)
    check("no warnings on clean data", not info["warnings"], str(info["warnings"]))

    print("\n2b. A DEM that holds a flat lake surface")
    zf = np.where(z < 101.0, 101.0, z)                      # the DEM flattened the lake at 101 m
    dem2 = os.path.join(tmp, "dem_flat.tif")
    R.write_raster(dem2, zf.astype("float32"), g)
    check("DEM water surface found at 101 m", abs(LS.dem_water_surface(zf, zf <= 101.0) - 101.0) < 1e-6)
    alt2 = os.path.join(tmp, "a2.csv")
    with open(alt2, "w") as f:
        f.write("date,level\n2024-01-01,100.0\n2024-05-01,103.5\n")
    m1 = os.path.join(tmp, "2024-01-01_low.tif")
    R.write_raster(m1, np.where(zf <= 101.0, 1, 0).astype("float32"), g, nodata=255, dtype="Byte")
    i2 = LS.run_lake_series([dem2], [("2024-01-01", {"mask": m1}), ("2024-05-01", {"mask": mask})],
                            os.path.join(tmp, "out2"), altimetry=alt2)
    check("a date at the DEM's water surface is flagged and left out of the offset",
          i2["rows"][0]["at_dem_surface"] and not i2["rows"][1]["at_dem_surface"]
          and i2["altimetry_pairs"] == 1 and abs(i2["altimetry_offset_m"] - 0.5) < 0.07, str(i2.get("altimetry_offset_m")))

    print("\n2c. A DEM with no data over the water (GEM-15 masks water bodies)")
    zn = np.where(z < 101.5, np.nan, z)                     # no data below 101.5 m, under the January lake
    dem3 = os.path.join(tmp, "dem_nodata.tif")
    R.write_raster(dem3, zn.astype("float32"), g)
    m3 = os.path.join(tmp, "2024-01-01_in_hole.tif")
    R.write_raster(m3, np.where(z <= 101.0, 1, 0).astype("float32"), g, nodata=255, dtype="Byte")
    i3 = LS.run_lake_series([dem3], [("2024-01-01", {"mask": m3}), ("2024-05-01", {"mask": mask})],
                            os.path.join(tmp, "out3"))
    check("the fill starts from the ground around the NoData water; the May level is still found",
          abs(i3["rows"][1]["shore_level"] - 103) < 0.1 and any("no data under" in n for n in i3["notes"]),
          f"{i3['rows'][1]['shore_level']:.3f}")

    print("\n3. Altimetry CSV forms")
    p = os.path.join(tmp, "h.csv")
    with open(p, "w") as f:
        f.write("decimal_year,height\n2020.5,990.1\n2021.0,990.4\n")
    a = LS.read_altimetry(p)
    check("decimal years read", len(a) == 2 and a[0][0].year == 2020 and a[0][0].month in (6, 7))
    print("\n6. Level ensemble under DEM error")
    g2 = R.Grid(80, 80, (X0, CELL, 0.0, Y0, 0.0, -CELL), S.utm_wkt())
    m1, m2 = z <= 102.0, z <= 103.0
    e = LS.level_ensemble(z, [m1, m2], g2, 1.0, 500.0, members=40, seed=3)
    d = e[:, 1] - e[:, 0]
    check("one error field for all dates: with errors correlated over both shorelines the change spreads less",
          np.std(d) < np.std(e[:, 0]) and abs(np.median(d) - 1.0) < 0.15,
          f"level sd {np.std(e[:, 0]):.3f}, change sd {np.std(d):.3f}, median change {np.median(d):.3f}")
    check("reproducible with the seed", np.allclose(e, LS.level_ensemble(z, [m1, m2], g2, 1.0, 500.0, members=40, seed=3)))
    r6 = info["rows"]
    check("series rows carry the ensemble level band and change band",
          all("level_p10" in x and x["level_p10"] <= x["shore_level"] + 0.3 <= x["level_p90"] + 0.6 for x in r6)
          and info["level_ensemble"]["members"] == 50 and "d_level_p90" in r6[1], str([x.get("level_p10") for x in r6]))
    print("\n7. NoData in an extent raster is unknown, not dry")
    # the 103 m disc speckled with small clouds (NoData): their edges inside the lake are no waterline
    wm = np.where(z <= 103.0, 1, 0).astype("float32")
    wm[(r % 4 == 0) & (c % 4 == 0) & (z <= 102.5)] = 255
    mc = os.path.join(tmp, "cloud.tif")
    R.write_raster(mc, wm, g, nodata=255, dtype="Byte")
    out7 = os.path.join(tmp, "s7")
    i7 = LS.run_lake_series([dem], [("2020-01-01", {"mask": mc, "values": [1]})], out7, members=0)
    lv7 = i7["rows"][0]["shore_level"]
    check("the clouded part does not pull the waterline into the lake", abs(lv7 - 103.0) < 0.1, f"{lv7:.3f}")
    finish("test_lake_series")


if __name__ == "__main__":
    main()
