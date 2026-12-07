# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Run the user-guide cases (Nyando, Mai Mahiu) with the pure core and print
the numbers quoted in the guide. Not shipped.

    FD_DATA=<data root> FD_CASES=<output root> python tools/guide/cases.py nyando fabdem [m=50] [cell=0]
    FD_DATA=<data root> FD_CASES=<output root> python tools/guide/cases.py maimahiu

FD_DATA holds the folders as on the author's laptop:
  Flood Assessment May 2024/Nyando Floods SAT Data 2024/RAW Nyando 5th May/*.tiff
  Maai-Mahiu Railway Tunnel Collapse/Satellite Imagery/Browser_images2 (post) and Browser_images (pre)
  Maai-Mahiu Railway Tunnel Collapse/GIS Data/Main Reach.shp
  QGIS Plugin Development/Flood Depth Plugin/test_data/dem_clips/{nyando_<dem>,nyando_worldcover,maimahiu_tandemx}.tif
"""

import glob
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
from flooddepth.core.pipeline import QuickOptions, run_quick  # noqa: E402

DATA = os.environ.get("FD_DATA", "/mnt/user-data/uploads")
CASES = os.environ.get("FD_CASES", os.path.join(os.getcwd(), "cases"))
CLIPS = os.environ.get("FD_CLIPS", os.path.join(DATA, "QGIS Plugin Development", "Flood Depth Plugin", "test_data",
                                                "dem_clips"))


def options(which, dem="fabdem", members=20, cell=0.0):
    if which == "nyando":
        imgs = sorted(glob.glob(os.path.join(DATA, "Flood Assessment May 2024", "Nyando Floods SAT Data 2024",
                                             "RAW Nyando 5th May", "*.tiff")))
        return QuickOptions(image_paths=imgs, dem_path=os.path.join(CLIPS, f"nyando_{dem}.tif"),
                            out_dir=os.path.join(CASES, f"nyando_{dem}"),
                            permanent_raster=os.path.join(CLIPS, "nyando_worldcover.tif"),
                            uncertainty_members=members, cell=cell)
    from osgeo import ogr
    m = os.path.join(DATA, "Maai-Mahiu Railway Tunnel Collapse")
    post = sorted(glob.glob(os.path.join(m, "Satellite Imagery", "Browser_images2", "*.tiff")))
    pre = sorted(glob.glob(os.path.join(m, "Satellite Imagery", "Browser_images", "*.tiff")))
    ds = ogr.Open(os.path.join(m, "GIS Data", "Main Reach.shp"))
    ly = ds.GetLayer()
    wk = [f.GetGeometryRef().ExportToWkt() for f in ly]
    crs = ly.GetSpatialRef().ExportToWkt()
    return QuickOptions(image_paths=post, pre_paths=pre, mode="trace", dem_path=os.path.join(CLIPS, "maimahiu_tandemx.tif"),
                        out_dir=os.path.join(CASES, "maimahiu"), seed_wkts=wk, seed_crs=crs,
                        uncertainty_members=members)


def main(argv):
    which = argv[0]
    dem = argv[1] if len(argv) > 1 and "=" not in argv[1] else "fabdem"
    extra = dict(a.split("=", 1) for a in argv[1:] if "=" in a)
    opt = options(which, dem, int(extra.get("m", 50)), float(extra.get("cell", 0)))
    t = time.time()
    info = run_quick(opt, log=None)
    d = info["depth"]
    u = info.get("uncertainty", {})
    c = info.get("classification") or {}
    print(which, f"{time.time() - t:.0f}s", info["grid"],
          f"area {d['area_km2']:.2f} mean {d['mean_m']:.2f} p90 {d['p90_m']:.2f} max {d['max_m']:.1f}")
    th = c.get("threshold") or {}
    print(" threshold", th.get("threshold"), "eta", th.get("eta"), c.get("index"))
    print(" interior", {k: round(v, 2) if isinstance(v, float) else v for k, v in info["depth_interior"].items()})
    print(" uncertainty", {k: u.get(k) for k in ("area_km2_p10_p50_p90", "mean_depth_m_p10_p50_p90", "method_sd_m",
                                                 "sigma_dem_m", "volume_m3_p10_p50_p90", "members", "seed")})
    print(" evidence", [(e["label"], round(e["area_km2"], 2), round(e["mean_depth_m"], 2))
                        for e in info.get("evidence", [])])
    print(" timings", info["timings"])
    print(" warnings", [w[:110] for w in info["warnings"]][:8])


if __name__ == "__main__":
    main(sys.argv[1:])
