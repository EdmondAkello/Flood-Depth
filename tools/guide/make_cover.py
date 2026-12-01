# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Guide cover image: the Nyando run's depth in the 3D scene on a stretched
Sentinel-2 true-colour drape, captured with headless Chrome.

    python tools/guide/make_cover.py <nyando_run_dir> <true_colour.vrt> <out.jpg>

The run directory is a Quick flood depth output (run.json, depth.tif); the
DEM is read from run.json. Needs google-chrome on PATH. Not shipped.
"""

import json
import os
import re
import subprocess  # nosec B404 - developer tool, fixed arguments
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
from flooddepth.core import dem as DM, raster as R, scene3d as S3  # noqa: E402


def main(run_dir, drape, out_jpg, distance=0.38, shift=(-0.05, -0.05)):
    with open(os.path.join(run_dir, "run.json"), encoding="utf-8") as f:
        o = json.load(f)
    depth, grid, _ = R.read_band(os.path.join(run_dir, "depth.tif"), 1)
    flood = np.isfinite(depth)
    src, _ = DM.dem_source([o["options"]["dem_path"]], grid.bounds, grid.wkt)
    dem, _ = R.read_on_grid(src, grid, 1, "bilinear", zero_nodata_auto=True)
    tmp = tempfile.mkdtemp()
    page = os.path.join(tmp, "scene.html")
    S3.write_scene(page, grid, dem, flood, np.where(flood, dem + depth, np.nan), depth,
                   style={"depth_ramp": "blues", "depth_max": 1.5}, max_vertices=4_000_000,
                   drape_path=drape, drape_credit="Copernicus Sentinel-2", vertical_exaggeration=8)
    p = open(page, encoding="utf-8").read()
    p = p.replace("</style>", "#panel,#hint,#compass,#credit,#labels,#leaders,#pick{display:none!important}"
                  "body{background:#2b2766}</style>", 1)
    m = re.search(r'(<script id="scene-data" type="application/json">)(.*?)(</script>)', p, re.S)
    d = json.loads(m.group(2))
    d.update(background="#2b2766", labels=[], lines=[])
    lo, hi = d["extent"]["min"], d["extent"]["max"]
    size = ((hi[0] - lo[0]) ** 2 + (hi[1] - lo[1]) ** 2) ** 0.5
    c = [(lo[k] + hi[k]) / 2 for k in range(3)]
    c[0] += shift[0] * size
    c[1] += shift[1] * size
    d["views"] = [{"name": "cover", "direction": [-0.3, -0.8, 0.6], "distance": distance * size, "target": c,
                   "view_angle": 30.0}]
    p = p[:m.start(2)] + json.dumps(d, separators=(",", ":")).replace("</", "<\\/") + p[m.end(2):]
    with open(page, "w", encoding="utf-8") as f:
        f.write(p)
    png = os.path.join(tmp, "cover.png")
    subprocess.run(["google-chrome", "--headless=new", "--no-sandbox", "--use-angle=swiftshader",  # nosec B603 B607
                    "--enable-unsafe-swiftshader", "--window-size=1600,1300", "--virtual-time-budget=15000",
                    f"--screenshot={png}", "file://" + page], check=True)
    from osgeo import gdal
    gdal.Translate(out_jpg, png, format="JPEG", bandList=[1, 2, 3], creationOptions=["QUALITY=86"])


if __name__ == "__main__":
    main(*sys.argv[1:4])
