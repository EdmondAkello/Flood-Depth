# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Check against observed marks.

    python -m flooddepth.tests.test_marks
"""

import os
import tempfile

import numpy as np

from .common import check, finish
from ..core import marks as MK
from ..core import raster as R
from . import synth as S

X0, Y0, CELL = 500000.0, 9960000.0, 10.0


def main():
    tmp = tempfile.mkdtemp()
    g = R.Grid(10, 10, (X0, CELL, 0.0, Y0, 0.0, -CELL), S.utm_wkt())
    ground = np.tile(np.arange(10, dtype="float64") * 0.5 + 100.0, (10, 1))    # rises 0.5 m per column
    wse = np.full((10, 10), np.nan)
    wse[:, :6] = 102.0                                                           # water at 102 m over columns 0-5
    depth = np.where(np.isfinite(wse), wse - ground, np.nan)
    depth[depth <= 0] = np.nan
    for name, a in (("depth.tif", depth), ("wse.tif", np.where(np.isfinite(depth), wse, np.nan)),
                    ("depth_p10.tif", depth * 0.5), ("depth_p90.tif", depth * 1.5 + 0.2)):
        R.write_raster(os.path.join(tmp, name), a.astype("float32"), g)

    def xy(c, r):
        return X0 + (c + 0.5) * CELL, Y0 - (r + 0.5) * CELL
    marks = [dict(zip(("x", "y"), xy(1, 3)), level=102.3, name="A"),        # run 0.3 m low
             dict(zip(("x", "y"), xy(0, 5)), depth=1.8, name="B"),          # run depth 2.0
             dict(zip(("x", "y"), xy(6, 5)), level=102.0, name="dry"),      # 3 cells from the last wet column (3)
             dict(zip(("x", "y"), xy(2, 2)), depth=5.0, name="C")]          # far outside the band
    res = MK.check_marks(tmp, marks, search_m=40.0)
    it = {i["name"]: i for i in res["items"]}
    check("level error at a wet cell", abs(it["A"]["error_m"] + 0.3) < 1e-6)
    check("depth error at a wet cell", abs(it["B"]["error_m"] - 0.2) < 1e-6)
    check("a mark on dry ground matched to the nearest wet cell (30 m away)",
          it["dry"]["matched"] and abs(it["dry"]["distance_m"] - 30.0) < 1e-6 and abs(it["dry"]["error_m"]) < 1e-6)
    check("observed depth inside / outside P10-P90", it["B"]["in_band"] and not it["C"]["in_band"])
    s = res["scores"]
    check("scores: 4 scored, RMSE and band share", s["n_scored"] == 4 and s["n_band"] == 4
          and abs(s["in_band_share"] - 0.75) < 1e-9
          and abs(s["rmse_m"] - np.sqrt((0.09 + 0.04 + 0 + 4.0 ** 2) / 4)) < 1e-6, str(s))
    res2 = MK.check_marks(tmp, [dict(zip(("x", "y"), xy(9, 9)), level=101, name="far")], search_m=5.0)
    check("no wet cell within the radius: not matched", not res2["items"][0]["matched"] and res2["scores"]["n_dry"] == 1)
    rp = MK.write_report(os.path.join(tmp, "m.html"), res, "test")
    check("report written", "RMSE" in open(rp, encoding="utf-8").read())
    finish("test_marks")


if __name__ == "__main__":
    main()
