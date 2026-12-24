# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""The example dataset (examples/): the files match their generator, and a run gives the results
that examples/README.md states. No QGIS.

    python -m flooddepth.tests.test_example
"""

import glob
import json
import os
import tempfile

import numpy as np

from .common import check, finish
from ..core import marks as MK
from ..core import raster as R
from ..core.pipeline import QuickOptions, run_quick
from ..examples import make_example as M

HERE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "examples")


def read_marks(path):
    from osgeo import osr
    ct = osr.CoordinateTransformation(M._srs(4326), M._srs(M.EPSG))
    with open(path, encoding="utf-8") as f:
        feats = json.load(f)["features"]
    out = []
    for ft in feats:
        x, y = ct.TransformPoint(*ft["geometry"]["coordinates"])[:2]
        p = ft["properties"]
        out.append({"x": x, "y": y, "name": p["name"], "level": p["level_m"], "depth": p["depth_m"]})
    return out


def main():
    print("\n1. The files are what the generator writes")
    tmp = tempfile.mkdtemp(prefix="fd_example_")
    made = M.make(os.path.join(tmp, "made"))
    names = [made["dem"]] + made["post"] + made["pre"]
    same = []
    for p in names:
        q = os.path.join(HERE, os.path.relpath(p, os.path.join(tmp, "made")))
        (a, ga, _), (b, gb, _) = R.read_band(p), R.read_band(q)
        # one grey level (or 1 cm) of room for another NumPy or PROJ version, on a few edge cells
        off = np.abs(np.asarray(a, float) - np.asarray(b, float)) > 0.011
        same.append(a.shape == b.shape and np.allclose(ga.gt, gb.gt, atol=1e-6) and off.mean() < 0.001)
    check("DEM and 10 bands", len(names) == 11 and all(same), str(same))
    size = sum(os.path.getsize(p) for p in glob.glob(os.path.join(HERE, "**", "*"), recursive=True) if os.path.isfile(p)
               and "__pycache__" not in p)
    check("the dataset stays under 2 MB", size < 2e6, f"{size / 1e6:.2f} MB")

    print("\n2. Marks agree with the known answer")
    marks = read_marks(os.path.join(HERE, "marks.geojson"))
    err = [abs(float(M.truth(m["x"], m["y"])[2]) - m["depth"]) for m in marks]
    check("12 marks, depths within the 1 cm they are written to", len(marks) == 12 and max(err) < 0.011, f"{max(err):.4f}")

    print("\n3. A run with the default settings gives the results in the README")
    out = os.path.join(tmp, "run")
    info = run_quick(QuickOptions(dem_path=os.path.join(HERE, "dem.tif"), out_dir=out,
                                  image_paths=sorted(glob.glob(os.path.join(HERE, "post", "*.tiff"))),
                                  pre_paths=sorted(glob.glob(os.path.join(HERE, "pre", "*.tiff")))), log=None)
    d, g, _ = R.read_band(info["outputs"]["depth"])
    x, y = np.meshgrid(g.gt[0] + (np.arange(g.cols) + 0.5) * g.gt[1], g.gt[3] + (np.arange(g.rows) + 0.5) * g.gt[5])
    _, _, true, pond = M.truth(x, y)
    wet = np.isfinite(d)
    area, vol = wet.sum() * g.cell_area() / 1e6, float(np.nansum(d) * g.cell_area())
    check("flooded area 3.30 km2", abs(area - 3.30) < 0.05, f"{area:.3f}")
    check("volume 3.83 million m3", abs(vol / 1e6 - 3.83) < 0.10, f"{vol / 1e6:.3f}")
    check("mean depth 1.16 m, deepest 2.41 m", abs(np.nanmean(d) - 1.16) < 0.03 and abs(np.nanmax(d) - 2.41) < 0.05,
          f"{np.nanmean(d):.3f} {np.nanmax(d):.3f}")
    both = wet & np.isfinite(true)
    e = (d - true)[both]
    check("against the known depth: bias about -0.03 m, mean error under 0.05 m",
          abs(e.mean() + 0.03) < 0.02 and np.abs(e).mean() < 0.05, f"{e.mean():+.3f} {np.abs(e).mean():.3f}")
    check("the pond is not flood", not wet[pond].any())
    thr = info["classification"]["threshold"]
    check("the threshold is found automatically, not a fallback", thr["method"] == "edge-based Otsu", str(thr))

    print("\n4. The marks check")
    s = MK.check_marks(out, marks)["scores"]
    check("12 of 12 marks scored, bias about -0.03 m, all inside P10-P90", s["n_scored"] == 12 and abs(s["bias_m"] + 0.03) < 0.02
          and s["in_band_share"] == 1.0, str(s))
    finish("test_example")


if __name__ == "__main__":
    main()
