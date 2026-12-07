# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""FloodDepth's depth surface against an FwDET-style baseline (not shipped in the plugin zip).

FwDET (Cohen et al. 2018, 2019) takes the DEM elevation of the flood-edge
cells, allocates each flooded cell to its nearest edge cell and reads depth
as that elevation minus the ground. The baseline here reproduces that logic
with FloodDepth's own primitives - nearest-edge allocation, the edge level at
the wet edge cell, no outlier screen, no smoothing - so that the comparison
isolates the method choices (inverse-distance surface, edge level halfway up
the step to the first dry cell, outlier screen, slope-aware smoothing). It is
not Cohen's code.

Truth: known water surfaces on a real DEM, the engine gets the extent and the
same DEM (method error only):
  valley trend  - the DEM smoothed over 1.5 km plus an offset flooding 10 % / 25 %
  channel       - water h = 1 / 3 m above the nearest valley-bottom cell
  HAND          - water h = 1 / 3 m above the drainage on GLO-30 HAND (if given)

    python -m flooddepth.benchmarks.fwdet_baseline <site> <dem.tif> [hand.vrt glo30_dem.vrt] [out.json]

Reported per scenario and method: bias, MAE, RMSE, correlation, and the
share of cells within 0.5 m and 1 m of the truth.
"""

import json
import sys

import numpy as np

from ..core import raster as R, stats as ST, surface as SF
from .dem_recovery import SITES, truth, truth_channel, truth_hand

METHODS = {
    "FloodDepth (IDW, edge halfway up the step, outlier screen, smoothing)": {},
    "FwDET-style (nearest edge, edge at the wet cell, no screen, no smoothing)":
        {"interpolation": "nearest", "edge_step": 0.0, "outlier_k": 0, "smooth_radius": 0},
    "FwDET-style + FloodDepth edge level": {"interpolation": "nearest", "outlier_k": 0, "smooth_radius": 0},
    "FwDET-style + inverse distance": {"edge_step": 0.0, "outlier_k": 0, "smooth_radius": 0},
}


def score(d, t):
    e = ST.error_stats(d, t)
    m = np.isfinite(d) & np.isfinite(t)
    a = np.abs(d[m] - t[m])
    e["within_0.5m"] = float(np.mean(a <= 0.5)) if a.size else None
    e["within_1m"] = float(np.mean(a <= 1.0)) if a.size else None
    return e


def main(site, dem_path, hand_path=None, glo_path=None, out_path=None):
    ll = R.srs_from_epsg(4326).ExportToWkt()
    grid, _ = R.analysis_grid(dem_path, SITES[site][0], ll)
    dem = R.read_on_grid(dem_path, grid, 1, "bilinear", zero_nodata_auto=True)[0]
    rad = int(round(1500.0 / grid.cell_x))
    scen = [("valley trend, 10 % flooded", dem, lambda: truth(dem, 0.10, rad)),
            ("valley trend, 25 % flooded", dem, lambda: truth(dem, 0.25, rad)),
            ("channel, water 1 m above the valley bottom", dem, lambda: truth_channel(dem, 1.0, grid)),
            ("channel, water 3 m above the valley bottom", dem, lambda: truth_channel(dem, 3.0, grid))]
    if hand_path and glo_path:
        hand = R.read_on_grid(hand_path, grid, 1, "bilinear")[0]
        glo = R.read_on_grid(glo_path, grid, 1, "bilinear", zero_nodata_auto=True)[0]
        scen += [("HAND, water 1 m above the drainage (GLO-30)", glo, lambda: truth_hand(hand, glo, 1.0)),
                 ("HAND, water 3 m above the drainage (GLO-30)", glo, lambda: truth_hand(hand, glo, 3.0))]
    out = {"site": site, "dem": dem_path.split("/")[-1], "grid": f"{grid.cols}x{grid.rows} @ {grid.cell_x:.1f} m",
           "cases": []}
    for name, z, make in scen:
        wse, flood = make()
        flood &= np.isfinite(z)
        t = np.where(flood, wse - z, np.nan)
        case = {"scenario": name, "flood_km2": float(flood.sum() * grid.cell_area() / 1e6),
                "true_mean_m": float(np.nanmean(t)), "methods": {}}
        for mname, kw in METHODS.items():
            s_, _, _, _ = SF.estimate_surface(z, flood, np.isfinite(z), grid, **kw)
            d, _ = SF.depth_from_surface(s_, z, flood)
            case["methods"][mname] = score(d, t)
        out["cases"].append(case)
        res = {f"m{i}": (round(v["mae_m"], 2), round(v["bias_m"], 2)) for i, v in enumerate(case["methods"].values())}
        print(json.dumps({"scenario": name, "true_mean": round(case["true_mean_m"], 2), **res}), flush=True)
    if out_path:
        with open(out_path, "w") as f:
            json.dump(out, f, indent=1)
    return out


if __name__ == "__main__":
    a = sys.argv[1:]
    js = a[-1] if a[-1].endswith(".json") else None
    a = [x for x in a if x != js]
    main(a[0], a[1], a[2] if len(a) > 3 else None, a[3] if len(a) > 3 else None, js)
