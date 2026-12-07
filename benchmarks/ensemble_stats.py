# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Ensemble convergence and DEM-error sensitivity (not shipped in the plugin zip).

Controlled case with a known answer: the truth is a water surface that
follows the valley trend on the reference DEM (as in dem_recovery), with a
target share of the area flooded. The engine sees the extent and a second
DEM (the "test" DEM), so the depth error includes the DEM difference.

(a) convergence : members 20 / 50 / 100 / 200, several seeds. For each run:
    the member P10 / P50 / P90 of flooded area, mean depth and volume, the
    mean P10-P90 band and the share of cells whose true depth lies inside
    it (coverage). The spread across seeds is the Monte Carlo error.
(b) sensitivity : DEM sigma (x 0.5, 1, 1.5, 2 of the preset) and error
    correlation length (50, 150, 500, 1500 m) at a fixed member count.

    python -m flooddepth.benchmarks.ensemble_stats <site> <ref_dem> <test_dem> <scenario> <out.json> [quick]

site: a key of dem_recovery.SITES (its bbox). ref_dem is the truth DEM
(e.g. FABDEM), test_dem the one the engine uses (the same file for a
method-only test). scenario: "valley" (valley trend, 10 % of the box
flooded) or "channel" (water 2 m above the nearest valley-bottom cell).
"""

import json
import sys
import time

import numpy as np

from ..core import raster as R, surface as SF, uncertainty as U
from .dem_recovery import SITES, truth, truth_channel


def summarise(full, us, true_d, flood, grid):
    inside = flood & np.isfinite(full["p10"]) & np.isfinite(true_d)
    cov = float(np.mean((full["p10"][inside] <= true_d[inside]) & (true_d[inside] <= full["p90"][inside])))
    q = lambda xs: [float(np.percentile(xs, p)) for p in (10, 50, 90)]  # noqa: E731
    a = np.asarray(us.get("member_areas_km2") or [], float)
    v = np.asarray(us.get("member_volumes_m3") or [], float) / 1e6
    return {"area_km2_p10_p50_p90": q(a) if a.size else None,
            "volume_Mm3_p10_p50_p90": q(v) if v.size else None,
            "band_mean_m": float(np.nanmean((full["p90"] - full["p10"])[inside])),
            "coverage_p10_p90": cov,
            "method_sd_m": us.get("method_sd_m")}


def main(site, ref_path, test_path, scenario, out_path, quick=False):
    grid, _ = R.analysis_grid(ref_path, SITES[site][0], R.srs_from_epsg(4326).ExportToWkt())
    ref = R.read_on_grid(ref_path, grid, 1, "bilinear", zero_nodata_auto=True)[0]
    test = R.read_on_grid(test_path, grid, 1, "bilinear", zero_nodata_auto=True)[0]
    rad = int(round(1500.0 / grid.cell_x))
    if scenario == "valley":
        wse_t, flood = truth(ref, 0.10, rad)
    else:
        wse_t, flood = truth_channel(ref, 2.0, grid)
    v = np.isfinite(test)
    flood &= v
    true_d = np.where(flood, wse_t - ref, np.nan)
    sig, lab = U.dem_sigma_from_name(test_path)
    out = {"site": site, "scenario": scenario, "ref_dem": ref_path, "test_dem": test_path,
           "grid": f"{grid.cols}x{grid.rows} @ {grid.cell_x:.1f} m",
           "flood_km2": float(flood.sum() * grid.cell_area() / 1e6), "true_mean_m": float(np.nanmean(true_d)),
           "preset_sigma_m": sig, "preset": lab, "convergence": [], "sensitivity": []}
    s_, _, _, _ = SF.estimate_surface(test, flood, v, grid)
    d, _ = SF.depth_from_surface(s_, test, flood)
    out["best_estimate_mae_m"] = float(np.nanmean(np.abs(d - true_d)))

    def ens(members, seed, sigma, corr):
        t = time.time()
        full, us = U.run_ensemble(test, v, grid, flood, members=members, sigma_dem=sigma, corr_m=corr,
                                  edge_shift=1, seed=seed)
        r = summarise(full, us, true_d, flood, grid)
        r.update({"members": members, "seed": seed, "sigma_m": sigma, "corr_m": corr,
                  "seconds": round(time.time() - t, 1)})
        print(json.dumps(r), flush=True)
        return r

    counts = (20, 50) if quick else (20, 50, 100, 200)
    seeds = (1, 2) if quick else (1, 2, 3)
    for m in counts:
        for s in seeds:
            out["convergence"].append(ens(m, s, sig, 150.0))
    m_sens = 20 if quick else 50
    for f in (0.5, 1.0, 1.5, 2.0):
        out["sensitivity"].append(ens(m_sens, 1, sig * f, 150.0))
    for c in (50.0, 500.0, 1500.0):
        out["sensitivity"].append(ens(m_sens, 1, sig, c))
    with open(out_path, "w") as f:
        json.dump(out, f, indent=1)
    return out


if __name__ == "__main__":
    main(*sys.argv[1:6], quick=len(sys.argv) > 6)
