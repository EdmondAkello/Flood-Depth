# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Check a run against observed marks: high-water marks, surveyed flood levels, gauge readings or
reported depths at points. No QGIS imports.

Each mark gives an observed water level (m, same datum as the DEM) or an observed depth (m). The run's
water surface (wse.tif; for a lake run, the level) and depth (depth.tif, with depth_p10 / depth_p90 when
present) are sampled at the mark: the nearest wet cell within a search radius, because a mark on a wall
or a tree at the flood edge often falls on a dry DEM cell.

Scores: bias (mean of run minus observed), MAE, RMSE, and the share of marks whose observed depth lies
inside the run's P10-P90 (the calibration of the uncertainty band; about 80 % is expected).
"""

import html
import math
import os

import numpy as np

from . import raster as R
from . import style as ST


def _nearest_wet(arr, r, c, reach):
    rows, cols = arr.shape
    if 0 <= r < rows and 0 <= c < cols and np.isfinite(arr[r, c]):
        return float(arr[r, c]), 0.0
    best, bd = float("nan"), float("inf")
    for d in range(1, reach + 1):
        r0, r1, c0, c1 = max(r - d, 0), min(r + d + 1, rows), max(c - d, 0), min(c + d + 1, cols)
        if r0 >= r1 or c0 >= c1:
            continue
        win = arr[r0:r1, c0:c1]
        ok = np.isfinite(win)
        if ok.any():
            rr, cc = np.nonzero(ok)
            dist = np.hypot(rr + r0 - r, cc + c0 - c)
            k = int(np.argmin(dist))
            if dist[k] < bd:
                best, bd = float(win[rr[k], cc[k]]), float(dist[k])
            return best, bd
    return best, bd


def check_marks(run_dir, marks, search_m=60.0):
    """marks: [{'x', 'y', 'level' or 'depth', 'name'}] in the run's grid CRS.
    Returns {'items': [...], 'scores': {...}}."""
    depth, grid, _ = R.read_band(os.path.join(run_dir, "depth.tif"), 1)
    wse = None
    p = os.path.join(run_dir, "wse.tif")
    if os.path.exists(p):
        wse, _ = R.read_on_grid(p, grid, 1, "near")
    p10 = p90 = None
    for k, name in (("p10", "depth_p10.tif"), ("p90", "depth_p90.tif")):
        q = os.path.join(run_dir, name)
        if os.path.exists(q):
            a, _ = R.read_on_grid(q, grid, 1, "near")
            if k == "p10":
                p10 = a
            else:
                p90 = a
    reach = max(0, int(math.ceil(search_m / max(grid.cell_x, 1e-9))))
    items = []
    for m in marks:
        r, c = grid.xy_to_rowcol(m["x"], m["y"])
        r, c = int(r), int(c)
        d, dist = _nearest_wet(depth, r, c, reach)
        it = {"name": m.get("name", ""), "x": m["x"], "y": m["y"], "run_depth": d,
              "distance_m": dist * grid.cell_x if math.isfinite(dist) else float("nan"),
              "inside": 0 <= r < grid.rows and 0 <= c < grid.cols}
        if wse is not None:
            it["run_level"], _ = _nearest_wet(wse, r, c, reach)
        if p10 is not None and p90 is not None:
            it["run_p10"], _ = _nearest_wet(np.where(np.isfinite(depth), p10, np.nan), r, c, reach)
            it["run_p90"], _ = _nearest_wet(np.where(np.isfinite(depth), p90, np.nan), r, c, reach)
        if m.get("level") is not None:
            it["obs_level"] = float(m["level"])
            if wse is not None and math.isfinite(it.get("run_level", float("nan"))):
                it["error_m"] = it["run_level"] - it["obs_level"]
                ground = it["run_level"] - d if math.isfinite(d) else float("nan")
                it["obs_depth"] = it["obs_level"] - ground if math.isfinite(ground) else float("nan")
        if m.get("depth") is not None:
            it["obs_depth"] = float(m["depth"])
            if math.isfinite(d):
                it.setdefault("error_m", d - it["obs_depth"])
        od = it.get("obs_depth", float("nan"))
        if "run_p10" in it and math.isfinite(od) and math.isfinite(it["run_p10"]) and math.isfinite(it["run_p90"]):
            it["in_band"] = bool(it["run_p10"] <= od <= it["run_p90"])
        it["matched"] = math.isfinite(d)
        items.append(it)
    e = np.array([it["error_m"] for it in items if math.isfinite(it.get("error_m", float("nan")))])
    band = [it["in_band"] for it in items if "in_band" in it]
    scores = {"n_marks": len(items), "n_scored": int(e.size), "n_dry": sum(1 for it in items if not it["matched"]),
              "bias_m": float(e.mean()) if e.size else float("nan"),
              "mae_m": float(np.abs(e).mean()) if e.size else float("nan"),
              "rmse_m": float(np.sqrt((e ** 2).mean())) if e.size else float("nan"),
              "in_band_share": float(np.mean(band)) if band else None, "n_band": len(band), "search_m": search_m}
    return {"items": items, "scores": scores}


def _n(v, nd=2):
    return "-" if v is None or (isinstance(v, float) and not math.isfinite(v)) else f"{v:,.{nd}f}"


def write_report(path, res, run_name=""):
    s = res["scores"]
    h = [ST.head("FloodDepth - check against observed marks"),
         ST.band("Check against observed marks", [("Run", run_name), ("Marks", f"{s['n_marks']}"),
                                                  ("Search radius", f"{s['search_m']:g} m")],
                 kicker="FloodDepth - validation"),
         "<main class='wrap'>", ST.PRINT_HINT, "<div class='kpis'>",
         f"<div class='kpi'><b>{_n(s['bias_m'])} m</b><span>Bias (run minus observed)</span>"
         f"<small>{s['n_scored']} marks scored</small></div>",
         f"<div class='kpi'><b>{_n(s['rmse_m'])} m</b><span>RMSE</span><small>MAE {_n(s['mae_m'])} m</small></div>"]
    if s["in_band_share"] is not None:
        h.append(f"<div class='kpi'><b>{100 * s['in_band_share']:.0f} %</b><span>Inside P10-P90</span>"
                 f"<small>of {s['n_band']} marks; about 80 % expected</small></div>")
    h.append("</div>")
    if s["n_dry"]:
        h.append(f"<div class='note warn'>{s['n_dry']} mark(s) have no flooded cell within {s['search_m']:g} m: the "
                 "run missed the water there (or the mark is outside the run).</div>")
    h.append("<section class='card keep'><h2><span class='no'>1</span>Marks</h2><table class='grid'><tr><th>Mark</th>"
             "<th>Observed level</th><th>Run level</th><th>Observed depth</th><th>Run depth</th><th>P10-P90</th>"
             "<th>Error</th><th>Offset to wet cell</th></tr>")
    for it in res["items"]:
        band = (f"{_n(it.get('run_p10'))} - {_n(it.get('run_p90'))}" + ("" if it.get("in_band", True) else " ✗")
                if "run_p10" in it else "-")
        h.append(f"<tr><td>{html.escape(str(it['name']))}</td><td>{_n(it.get('obs_level'))}</td>"
                 f"<td>{_n(it.get('run_level'))}</td><td>{_n(it.get('obs_depth'))}</td><td>{_n(it['run_depth'])}</td>"
                 f"<td>{band}</td><td>{_n(it.get('error_m'))}</td><td>{_n(it['distance_m'], 0)} m</td></tr>")
    h.append("</table><p class='sub'>Levels and depths in metres. A mark on dry DEM ground is matched to the nearest "
             "flooded cell within the search radius. Observed levels must be on the DEM's vertical datum.</p></section>")
    page = ST.finish(h, "")
    with open(path, "w", encoding="utf-8") as f:
        f.write(page)
    return path
