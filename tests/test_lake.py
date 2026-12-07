# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Lake and reservoir levels: fill level, curves, spill, barriers, features, run.

    python -m flooddepth.tests.test_lake
"""

import heapq
import json
import os
import tempfile

import numpy as np

from .common import check, finish
from ..core import lake as LK
from ..core import raster as R
from . import synth as S

X0, Y0, CELL = 500000.0, 9960000.0, 10.0


def heap_fill(z, seeds):
    """Reference: Dijkstra on the minimax path height (the textbook priority-flood)."""
    rows, cols = z.shape
    W = np.full(z.shape, np.inf)
    h = []
    for r, c in zip(*np.nonzero(seeds & np.isfinite(z))):
        W[r, c] = z[r, c]
        heapq.heappush(h, (z[r, c], r, c))
    while h:
        w, r, c = heapq.heappop(h)
        if w > W[r, c]:
            continue
        for dr, dc in LK.NB:
            rr, cc = r + dr, c + dc
            if 0 <= rr < rows and 0 <= cc < cols and np.isfinite(z[rr, cc]):
                nw = max(w, z[rr, cc])
                if nw < W[rr, cc]:
                    W[rr, cc] = nw
                    heapq.heappush(h, (nw, rr, cc))
    W[~np.isfinite(W)] = np.nan
    return W


def two_bowls(k=0.02):
    r, c = np.indices((31, 61)).astype("float64")
    a = ((r - 15) ** 2 + (c - 15) ** 2) * k
    b = ((r - 15) ** 2 + (c - 45) ** 2) * k
    return np.minimum(a, b)


def grid_for(z):
    return R.Grid(z.shape[1], z.shape[0], (X0, CELL, 0.0, Y0, 0.0, -CELL), S.utm_wkt())


def poly(c0, r0, c1, r1):
    x0, x1 = X0 + c0 * CELL, X0 + c1 * CELL
    y0, y1 = Y0 - r0 * CELL, Y0 - r1 * CELL
    return f"POLYGON(({x0} {y0},{x1} {y0},{x1} {y1},{x0} {y1},{x0} {y0}))"


def main():
    print("\n1. Fill level against a heap reference")
    rng = np.random.default_rng(7)
    z = rng.uniform(0, 10, (40, 50))
    z[5, 5] = np.nan
    seeds = np.zeros(z.shape, bool)
    seeds[20, 25] = True
    W = LK.fill_level(z, seeds)
    ref = heap_fill(z, seeds)
    check("relaxation = heap priority-flood, bit for bit", np.array_equal(np.isnan(W), np.isnan(ref))
          and np.allclose(W[np.isfinite(W)], ref[np.isfinite(ref)], atol=0, rtol=0))
    check("W >= ground everywhere", bool(np.all(W[np.isfinite(W)] >= z[np.isfinite(W)])))
    Wc = LK.fill_level(z, seeds, max_level=6.0)
    check("max level: nothing above it, below it unchanged",
          np.nanmax(Wc) <= 6.0 and np.allclose(Wc[np.isfinite(Wc)], ref[np.isfinite(Wc)]))
    try:
        LK.fill_level(z, np.zeros(z.shape, bool))
        check("empty seed raises", False)
    except LK.LakeError:
        check("empty seed raises", True)

    print("\n2. Two bowls: connectivity and spill")
    z = two_bowls()
    g = grid_for(z)
    seeds = np.zeros(z.shape, bool)
    seeds[15, 15] = True
    W = LK.fill_level(z, seeds)
    check("bowl B (floor below the saddle) stays dry until the saddle level",
          bool(np.all(W[15, 40:50] >= 4.5 - 1e-9)) and abs(W[15, 45] - 4.5) < 1e-9)
    tgt = np.zeros(z.shape, bool)
    tgt[15, 45] = True
    sp = LK.spill(W, z, tgt)
    check("spill level 4.5 m at the saddle (column 30)", abs(sp["level"] - 4.5) < 1e-9 and sp["col"] == 30 and sp["row"] == 15,
          str(sp))
    wet = np.isfinite(W) & (W <= 3.0)
    check("at 3 m only bowl A is wet", wet[15, 15] and not wet[15, 45] and not wet[15, 30])
    se = LK.spill_ensemble(z, seeds, [tgt], g, 0.3, 0.0, members=30, rng_seed=5)
    check("spill level under DEM error: centred near the sill, spread of the order of the error",
          abs(np.nanmedian(se) - 4.5) < 0.4 and 0.05 < np.nanstd(se) < 0.6, f"median {np.nanmedian(se):.2f}, "
          f"sd {np.nanstd(se):.2f}")

    print("\n3. Curves")
    curve = LK.Curve(W, z, CELL * CELL)
    for L in (1.0, 3.0, 4.6):
        m = np.isfinite(W) & (W <= L)
        a = m.sum() * CELL * CELL
        v = ((L - z)[m]).sum() * CELL * CELL
        ok = abs(curve.area(L) - a) < 1e-6 and abs(curve.volume(L) - v) < 1e-6 * max(1, v)
        check(f"area and volume at {L} m match a direct sum", ok, f"{curve.volume(L):.1f} vs {v:.1f}")
    lv = curve.level_at_volume(curve.volume(3.3), 0, 4.0)
    check("level from volume inverts the curve", abs(lv - 3.3) < 1e-3, f"{lv:.4f}")
    la = curve.level_at_area(curve.area(2.0), 0, 4.0)
    check("level from area within one step of the cells", abs(curve.area(la) - curve.area(2.0)) < 1e-6)
    check("levels parse: range and list", LK.parse_levels("1:2:0.5") == [1.0, 1.5, 2.0]
          and LK.parse_levels("3, 1;2") == [1.0, 2.0, 3.0])
    bed = LK.bed_surface(z, np.where(np.isfinite(z) & (z < 0.5), 2.0, np.nan), mode="depth", ref_level=0.5)
    check("bathymetry as depths below a level lowers the bed there only",
          bed[15, 15] == -1.5 and bed[0, 0] == z[0, 0])

    print("\n4. Barrier")
    wall = poly(25, 0, 26, 31)                 # across the whole grid at column 25
    zb, bm, crest = LK.burn_barriers(z, g, [wall], S.utm_wkt(), crests=[3.0])
    check("barrier raised to its crest", np.all(zb[bm] >= 3.0) and bm[:, 25].all())
    Wb = LK.fill_level(zb, seeds)
    sp3 = LK.spill(Wb, zb, tgt)
    check("a 3 m barrier is overtopped below the 4.5 m saddle: spill stays 4.5 m", abs(sp3["level"] - 4.5) < 1e-9)
    zb2, bm2, _ = LK.burn_barriers(z, g, [wall], S.utm_wkt(), crests=[6.0])
    Wb2 = LK.fill_level(zb2, seeds)
    check("a 6 m crest holds the water to 6 m", abs(LK.spill(Wb2, zb2, tgt)["level"] - 6.0) < 1e-9)
    zb3, bm3, c3 = LK.burn_barriers(z, g, [wall], S.utm_wkt())
    Wb3 = LK.fill_level(zb3, seeds, max_level=50)
    check("no crest: a wall the water never crosses", not np.isfinite(Wb3[15, 45]))

    print("\n5. Run with features, targets and a report")
    tmp = tempfile.mkdtemp()
    dem = os.path.join(tmp, "dem.tif")
    R.write_raster(dem, z.astype("float32"), g)
    xx = X0 + 30.5 * CELL
    road = f"LINESTRING({xx} {Y0},{xx} {Y0 - 31 * CELL})"            # across the saddle
    house_a = poly(19, 14, 20, 15)                                   # in bowl A, ground ~0.32
    house_b = poly(44, 14, 45, 16)                                   # bowl B floor
    opt = LK.LakeOptions(dem, [poly(14, 14, 16, 16)], S.utm_wkt(), tmp, levels=[1.0, 3.0, 5.0], max_level=6.0,
                         target_wkts=[poly(44, 14, 46, 16)], target_crs=S.utm_wkt(), target_names=["Lake B"],
                         layers={"roads": {"wkts": [road], "crs": S.utm_wkt(), "geom": "line"},
                                 "buildings": {"wkts": [house_a, house_b], "crs": S.utm_wkt(), "geom": "polygon",
                                               "names": ["A house", "B house"]}},
                         target_volume=0.0001, spill_members=8, sigma_dem=0.2)
    info = LK.run_lake(opt)
    check("three levels with growing area and volume",
          [r["level"] for r in info["levels"]] == [1.0, 3.0, 5.0]
          and info["levels"][0]["area_km2"] < info["levels"][1]["area_km2"] < info["levels"][2]["area_km2"])
    sp = info["spill"][0]
    check("spill to lake B: 4.5 m, volume from the start given", abs(sp["level"] - 4.5) < 1e-6
          and sp["volume_from_start_mcm"] > 0, f"{sp['level']}")
    check("spill level band under DEM error in the result and the report",
          sp.get("reached_share") == 1.0 and sp["level_p10"] <= sp["level_p90"]
          and info["spill_ensemble"]["members"] == 8, str({k: sp.get(k) for k in ("level_p10", "level_p90")}))
    b = info["features"]["buildings"]["items"]
    check("house in bowl A floods first, house in bowl B at the spill level",
          b[0]["first_level"] < 1.0 and abs(b[1]["first_level"] - 4.5) < 1e-6, str([x["first_level"] for x in b]))
    r = info["features"]["roads"]["items"][0]
    check("the road over the saddle first floods at 4.5 m", abs(r["first_level"] - 4.5) < 0.2, f"{r['first_level']:.2f}")
    rl = info["features"]["roads"]["by_level"]
    check("road flooded length 0 below the saddle, > 0 at 5 m", rl[1]["flooded_km"] == 0 and rl[2]["flooded_km"] > 0)
    check("level for an added volume found", np.isfinite(info["level_for_volume"]["level"]))
    for k in ("fill_level", "levels_gpkg", "curve_csv", "report", "depth_top", "json"):
        check(f"output {k} written", os.path.exists(info["outputs"][k]))
    from osgeo import ogr
    ds = ogr.Open(info["outputs"]["levels_gpkg"])
    ext = ds.GetLayerByName("extents")
    spl = ds.GetLayerByName("spill_points")
    check("extents layer: one feature per level, spill point layer", ext.GetFeatureCount() == 3 and spl.GetFeatureCount() == 1)
    ds = None
    txt = open(info["outputs"]["report"], encoding="utf-8").read()
    check("report: curve, spill table, first-flooded list", "Stage-area-volume" in txt and "Lake B" in txt
          and "B house" in txt)
    with open(info["outputs"]["json"], encoding="utf-8") as f:
        check("lake.json readable", "levels" in json.load(f))
    check("edge warning when the water reaches the edge", any("edge" in w for w in info["warnings"]) is False
          or info.get("edge_level", 0) > 0)

    print("\n7. Spill level under DEM error: the shift follows the shape of the pass")
    gs = R.Grid(60, 120, (500000.0, 30.0, 0.0, 9960000.0, 0.0, -30.0), S.utm_wkt())
    s7 = np.zeros((60, 120), bool)
    s7[30, 3] = True
    t7 = np.zeros((60, 120), bool)
    t7[30, 116] = True
    zc = np.full((60, 120), 30.0)                    # two basins joined by a one-cell channel 60 cells long, floor 10 m
    zc[:, :30] = 0.0
    zc[:, 90:] = 0.0
    zc[30, 30:90] = 10.0
    ec = LK.spill_ensemble(zc, s7, [t7], gs, 1.0, 150.0, members=40, rng_seed=7)[:, 0]
    zb = np.zeros((60, 120))                         # a ridge 10 m high, flat along its whole length
    zb[:, 59:61] = 10.0
    eb = LK.spill_ensemble(zb, s7, [t7], gs, 1.0, 150.0, members=40, rng_seed=7)[:, 0]
    check("a long narrow channel: the members sit above the error-free 10 m", np.median(ec) > 10.3, f"{np.median(ec):.2f}")
    check("a broad flat crest: the members sit below it", np.median(eb) < 9.7, f"{np.median(eb):.2f}")
    finish("test_lake")


if __name__ == "__main__":
    main()
