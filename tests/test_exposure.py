# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Exposure: buildings, roads and places by depth class.

    python -m flooddepth.tests.test_exposure
"""

import os
import tempfile

import numpy as np

from .common import check, finish
from ..core import exposure as E
from ..core import raster as R
from . import synth as S

X0, Y0, CELL = 500000.0, 9960000.0, 10.0


def _write(folder):
    """A 10 x 10 grid of 10 m cells: depth rises 0.25 m per column in the
    left half, dry (NaN) on the right; P10 = 0.5 x depth, P90 = depth + 1,
    probability 0.8 where wet."""
    g = R.Grid(10, 10, (X0, CELL, 0.0, Y0, 0.0, -CELL), S.utm_wkt())
    d = np.full((10, 10), np.nan, "float32")
    d[:, :5] = (np.arange(5) * 0.6 + 0.3)[None, :]          # 0.3, 0.9, 1.5, 2.1, 2.7
    paths = {}
    for k, a in (("depth", d), ("p10", d * 0.5), ("p90", d + 1.0),
                 ("prob", np.where(np.isfinite(d), 0.8, 0.0))):
        p = os.path.join(folder, {"depth": "depth.tif", "p10": "depth_p10.tif", "p90": "depth_p90.tif",
                                  "prob": "flood_probability.tif"}[k])
        R.write_raster(p, a, g, -9999.0, "Float32")
        paths[k] = p
    return g, paths


def cx(col):
    return X0 + (col + 0.5) * CELL


def cy(row):
    return Y0 - (row + 0.5) * CELL


def sq(col, row, half=2.0):
    x, y = cx(col), cy(row)
    return (f"POLYGON(({x - half} {y - half},{x + half} {y - half},{x + half} {y + half},"
            f"{x - half} {y + half},{x - half} {y - half}))")


def main():
    tmp = tempfile.mkdtemp()
    g, p = _write(tmp)
    utm = S.utm_wkt()

    print("\n1. Classes")
    check("default limits parse", E.parse_breaks("") == (0.5, 1.0, 2.0))
    check("limits sorted, unique, positive", E.parse_breaks("2;1, 0.5, 0, 1") == (0.5, 1.0, 2.0))
    check("labels", E.class_labels((0.5, 1, 2)) == ["0-0.5 m", "0.5-1 m", "1-2 m", "> 2 m"])
    c = E.depth_class([0.1, 0.5, 0.7, 3.0, np.nan, 0.0], (0.5, 1, 2))
    check("class index; dry / NaN = -1", c.tolist() == [0, 0, 1, 3, -1, -1])
    try:
        E.parse_breaks("a,b")
        check("bad limits raise", False)
    except ValueError:
        check("bad limits raise", True)
    comp = E.companions(p["depth"])
    check("companion rasters found next to depth.tif", all(comp[k] for k in ("p10", "p90", "prob")))

    print("\n2. Buildings (polygons)")
    wide = "POLYGON((%f %f,%f %f,%f %f,%f %f))" % (cx(1) - 4, cy(8), cx(2) + 4, cy(8), cx(2) + 4, cy(8) - 3,
                                                   cx(1) - 4, cy(8))
    wk = [sq(0, 0), sq(1, 1), sq(3, 2), sq(4, 3), sq(7, 5), None, sq(2, 4, half=0.5), wide]
    res = E.assess(p["depth"], {"buildings": {"wkts": wk, "crs": utm, "geom": "polygon"}},
                   p10_path=comp["p10"], p90_path=comp["p90"], prob_path=comp["prob"])
    it = res["buildings"]["items"]
    s = res["buildings"]["summary"]
    check("one result per feature, in order", len(it) == len(wk))
    check("depths 0.3 / 0.9 / 2.1 / 2.7", [round(it[i]["depth_max"], 2) for i in range(4)] == [0.3, 0.9, 2.1, 2.7])
    check("dry building is not flooded", it[4]["flooded"] == 0 and np.isnan(it[4]["depth_max"]))
    check("no geometry: outside, not flooded", (not it[5]["inside"]) and it[5]["flooded"] == 0)
    check("small footprint sampled", round(it[6]["depth_max"], 2) == 1.5)
    check("footprint over two columns: deepest cell, mean of cells",
          round(it[7]["depth_max"], 2) == 1.5 and round(it[7]["depth_mean"], 2) == 1.2,
          f"{it[7]['depth_max']:.2f} / {it[7]['depth_mean']:.2f}")
    check("counts by class 1 / 1 / 2 / 2", s["best"] == [1, 1, 2, 2], str(s["best"]))
    check("P10 case shallower: 2 / 2 / 2 / 0", s["low"] == [2, 2, 2, 0], str(s["low"]))
    check("P90 case deeper: 0 / 0 / 2 / 4", s["high"] == [0, 0, 2, 4], str(s["high"]))
    check("expected = sum of probabilities (6 x 0.8)", abs(s["expected"] - 4.8) < 1e-6)
    check("7 in the area, 8 total", s["inside"] == 7 and s["total"] == 8)

    print("\n3. Places (points) in another CRS")
    from osgeo import osr
    src = R.srs_from_wkt(utm)
    ll = osr.SpatialReference()
    ll.ImportFromEPSG(4326)
    ll.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    t = osr.CoordinateTransformation(src, ll)
    pts = []
    for col in (0, 4, 8):
        lon, lat, _ = t.TransformPoint(cx(col), cy(5))
        pts.append(f"POINT({lon} {lat})")
    pts.append(f"POINT({lon + 1} {lat})")
    res = E.assess(p["depth"], {"places": {"wkts": pts, "crs": ll.ExportToWkt(), "geom": "point",
                                           "names": ["A", "B", "C", "Far"]}},
                   p10_path=comp["p10"], p90_path=comp["p90"], prob_path=comp["prob"])
    it = res["places"]["items"]
    check("points reprojected and sampled", [round(it[i]["depth_max"], 2) for i in range(2)] == [0.3, 2.7])
    check("dry place / point outside", it[2]["flooded"] == 0 and not it[3]["inside"])
    check("names kept", [x["name"] for x in it] == ["A", "B", "C", "Far"])

    print("\n4. Roads (lines)")
    road = f"LINESTRING({X0} {cy(2)},{X0 + 100} {cy(2)})"
    diag = f"MULTILINESTRING(({cx(0)} {cy(0)},{cx(0)} {cy(9)}),({cx(8)} {cy(0)},{cx(8)} {cy(9)}))"
    res = E.assess(p["depth"], {"roads": {"wkts": [road, diag, None], "crs": utm, "geom": "line"}},
                   p10_path=comp["p10"], p90_path=comp["p90"], prob_path=comp["prob"])
    it = res["roads"]["items"]
    s = res["roads"]["summary"]
    check("road length 100 m, 50 m flooded", abs(it[0]["length_m"] - 100) < 1e-6 and abs(it[0]["flooded_m"] - 50) < 1e-6,
          f"{it[0]['flooded_m']:.2f}")
    check("10 m per class column: 10 / 10 / 10 / 20", [round(v) for v in it[0]["by_class_m"]] == [10, 10, 10, 20],
          str([round(v, 1) for v in it[0]["by_class_m"]]))
    check("expected length 0.8 x 50", abs(it[0]["expected_m"] - 40) < 1e-6)
    check("multiline: 180 m long, 90 m flooded at 0.3 m",
          abs(it[1]["length_m"] - 180) < 1e-6 and abs(it[1]["flooded_m"] - 90) < 1e-6 and round(it[1]["depth_max"], 2) == 0.3)
    check("network totals in km", abs(s["length_km"] - 0.28) < 1e-9 and abs(s["flooded_km"] - 0.14) < 1e-9)
    check("missing road kept, not flooded", it[2]["flooded"] == 0 and it[2]["length_m"] == 0)

    print("\n4b. Depth raster in degrees")
    gg = R.Grid(10, 10, (35.0, 1e-4, 0.0, -0.1, 0.0, -1e-4), ll.ExportToWkt())
    dg = np.full((10, 10), np.nan, "float32")
    dg[:, :5] = 1.0
    R.write_raster(os.path.join(tmp, "geo_depth.tif"), dg, gg)
    lr = f"LINESTRING(35.0 {-0.1 - 2.5e-4},35.001 {-0.1 - 2.5e-4})"
    llw = ll.ExportToWkt()
    lay = {"roads": {"wkts": [lr], "crs": llw, "geom": "line"},
           "buildings": {"wkts": [f"POINT(35.00015 {-0.1 - 5e-4})"], "crs": llw, "geom": "point"}}
    rg = E.assess(os.path.join(tmp, "geo_depth.tif"), lay)
    ig = rg["roads"]["items"][0]
    check("lat / lon grid: road measured in metres (~111 m, half flooded to one 5 m piece)",
          abs(ig["length_m"] - 111.3) < 1.0 and abs(ig["flooded_m"] - 55.65) < 5.6,
          f"{ig['length_m']:.1f} m, {ig['flooded_m']:.1f} m")
    check("lat / lon grid: point sampled", rg["buildings"]["summary"]["flooded"] == 1)

    print("\n5. Report")
    res = E.assess(p["depth"], {"buildings": {"wkts": wk, "crs": utm, "geom": "polygon"},
                                "roads": {"wkts": [road], "crs": utm, "geom": "line"},
                                "places": {"wkts": pts, "crs": ll.ExportToWkt(), "geom": "point",
                                           "names": ["A", "B", "C", "Far"]}},
                   p10_path=comp["p10"], p90_path=comp["p90"], prob_path=comp["prob"])
    rp = E.write_report(os.path.join(tmp, "exposure.html"), res, facts=[("Run", "test")])
    txt = open(rp, encoding="utf-8").read()
    check("report has the three sections and the P10/P90 columns",
          all(k in txt for k in ("Buildings", "Roads", "Places", "Low (P10 depth)", "High (P90 depth)")))
    check("deepest named places listed", "<td>B</td>" in txt and "<td>C</td>" not in txt)
    res2 = E.assess(p["depth"], {"buildings": {"wkts": wk, "crs": utm, "geom": "polygon"}})
    check("without uncertainty rasters: no P10/P90 counts", res2["buildings"]["summary"]["low"] is None
          and res2["buildings"]["summary"]["expected"] is None)
    E.write_report(os.path.join(tmp, "e2.html"), res2)
    check("report without uncertainty writes", os.path.getsize(os.path.join(tmp, "e2.html")) > 1000)
    print("\n5. Ensemble members: exposure counted member by member")
    from ..core import members as MB
    wet, dep = [], []
    for m in range(4):                                       # cell (5,0) wet in members 0-1, (5,1) in 2-3
        w = np.zeros((10, 10), bool)
        d = np.zeros((10, 10), "float32")
        w[0, 0], d[0, 0] = True, 0.3                         # always wet
        if m < 2:
            w[5, 0], d[5, 0] = True, 0.3
        else:
            w[5, 1], d[5, 1] = True, 0.9
        wet.append(w)
        dep.append(d)
    mp = MB.save(os.path.join(tmp, MB.NAME), wet, dep, 0, 0, 1, (10, 10), 7)
    check("members file found next to depth.tif", E.companions(p["depth"])["members"] == mp)
    x0, x1, y0, y1 = cx(0) - 3, cx(1) + 3, cy(5) - 2, cy(5) + 2
    pair = f"POLYGON(({x0} {y0},{x1} {y0},{x1} {y1},{x0} {y1},{x0} {y0}))"
    bw = [sq(0, 0), pair, sq(7, 7)]
    r5 = E.assess(p["depth"], {"buildings": {"wkts": bw, "crs": utm, "geom": "polygon"}}, members_path=mp)
    it5, s5 = r5["buildings"]["items"], r5["buildings"]["summary"]
    check("a footprint wet in different members on different cells: probability 1 (the max-cell rule gives 0.5)",
          abs(it5[1]["prob_exposed"] - 1.0) < 1e-9 and abs(it5[0]["prob_exposed"] - 1.0) < 1e-9
          and it5[2]["prob_exposed"] == 0.0, str([x.get("prob_exposed") for x in it5]))
    check("ensemble count percentiles and expected count from the members",
          s5["members"] == 4 and s5["flooded_p10_p50_p90"] == [2.0, 2.0, 2.0] and abs(s5["expected"] - 2.0) < 1e-9
          and s5["expected_method"].startswith("ensemble"), str(s5.get("flooded_p10_p50_p90")))
    check("per-member depth class: the pair is 0-0.5 m in two members, 0.5-1 m in two",
          s5["by_class_p10_p50_p90"][0][1] == 1.5 and s5["by_class_p10_p50_p90"][1][1] == 0.5,
          str(s5["by_class_p10_p50_p90"]))
    r6 = E.assess(p["depth"], {"buildings": {"wkts": bw, "crs": utm, "geom": "polygon"}}, members_path=mp,
                  min_share=0.6)
    check("minimum share of the footprint: one wet cell of two is not enough at 60 %",
          r6["buildings"]["items"][1]["prob_exposed"] == 0.0 and r6["buildings"]["items"][0]["prob_exposed"] == 1.0)
    road = "LINESTRING(%f %f,%f %f)" % (cx(0) - 5, cy(5), cx(1) + 5, cy(5))
    r7 = E.assess(p["depth"], {"roads": {"wkts": [road], "crs": utm, "geom": "line"}}, members_path=mp)
    s7 = r7["roads"]["summary"]
    check("roads: flooded length per member (10 m in every member), expected = mean",
          abs(s7["expected_km"] - 0.010) < 1e-6 and s7["flooded_km_p10_p50_p90"][1] == 0.01,
          str(s7.get("flooded_km_p10_p50_p90")))
    E.write_report(os.path.join(tmp, "ens.html"), r5)
    with open(os.path.join(tmp, "ens.html"), encoding="utf-8") as fh:
        check("report shows ensemble percentiles", "Ensemble P10" in fh.read())
    finish("test_exposure")


if __name__ == "__main__":
    main()
