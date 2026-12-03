# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""3D scene: meshes, packing, mud and debris, the HTML page (no browser needed).

    python -m flooddepth.tests.test_scene3d
"""

import json
import os
import re
import tempfile

import numpy as np

from .common import check, finish
from ..core import raster as R
from ..core import scene3d as S3


def main():
    d = tempfile.mkdtemp()
    print("\n1. Packing is lossless")
    a = np.random.default_rng(1).normal(size=(500, 3)).astype("float32")
    check("float positions", np.array_equal(S3.unpack(S3._pack(a, "<f4")), a))
    idx = np.random.default_rng(2).integers(0, 10_000, 3000).astype("uint32")
    check("delta-coded indices", np.array_equal(S3.unpack(S3._pack(idx, "<u4", delta=True)), idx))

    print("\n2. Grid mesh")
    z = np.arange(12, dtype=float).reshape(3, 4)
    keep = np.ones_like(z, bool)
    keep[0, 0] = False
    xyz, faces, _ = S3.grid_mesh(z, keep, 0.0, 30.0, 10.0)
    check("11 vertices, 2 triangles per complete square", len(xyz) == 11 and len(faces) == 2 * 5, f"{len(faces)}")
    check("cell centres in map units", np.allclose(xyz[0, :2], [15.0, 25.0]))

    print("\n3. Scene from arrays: water, mud and debris, lines")
    rows, cols = 120, 160
    yy, xx = np.mgrid[0:rows, 0:cols].astype("float32")
    dem = 1500.0 + 0.02 * yy + 0.002 * (xx - 80) ** 2
    flood = np.abs(xx - 80) < 12
    wse = np.where(flood, dem.min(axis=1, keepdims=True) + 1.5, np.nan)
    depth = np.where(flood, np.maximum(wse - dem, 0), np.nan)
    evid = np.where(flood, 1, 255).astype("uint8")
    evid[:40][flood[:40]] = 3                       # the upper third is mud and debris
    g = R.Grid(cols, rows, (500000.0, 30.0, 0.0, 9900000.0, 0.0, -30.0), R.srs_from_epsg(32737).ExportToWkt())
    road = ["LINESTRING(500300 9898000, 504500 9898200)"]
    info = S3.write_scene(os.path.join(d, "s.html"), g, dem, flood, wse, depth, evidence=evid,
                          lines=[("Road", "Road", road, g.wkt, "#555555")], max_vertices=5000,
                          style={"mud": "#7a5230"})
    page = open(info["path"], encoding="utf-8").read()
    data = json.loads(re.search(r'<script id="scene-data" type="application/json">(.*?)</script>', page, re.S).group(1))
    ids = [s["id"] for s in data["surfaces"]]
    check("terrain, water and mud surfaces", ids == ["terrain", "water", "mud"], str(ids))
    check("level of detail respected", len(S3.unpack(data["meshes"]["terrain"]["positions"])) <= 5000,
          f"step {info['step']}")
    mud_rgb = S3.unpack(data["meshes"]["mud"]["colors"])
    k = mud_rgb[:, 0].astype(float) / 0x7a
    check("mud in the user's colour (shaded by elevation)",
          np.allclose(mud_rgb[:, 2], k * 0x30, atol=2) and k.max() <= 1.01, str(mud_rgb[0]))
    stg = data.get("stage") or {}
    zabs = stg.get("max", 0) + data["origin"][2]
    check("rising-water range: lowest ground to 1 m above the mapped levels (P95)",
          stg and abs(stg["min"] + data["origin"][2] - float(dem.min())) < 0.6
          and abs(zabs - (float(np.nanpercentile(wse, 95)) + 1.0)) < 0.6 and stg["observed"] is not None,
          f"{stg.get('min')} .. {stg.get('max')}")
    check("rising water uses the depth classes", len(stg.get("classes", [])) == len(data["surfaces"][1]["style"]["classes"]))
    wd = S3.unpack(data["meshes"]["water"]["depth"])
    check("water depths carried for the click read-out", np.nanmax(wd) > 0.5 and np.nanmin(wd) >= 0)
    check("road drawn on the terrain", any(ln["name"] == "Road" for ln in data["lines"]))
    check("depth legend on the water", len(data["surfaces"][1]["style"]["classes"]) == 5)
    check("no network in the page", "<script src" not in page and "__SCENE__" not in page)
    check("vertical exaggeration chosen", 1.0 <= info["vertical_exaggeration"] <= 8.0)

    print("\n4. Basemap drape (texture) and places")
    from osgeo import gdal
    hi = os.path.join(d, "basemap.tif")
    b = g.bounds
    ds = gdal.GetDriverByName("GTiff").Create(hi, 960, 720, 3, gdal.GDT_Byte)
    ds.SetGeoTransform((b[0], (b[2] - b[0]) / 960, 0, b[3], 0, -(b[3] - b[1]) / 720))
    ds.SetProjection(g.wkt)
    tex_ = (np.indices((720, 960)).sum(axis=0) % 97).astype("uint8")
    for k in range(3):
        ds.GetRasterBand(k + 1).WriteArray(tex_ + 50 * k)
    ds = None
    pts = ["POINT(502400 9898500)", "POINT(100 100)"]
    info = S3.write_scene(os.path.join(d, "t.html"), g, dem, flood, wse, depth, evidence=evid, max_vertices=5000,
                          drape_path=hi, drape_credit="Esri, Maxar, Earthstar Geographics",
                          points=[(pts, g.wkt, ["Mai Mahiu", "far away"], "#d62728")])
    page = open(info["path"], encoding="utf-8").read()
    data = json.loads(re.search(r'<script id="scene-data" type="application/json">(.*?)</script>', page, re.S).group(1))
    dr = data.get("drape") or {}
    check("drape texture embedded as JPEG", dr.get("image", "").startswith("data:image/jpeg;base64,"))
    check("texture at the basemap's own resolution (5 m), not the mesh's (30 m)",
          abs(info["drape_cell_m"] - 5.0) < 0.2, f"{info['drape_cell_m']} m, {info['drape_texture']} px")
    check("attribution carried to the page", dr.get("credit", "").startswith("Esri"))
    check("texture box spans the scene", dr["box"][2] > dr["box"][0] and dr["box"][3] > dr["box"][1])
    pl = [lb for lb in data["labels"] if lb["kind"] == "poi"]
    check("places inside the scene labelled, outside ones dropped", [lb["text"] for lb in pl] == ["Mai Mahiu"],
          str([lb["text"] for lb in pl]))
    check("each place has a pin", sum(ln["kind"] == "Places" for ln in data["lines"]) == 1)
    check("the scene opens on the basemap; the image stays one click away", data.get("ground_mode") == "basemap"
          and 'value="basemap"' in page)
    flat = os.path.join(d, "flat.tif")
    ds = gdal.GetDriverByName("GTiff").Create(flat, 96, 72, 3, gdal.GDT_Byte)
    ds.SetGeoTransform((b[0], (b[2] - b[0]) / 96, 0, b[3], 0, -(b[3] - b[1]) / 72))
    ds.SetProjection(g.wkt)
    for k, v in enumerate((9, 25, 38)):
        ds.GetRasterBand(k + 1).Fill(v)
    ds = None
    info = S3.write_scene(os.path.join(d, "f.html"), g, dem, flood, wse, depth, max_vertices=5000, drape_path=flat)
    check("a basemap that rendered as one flat colour is not draped", info["drape_texture"] is None)
    up = np.where(np.isfinite(depth), depth + 0.5, np.nan)
    info = S3.write_scene(os.path.join(d, "u.html"), g, dem, flood, wse, depth, max_vertices=5000,
                          stage_stops=[("2020-01-01", float(np.nanmin(wse))), ("2021-01-01", float(np.nanmax(wse)))],
                          stops_title="Dates", upper_depth=up)
    page = open(info["path"], encoding="utf-8").read()
    data = json.loads(re.search(r'<script id="scene-data" type="application/json">(.*?)</script>', page, re.S).group(1))
    st = data.get("stage", {})
    check("named levels on the stage, relative to the origin", [q["label"] for q in st.get("stops", [])]
          == ["2020-01-01", "2021-01-01"] and st.get("stops_title") == "Dates"
          and abs(st["stops"][0]["level"] + data["origin"][2] - float(np.nanmin(wse))) < 1e-2)
    upper = [x for x in data["surfaces"] if x["id"] == "upper"]
    check("P90 shell: a faint surface, off when the scene opens", info["upper_triangles"] > 0 and len(upper) == 1
          and upper[0]["visible"] is False and "upper" in data["meshes"])
    try:
        S3.write_scene(os.path.join(d, "e.html"), g, dem, np.zeros_like(flood), wse, depth)
        check("no flood is refused", False)
    except ValueError:
        check("no flood is refused", True)


if __name__ == "__main__":
    main()

    print("\n9. Drape stretch")
    from ..core.scene3d import stretch_bands
    rng = np.random.default_rng(4)
    raw = [rng.integers(10, 60, (40, 40)).astype("float32") for _ in range(3)]       # 8-bit Raw: reflectance x 255
    out = stretch_bands(raw, True)
    check("image file: 8-bit Raw bands stretched to the full range", min(o.max() for o in out) > 200)
    m0 = [float(r.mean()) for r in raw]
    m1 = [float(o.mean()) for o in out]
    check("one stretch for all bands keeps the colour order", np.argsort(m0).tolist() == np.argsort(m1).tolist())
    check("auto: a dark 8-bit image is stretched", stretch_bands(raw, "auto")[0].max() > 200)
    web = [rng.integers(0, 256, (40, 40)).astype("float32") for _ in range(3)]
    check("auto / False: a rendered basemap is kept as drawn",
          all(np.array_equal(a, b) for a, b in zip(stretch_bands(web, "auto"), web))
          and all(np.array_equal(a, b) for a, b in zip(stretch_bands(web, False), web)))
    refl = [rng.uniform(0.01, 0.3, (40, 40)).astype("float32") for _ in range(3)]
    check("reflectance 0-1 stretched in every mode", all(stretch_bands(refl, m)[0].max() > 200 for m in ("auto", False, True)))
    finish("test_scene3d")
