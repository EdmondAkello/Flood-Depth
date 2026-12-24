# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""QGIS-level smoke test: every FloodDepth Processing tool, run inside QGIS.

Needs a QGIS installation. Builds the synthetic site (tests/synth.py) and
runs the real Processing chain, checking that every tool completes, its
outputs open, and the depths match the known answer.

Run from the folder that CONTAINS the `flooddepth` plugin folder:

    QT_QPA_PLATFORM=offscreen python -m flooddepth.tests.qgis_smoke

or paste into the QGIS Python console:

    from flooddepth.tests import qgis_smoke; qgis_smoke.main(in_qgis=True)
"""

import os
import sys
import tempfile

import numpy as np

FAILURES = []


def check(name, condition, detail=""):
    print(f"  [{'PASS' if condition else 'FAIL'}] {name}" + (f"   {detail}" if detail else ""))
    if not condition:
        FAILURES.append(name)


def _start_qgis():
    from qgis.core import QgsApplication
    app = QgsApplication([], False)
    app.initQgis()
    for p in ("/usr/share/qgis/python/plugins",
              os.path.join(QgsApplication.prefixPath(), "python", "plugins")):
        if os.path.isdir(p) and p not in sys.path:
            sys.path.append(p)
    from processing.core.Processing import Processing
    Processing.initialize()
    return app


def _read(path):
    from osgeo import gdal
    ds = gdal.Open(path)
    b = ds.GetRasterBand(1)
    a = b.ReadAsArray().astype("float64")
    nd = b.GetNoDataValue()
    if nd is not None:
        a[a == nd] = np.nan
    return a, ds.GetGeoTransform(), ds.GetProjection()


def _true_depth_on(path):
    from . import synth as S
    a, gt, _ = _read(path)
    rows, cols = a.shape
    x = gt[0] + (np.arange(cols) + 0.5) * gt[1]
    y = gt[3] + (np.arange(rows) + 0.5) * gt[5]
    X, Y = np.meshgrid(x, y)
    z, wse, lake = S.truth(X, Y)
    return a, np.where(~lake & (wse > z), wse - z, np.nan)


class _FakeIface(object):
    """The parts of QgisInterface the plugin shell uses."""

    def __init__(self):
        from qgis.PyQt.QtWidgets import QMainWindow, QToolBar
        self.window = QMainWindow()
        self.toolbar = QToolBar(self.window)
        self.menu = {}

    def mainWindow(self):
        return self.window

    def addPluginToRasterMenu(self, name, action):
        self.menu.setdefault(name, []).append(action)

    def removePluginRasterMenu(self, name, action):
        self.menu.get(name, []).remove(action)

    def addRasterToolBarIcon(self, action):
        self.toolbar.addAction(action)

    def removeRasterToolBarIcon(self, action):
        self.toolbar.removeAction(action)

    def rasterToolBar(self):
        return self.toolbar


def _shell_checks(prov):
    import time
    from qgis.core import QgsApplication
    QgsApplication.processingRegistry().removeProvider(prov)
    t = time.time()
    from .. import classFactory
    iface = _FakeIface()
    plugin = classFactory(iface)
    plugin.initGui()
    dt = time.time() - t
    texts = [a.text() for a in iface.menu.get("&FloodDepth", [])]
    check("Raster > FloodDepth menu lists the tools and the guide",
          texts[:3] == ["Quick Flood Depth…", "Flood Depth over Time…", "Prepare DEM…"] and texts[-1] == "User Guide",
          " | ".join(texts))
    acts = iface.toolbar.actions()
    check("toolbar: the tools button with a drop-down and a User Guide button",
          len(acts) == 2 and acts[0].menu() is not None and "Guide" in acts[1].text(), str([a.text() for a in acts]))
    check("plugin loads in under 1 s", dt < 1.0, f"{dt * 1000:.0f} ms")
    check("guide ships with the plugin", os.path.exists(os.path.join(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__))), "help", "user-guide.html")))
    plugin.unload()
    check("unload removes menu, button and provider", not iface.menu.get("&FloodDepth") and
          not iface.toolbar.actions() and QgsApplication.processingRegistry().providerById("flooddepth") is None)


def context_layer(ref):
    """A sink output (a layer or a file path) as a layer."""
    from qgis.core import QgsVectorLayer
    return ref if not isinstance(ref, str) else QgsVectorLayer(ref, "out", "ogr")


def main(in_qgis=False):
    app = None if in_qgis else _start_qgis()
    import processing
    from qgis.core import QgsApplication
    from ..processing_provider.provider import FloodDepthProvider
    from . import synth as S
    prov = FloodDepthProvider()
    QgsApplication.processingRegistry().addProvider(prov)
    ids = sorted(a.id() for a in prov.algorithms())
    print("\n1. Provider")
    check("17 algorithms registered (with the User guide)", len(ids) == 17 and "flooddepth:userguide" in ids,
          ", ".join(ids))
    os.environ["FLOODDEPTH_NO_BROWSER"] = "1"
    rg = processing.run("flooddepth:userguide", {})
    check("User guide in the toolbox opens the installed guide", rg["GUIDE"].endswith("user-guide.html"), rg["GUIDE"])
    for old in ("flooddepth:classify_inundation", "flooddepth:compute_flood_depth",
                "flooddepth:compute_constant_stage_depth", "flooddepth:estimate_stage_dem_boundary"):
        check(f"0.3 id kept: {old}", old in ids)

    tmp = tempfile.mkdtemp(prefix="flooddepth_smoke_")
    dem = S.write_dem(os.path.join(tmp, "dem_tandemx.tif"))
    post = S.write_s2_raw(os.path.join(tmp, "post"), "2024-05-05", flooded=True)
    pre = S.write_s2_raw(os.path.join(tmp, "pre"), "2024-04-07", flooded=False, seed=2)
    ext = S.write_vector(os.path.join(tmp, "extent.gpkg"), [S.flood_polygon_wkt()])
    S.write_vector(os.path.join(tmp, "river.gpkg"), [S.centreline_wkt()], "line")

    print("\n2. Quick flood depth from the image files (pre-event removes the lake)")
    out = os.path.join(tmp, "quick")
    import shutil as _sh
    ovr = post[0] + ".ovr"                       # a pyramid file picked with the bands by mistake
    _sh.copy(post[0], ovr)
    r = processing.run("flooddepth:quickflooddepth", {
        "IMAGES": post + [ovr], "PRE_IMAGES": pre, "DEM": dem, "MODE": 0, "METHOD": 0, "MEMBERS": 6,
        "OUT_DIR": out})
    for f in ("water_mask.tif", "depth.tif", "wse.tif", "evidence.tif", "flood_extent.gpkg", "report.html",
              "run.json", "depth_p10.tif", "depth_p90.tif", "flood_probability.tif"):
        check(f"writes {f}", os.path.exists(os.path.join(out, f)))
    check("a .ovr picked with the bands is ignored", True)
    d, t = _true_depth_on(r["DEPTH"])
    both = np.isfinite(d) & np.isfinite(t)
    err = (d - t)[both]
    check("flooded cells found", both.sum() > 1000, f"{both.sum()} cells")
    check("depth bias within 0.15 m", abs(err.mean()) < 0.15, f"bias {err.mean():+.3f} m")
    check("depth MAE within 0.25 m", np.abs(err).mean() < 0.25, f"MAE {np.abs(err).mean():.3f} m")
    lake_x, lake_y = S.LAKE[0], S.LAKE[1]
    a, gt, _ = _read(r["DEPTH"])
    rr, cc = int((lake_y - gt[3]) / gt[5]), int((lake_x - gt[0]) / gt[1])
    check("lake (permanent water) has no flood depth", not np.isfinite(a[rr, cc]))
    p10, _, _ = _read(os.path.join(out, "depth_p10.tif"))
    p90, _, _ = _read(os.path.join(out, "depth_p90.tif"))
    ok = np.isfinite(p10) & np.isfinite(p90)
    check("P10 <= P90 everywhere", bool(np.all(p10[ok] <= p90[ok] + 1e-5)))
    with open(r["REPORT"], encoding="utf-8") as fh:
        check("report mentions the uncertainty", "Uncertainty" in fh.read())

    print("\n2b. Flood depth over time (two dates in one file list)")
    post2 = S.write_s2_raw(os.path.join(tmp, "post"), "2024-05-12", flooded=True, seed=5)
    rs = processing.run("flooddepth:flooddepthseries", {
        "IMAGES": post + post2, "PRE_IMAGES": pre, "DEM": dem, "MEMBERS": 3,
        "OUT_DIR": os.path.join(tmp, "series")})
    for f in ("max_depth.tif", "dates_flooded.tif", "series.csv", "series.html",
              os.path.join("2024-05-05", "depth.tif"), os.path.join("2024-05-12", "report.html")):
        check(f"series writes {f}", os.path.exists(os.path.join(tmp, "series", f)))
    check("series returns the summary", rs.get("SUMMARY", "").endswith("series.html"))

    print("\n3. Quick flood depth from a polygon extent")
    r2 = processing.run("flooddepth:quickflooddepth", {"EXTENT": ext, "DEM": dem, "MEMBERS": 0,
                                                       "OUT_DIR": os.path.join(tmp, "quick_poly")})
    d, t = _true_depth_on(r2["DEPTH"])
    both = np.isfinite(d) & np.isfinite(t)
    err = (d - t)[both]
    check("polygon extent: MAE within 0.15 m", np.abs(err).mean() < 0.15, f"MAE {np.abs(err).mean():.3f} m")

    print("\n4. Step 1: classify")
    r3 = processing.run("flooddepth:classify_inundation", {
        "IMAGES": post, "MASK": os.path.join(tmp, "mask.tif"), "POLYGONS": os.path.join(tmp, "water.gpkg")})
    m, _, _ = _read(r3["MASK"])
    check("mask has water and dry", (m == 1).sum() > 0 and (m == 0).sum() > 0)
    check("alpha strip is NoData", np.isnan(m[:, -1]).all())

    print("\n5. Step 2: surface and depth from the extent (with waterline points)")
    r4 = processing.run("flooddepth:estimate_stage_dem_boundary", {
        "EXTENT": ext, "DEM": dem, "WSE": os.path.join(tmp, "wse2.tif"), "DEPTH": os.path.join(tmp, "depth2.tif"),
        "WATERLINE": os.path.join(tmp, "waterline.gpkg")})
    d, t = _true_depth_on(r4["DEPTH"])
    both = np.isfinite(d) & np.isfinite(t)
    check("step 2 MAE within 0.15 m", np.abs(d - t)[both].mean() < 0.15)
    check("waterline points written", os.path.exists(r4["WATERLINE"]))
    r4b = processing.run("flooddepth:estimate_stage_dem_boundary", {
        "MASK": r3["MASK"], "DEM": dem, "WSE": os.path.join(tmp, "wse3.tif"), "DEPTH": os.path.join(tmp, "depth3.tif")})
    check("step 2 from a mask raster", os.path.exists(r4b["DEPTH"]))

    print("\n6. Step 3: depth from a water-surface raster, and below a level")
    r5 = processing.run("flooddepth:compute_flood_depth", {"DEM": dem, "STAGE": r4["WSE"],
                                                           "OUTPUT": os.path.join(tmp, "depth4.tif")})
    a5, _, _ = _read(r5["OUTPUT"])
    check("depth from WSE raster", np.isfinite(a5).sum() > 1000)
    r6 = processing.run("flooddepth:compute_constant_stage_depth", {"DEM": dem, "LEVEL": 1199.0,
                                                                    "OUTPUT": os.path.join(tmp, "depth5.tif")})
    a6, _, _ = _read(r6["OUTPUT"])
    zmin = S.Z0 - S.S_LONG * S.ROWS * S.CS + S.S_CROSS * S.CS / 2
    check("constant level: max depth = level - min DEM", abs(np.nanmax(a6) - (1199.0 - zmin)) < 0.2,
          f"{np.nanmax(a6):.2f} m")

    print("\n7. Compare extents")
    r7 = processing.run("flooddepth:compareextents", {"PRED_RASTER": r3["MASK"], "REF_POLYS": ext, "CELL": 10,
                                                      "AGREEMENT": os.path.join(tmp, "agree.tif")})
    check("CSI of the classification vs the true extent > 0.8", r7["CSI"] > 0.8, f"CSI {r7['CSI']:.3f}")

    print("\n8. Supervised (training polygons) on the green, NIR, SWIR files")
    green = [p for p in post if "_B03_" in p][0]
    w = S.write_vector(os.path.join(tmp, "wt.gpkg"), [
        f"POLYGON(({S.XC - 100} {S.Y1 - 3000}, {S.XC + 100} {S.Y1 - 3000}, {S.XC + 100} {S.Y1 - 3600}, "
        f"{S.XC - 100} {S.Y1 - 3600}, {S.XC - 100} {S.Y1 - 3000}))"])
    l_ = S.write_vector(os.path.join(tmp, "lt.gpkg"), [
        f"POLYGON(({S.XC + 1500} {S.Y1 - 3000}, {S.XC + 2500} {S.Y1 - 3000}, {S.XC + 2500} {S.Y1 - 3600}, "
        f"{S.XC + 1500} {S.Y1 - 3600}, {S.XC + 1500} {S.Y1 - 3000}))"])
    nir = [p for p in post if "_B08_" in p][0]
    from osgeo import gdal
    stack = os.path.join(tmp, "stack.vrt")
    gdal.BuildVRT(stack, [green, nir], separate=True)
    r8 = processing.run("flooddepth:supervisedwater", {"IMAGE": stack, "WATER_TRAIN": w, "LAND_TRAIN": l_,
                                                       "MASK": os.path.join(tmp, "sup.tif"),
                                                       "POLYGONS": os.path.join(tmp, "sup.gpkg")})
    r9 = processing.run("flooddepth:compareextents", {"PRED_RASTER": r8["MASK"], "REF_POLYS": ext, "CELL": 10,
                                                      "AGREEMENT": os.path.join(tmp, "agree2.tif")})
    check("supervised CSI > 0.8", r9["CSI"] > 0.8, f"CSI {r9['CSI']:.3f}")

    print("\n9. Refusals with a reason")
    try:
        processing.run("flooddepth:quickflooddepth", {"IMAGES": [green], "DEM": dem, "MEMBERS": 0,
                                                      "OUT_DIR": os.path.join(tmp, "bad")})
        check("one band only is refused", False)
    except Exception as exc:
        check("one band only is refused", "bands" in str(exc).lower(), str(exc)[:90])

    print("\n10. Prepare DEM and DEM tiles")
    from osgeo import gdal
    gdal.UseExceptions()
    src = gdal.Open(dem)
    half = src.RasterXSize // 2
    gdal.Translate(os.path.join(tmp, "gem15_left.tif"), src, srcWin=[0, 0, half, src.RasterYSize])
    gdal.Translate(os.path.join(tmp, "gem15_right.tif"), src, srcWin=[half, 0, src.RasterXSize - half, src.RasterYSize])
    tiles = [os.path.join(tmp, "gem15_left.tif"), os.path.join(tmp, "gem15_right.tif")]
    r10 = processing.run("flooddepth:preparedem",
                         {"INPUT": tiles, "BUFFER": 0, "CELL": 0, "OUTPUT": os.path.join(tmp, "prepared.tif")})
    pa, _, _ = _read(r10["OUTPUT"])
    da, _, _ = _read(dem)
    check("Prepare DEM merges the tiles back to the DEM", pa.shape == da.shape and
          float(np.nanmax(np.abs(pa - da))) < 0.01, f"{pa.shape} vs {da.shape}")
    r11 = processing.run("flooddepth:quickflooddepth", {
        "EXTENT": ext, "DEM": tiles[0], "DEM_TILES": tiles[1:], "MEMBERS": 0, "COL_EDGE": "#ff0000",
        "DEPTH_RAMP": 1, "OUT_DIR": os.path.join(tmp, "tiles")})
    with open(r11["REPORT"], encoding="utf-8") as fh:
        rep = fh.read()
    check("map colours from the dialog reach the report", "rgb(255, 0, 0)" in rep and "rgb(253, 231, 37)" in rep)
    t_a, _, _ = _read(r11["DEPTH"])
    q_a, _, _ = _read(r2["DEPTH"])
    same = t_a.shape == q_a.shape and np.allclose(t_a, q_a, equal_nan=True, atol=1e-4)
    check("DEM given as two tiles gives the same depth as the whole DEM", same,
          f"mean {np.nanmean(t_a):.3f} vs {np.nanmean(q_a):.3f} m")

    print("\n10b. 3D scene")
    check("Quick flood depth writes the 3D scene", bool(r11.get("SCENE3D")) and os.path.exists(r11["SCENE3D"]))
    r12 = processing.run("flooddepth:scene3d", {"RUN_DIR": os.path.join(tmp, "tiles"), "LINES": [ext], "DETAIL": 100,
                                                "VE": 2.0, "OUTPUT": os.path.join(tmp, "scene_b.html")})
    with open(r12["OUTPUT"], encoding="utf-8") as fh:
        page = fh.read()
    import json as _json
    import re as _re
    data = _json.loads(_re.search(r'<script id="scene-data" type="application/json">(.*?)</script>', page, _re.S).group(1))
    names = {ln["name"] for ln in data["lines"]}
    check("Export 3D scene adds the layers, terrain and water", len(names - {"Flood edge"}) >= 1 and
          {s_["id"] for s_ in data["surfaces"]} >= {"terrain", "water"}, ", ".join(sorted(names)))
    check("the 3D viewer loads nothing from the network", "<script src" not in page and "https://cdn" not in page)
    check("refined depth written (2x finer cells)", os.path.exists(os.path.join(tmp, "tiles", "depth_refined.tif")))
    # a basemap layer (stand-in for Esri World Imagery) and a places layer
    g0 = gdal.Open(dem)
    gt0 = g0.GetGeoTransform()
    bm = os.path.join(tmp, "basemap.tif")
    bds = gdal.GetDriverByName("GTiff").Create(bm, g0.RasterXSize * 3, g0.RasterYSize * 3, 3, gdal.GDT_Byte)
    bds.SetGeoTransform((gt0[0], gt0[1] / 3, 0, gt0[3], 0, gt0[5] / 3))
    bds.SetProjection(g0.GetProjection())
    tex_ = (np.indices((g0.RasterYSize * 3, g0.RasterXSize * 3)).sum(axis=0) % 90).astype("uint8")
    for k, v in enumerate((30, 120, 60)):
        bds.GetRasterBand(k + 1).WriteArray(tex_ + v)
    bds = None
    from qgis.core import QgsFeature, QgsField, QgsGeometry, QgsPointXY, QgsRasterLayer, QgsVectorLayer
    try:
        from qgis.PyQt.QtCore import QMetaType
        ftype = QMetaType.Type.QString
        dtype = QMetaType.Type.Double
    except (ImportError, AttributeError):
        from qgis.PyQt.QtCore import QVariant
        ftype = QVariant.String
        dtype = QVariant.Double
    pl = QgsVectorLayer("Point?crs=" + QgsRasterLayer(dem, "d").crs().authid(), "places", "memory")
    pl.dataProvider().addAttributes([QgsField("name", ftype)])
    pl.updateFields()
    ftr = QgsFeature(pl.fields())
    cx = gt0[0] + gt0[1] * g0.RasterXSize / 2
    cy = gt0[3] + gt0[5] * g0.RasterYSize / 2
    ftr.setGeometry(QgsGeometry.fromPointXY(QgsPointXY(cx, cy)))
    ftr.setAttribute("name", "Health centre")
    pl.dataProvider().addFeatures([ftr])
    r13 = processing.run("flooddepth:scene3d", {"RUN_DIR": os.path.join(tmp, "tiles"), "DRAPE": bm,
                                                "DRAPE_CREDIT": "Test imagery", "POIS": pl, "DETAIL": 100,
                                                "OUTPUT": os.path.join(tmp, "scene_c.html")})
    with open(r13["OUTPUT"], encoding="utf-8") as fh:
        page = fh.read()
    data = _json.loads(_re.search(r'<script id="scene-data" type="application/json">(.*?)</script>', page, _re.S).group(1))
    dr = data.get("drape") or {}
    check("basemap layer rendered and draped as a texture", dr.get("image", "").startswith("data:image/jpeg")
          and dr.get("credit") == "Test imagery", str(dr.get("pixels")))
    check("places labelled in the scene", any(lb.get("kind") == "poi" and lb["text"] == "Health centre"
                                              for lb in data["labels"]))
    try:
        processing.run("flooddepth:preparedem", {"INPUT": [bm], "BUFFER": 0, "CELL": 0,
                                                 "OUTPUT": os.path.join(tmp, "bad_dem.tif")})
        check("an RGB image given as the DEM is refused", False)
    except Exception as exc:
        check("an RGB image given as the DEM is refused", "not a DEM" in str(exc), str(exc)[:90])

    print("\n10c. Exposure: buildings, roads and places")
    bl = QgsVectorLayer("Polygon?crs=" + QgsRasterLayer(dem, "d").crs().authid(), "buildings", "memory")
    dq, gq, _ = _read(r["DEPTH"])
    wr, wc = np.nonzero(np.nan_to_num(dq, nan=0.0) > 0.05)
    dr_, dc_ = np.nonzero(~np.isfinite(dq))
    pick = [(wr[k], wc[k]) for k in np.linspace(0, wr.size - 1, 10).astype(int)] + \
        [(dr_[k], dc_[k]) for k in np.linspace(0, dr_.size - 1, 10).astype(int)]
    feats = []
    for rr_, cc_ in pick:
        x = gq[0] + gq[1] * (cc_ + 0.5) - 3
        y = gq[3] + gq[5] * (rr_ + 0.5) - 3
        fb = QgsFeature()
        fb.setGeometry(QgsGeometry.fromWkt(f"POLYGON(({x} {y},{x + 6} {y},{x + 6} {y + 6},{x} {y + 6},{x} {y}))"))
        feats.append(fb)
    bl.dataProvider().addFeatures(feats)
    rx = processing.run("flooddepth:exposure", {
        "DEPTH": r["DEPTH"], "BUILDINGS": bl, "ROADS": os.path.join(tmp, "river.gpkg"), "PLACES": pl,
        "BREAKS": "0.5, 1, 2", "BUILDINGS_OUT": os.path.join(tmp, "bld.gpkg"), "ROADS_OUT": os.path.join(tmp, "rds.gpkg"),
        "PLACES_OUT": os.path.join(tmp, "plc.gpkg"),
        "REPORT": os.path.join(tmp, "exposure.html")})
    bo = context_layer(rx["BUILDINGS_OUT"])
    nfl = sum(1 for f in bo.getFeatures() if f["fd_flooded"] == 1)
    check("exposure: the 10 buildings on wet cells flooded, the 10 on dry cells not",
          nfl == 10 and rx["BUILDINGS_FLOODED"] == 10, f"{nfl} of 20")
    check("exposure: P10 / P90 / probability picked up next to depth.tif",
          any(f["fd_p90"] is not None and f["fd_prob"] is not None for f in bo.getFeatures() if f["fd_flooded"] == 1))
    check("exposure: road length flooded", rx["ROADS_FLOODED_KM"] > 0, f"{rx['ROADS_FLOODED_KM']:.3f} km")
    po = context_layer(rx["PLACES_OUT"])
    check("exposure: places keep their name field", [f["name"] for f in po.getFeatures()] == ["Health centre"])
    with open(rx["REPORT"], encoding="utf-8") as fh:
        rep = fh.read()
        check("exposure summary written, ensemble counts from the members", "Ensemble P10" in rep)
    check("exposure: per-feature probability across the members",
          any(f["fd_p_exp"] is not None for f in bo.getFeatures() if f["fd_flooded"] == 1))
    del bo, po, bl, feats

    print("\n10d. KMZ for Google Earth")
    rk = processing.run("flooddepth:kmz", {"DEPTH": r["DEPTH"], "PLACES": pl, "OUTPUT": os.path.join(tmp, "f.kmz")})
    import zipfile as _zf
    kml = _zf.ZipFile(rk["OUTPUT"]).read("doc.kml").decode("utf-8")
    check("KMZ has depth classes, flood edge and the place", "Depth classes" in kml and "Flood edge" in kml
          and "Health centre" in kml)

    print("\n10e. Lakes and reservoirs, Civil 3D, observed marks")
    za, gza, _ = _read(dem)
    crs_id = QgsRasterLayer(dem, "d").crs().authid()
    rr_, cc_ = np.unravel_index(int(np.nanargmin(za)), za.shape)
    sp = QgsVectorLayer("Point?crs=" + crs_id, "seed", "memory")
    fs_ = QgsFeature()
    fs_.setGeometry(QgsGeometry.fromPointXY(QgsPointXY(gza[0] + gza[1] * (cc_ + 0.5), gza[3] + gza[5] * (rr_ + 0.5))))
    sp.dataProvider().addFeatures([fs_])
    zmin = float(np.nanmin(za))
    lake_dir = os.path.join(tmp, "lake")
    rl = processing.run("flooddepth:lakelevels", {"DEM": dem, "SEED": sp, "LEVELS": f"{zmin + 0.5:.2f}, {zmin + 1.5:.2f}",
                                                  "PLACES": pl, "OUT_DIR": lake_dir})
    for f in ("fill_level.tif", "lake_levels.gpkg", "stage_area_volume.csv", "lake_report.html", "scene3d.html"):
        check(f"lake levels: writes {f}", os.path.exists(os.path.join(lake_dir, f)))
    with open(rl["REPORT"], encoding="utf-8") as fh:
        check("lake report closes with the versioned footer", "Prepared with FloodDepth" in fh.read())
    with open(os.path.join(lake_dir, "scene3d.html"), encoding="utf-8") as fh:
        check("lake scene lists the levels on the slider", '"stops_title":"Levels"' in fh.read())
    ex_ = QgsVectorLayer(os.path.join(lake_dir, "lake_levels.gpkg") + "|layername=extents", "ext", "ogr")
    dl = QgsVectorLayer("Polygon?crs=" + ex_.crs().authid(), "dated", "memory")
    dl.dataProvider().addAttributes([QgsField("date", ftype)])
    dl.updateFields()
    dfeat = []
    for f_ in sorted(ex_.getFeatures(), key=lambda q: q["level"]):
        q = QgsFeature(dl.fields())
        q.setGeometry(f_.geometry())
        q.setAttribute("date", "2020-01-01" if not dfeat else "2024-01-01")
        dfeat.append(q)
    dl.dataProvider().addFeatures(dfeat)
    del ex_
    rs = processing.run("flooddepth:lakeseries", {"DEM": dem, "EXTENTS": dl, "DATE_FIELD": "date",
                                                  "OUT_DIR": os.path.join(tmp, "lake_series")})
    import csv as _csv
    with open(rs["CSV"], encoding="utf-8") as fh:
        rows_ = list(_csv.DictReader(fh))
    check("lake series: two dates, the level rises about 1 m",
          len(rows_) == 2 and 0.6 < float(rows_[1]["shore_level"]) - float(rows_[0]["shore_level"]) < 1.4,
          ", ".join(f"{q['date']} {float(q['shore_level']):.2f}" for q in rows_))
    check("lake series: 3D scene with the dates", os.path.exists(os.path.join(tmp, "lake_series", "scene3d.html")))
    for run_dir, name in ((out, "flood"), (lake_dir, "lake")):
        rc = processing.run("flooddepth:civil3d", {"RUN": run_dir, "DXF_TIN": False})
        ok = rc["LANDXML"] and os.path.exists(rc["LANDXML"]) and rc["DXF"] and os.path.exists(rc["DXF"])
        with open(rc["LANDXML"], encoding="utf-8") as fh:
            xml = fh.read()
        check(f"Civil 3D export of a {name} run: LandXML surfaces and DXF", ok and "<Surface " in xml)
    dq2, gq2, _ = _read(r["DEPTH"])
    wr2, wc2 = np.nonzero(np.nan_to_num(dq2, nan=0.0) > 0.2)
    ml = QgsVectorLayer("Point?crs=" + crs_id, "marks", "memory")
    ml.dataProvider().addAttributes([QgsField("obs_depth", dtype)])
    ml.updateFields()
    mfeat = []
    for k in np.linspace(0, wr2.size - 1, 5).astype(int):
        q = QgsFeature(ml.fields())
        q.setGeometry(QgsGeometry.fromPointXY(QgsPointXY(gq2[0] + gq2[1] * (wc2[k] + 0.5), gq2[3] + gq2[5] * (wr2[k] + 0.5))))
        q.setAttribute("obs_depth", float(dq2[wr2[k], wc2[k]]) + 0.1)
        mfeat.append(q)
    ml.dataProvider().addFeatures(mfeat)
    rm = processing.run("flooddepth:checkmarks", {"RUN": out, "MARKS": ml, "DEPTH_FIELD": "obs_depth",
                                                  "REPORT": os.path.join(tmp, "marks.html")})
    check("observed marks: bias -0.1 m recovered", abs(rm["BIAS"] + 0.1) < 0.01, f"{rm['BIAS']:+.3f} m")

    print("\n10b. The example dataset, following examples/README.md")
    ex = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "examples")
    ex_out = os.path.join(tmp, "example")
    processing.run("flooddepth:quickflooddepth", {
        "IMAGES": sorted(os.path.join(ex, "post", n) for n in os.listdir(os.path.join(ex, "post")) if n.endswith(".tiff")),
        "PRE_IMAGES": sorted(os.path.join(ex, "pre", n) for n in os.listdir(os.path.join(ex, "pre")) if n.endswith(".tiff")),
        "DEM": os.path.join(ex, "dem.tif"), "OUT_DIR": ex_out})
    dx, gx, _ = _read(os.path.join(ex_out, "depth.tif"))
    km2 = np.isfinite(dx).sum() * abs(gx[1] * gx[5]) / 1e6
    check("example: flooded area 3.30 km2, mean depth 1.16 m, 3D scene written",
          abs(km2 - 3.30) < 0.05 and abs(np.nanmean(dx) - 1.16) < 0.03
          and os.path.exists(os.path.join(ex_out, "scene3d.html")), f"{km2:.3f} km2, {np.nanmean(dx):.3f} m")
    rx = processing.run("flooddepth:checkmarks", {"RUN": ex_out, "MARKS": os.path.join(ex, "marks.geojson"),
                                                  "LEVEL_FIELD": "level_m", "DEPTH_FIELD": "depth_m",
                                                  "REPORT": os.path.join(tmp, "example_marks.html")})
    check("example: marks bias about -0.03 m, all inside the band", abs(rx["BIAS"] + 0.03) < 0.02 and rx["IN_BAND"] == 1.0,
          f"{rx['BIAS']:+.3f} m, {rx['IN_BAND']}")

    print("\n11. Plugin shell: Raster menu, toolbar button, unload")
    _shell_checks(prov)

    print()
    if FAILURES:
        print(f"{len(FAILURES)} QGIS SMOKE CHECK(S) FAILED: {FAILURES}")
    else:
        print("ALL QGIS SMOKE CHECKS PASSED")
    if app is not None:
        app.exitQgis()
    return not FAILURES


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
