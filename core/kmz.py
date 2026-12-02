# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""KMZ for Google Earth: depth classes, the flood edge, places and a depth
image. Plain KML 2.2 in a zip; no QGIS imports.

Folders
- Depth classes: one placemark per class (polygons, filled with the run's
  depth colours, 70 % opaque), simplified to half a cell.
- Flood edge: the outline of the flood extent.
- Places (optional): pins with depth, P10-P90 and flood probability.
- Depth image (off by default): the depth raster as a ground overlay.
"""

import html
import json
import os
import zipfile

import numpy as np

from . import raster as R
from . import exposure as E

KML_NS = "http://www.opengis.net/kml/2.2"


def _abgr(rgb, alpha=255):
    r, g, b = (int(x) for x in rgb[:3])
    return f"{int(alpha):02x}{b:02x}{g:02x}{r:02x}"


def _ramp_color(v, stops):
    """(r, g, b) of value v on [(value, (r, g, b)), ...]."""
    if v <= stops[0][0]:
        return stops[0][1]
    for (a, ca), (b, cb) in zip(stops[:-1], stops[1:]):
        if v <= b:
            t = (v - a) / (b - a) if b > a else 0.0
            return tuple(int(round(ca[i] + t * (cb[i] - ca[i]))) for i in range(3))
    return stops[-1][1]


def class_colors(breaks, style=None):
    """One colour per depth class: the run's ramp at each class middle."""
    from .report import MapStyle
    st = MapStyle.from_dict(style)
    stops = st.depth_stops()
    edges = [0.0] + list(breaks) + [breaks[-1] * 1.5 if breaks else 3.0]
    return [_ramp_color(0.5 * (edges[i] + edges[i + 1]), stops) for i in range(len(edges) - 1)]


def _ll():
    return R.srs_from_epsg(4326)


def _coords(ring):
    pts = ring.GetPoints() or []
    return " ".join(f"{p[0]:.7f},{p[1]:.7f}" for p in pts)


def _poly_kml(g):
    """<Polygon> elements of an OGR (multi)polygon in lon / lat."""
    from osgeo import ogr
    out = []
    polys = [g] if g.GetGeometryType() in (ogr.wkbPolygon, ogr.wkbPolygon25D) else [
        g.GetGeometryRef(i) for i in range(g.GetGeometryCount())]
    for p in polys:
        if p is None or p.IsEmpty() or p.GetGeometryCount() == 0:
            continue
        s = ["<Polygon><tessellate>1</tessellate><outerBoundaryIs><LinearRing><coordinates>",
             _coords(p.GetGeometryRef(0)), "</coordinates></LinearRing></outerBoundaryIs>"]
        for k in range(1, p.GetGeometryCount()):
            s += ["<innerBoundaryIs><LinearRing><coordinates>", _coords(p.GetGeometryRef(k)),
                  "</coordinates></LinearRing></innerBoundaryIs>"]
        s.append("</Polygon>")
        out.append("".join(s))
    return out


def _line_kml(g):
    from osgeo import ogr
    out = []
    polys = [g] if g.GetGeometryType() in (ogr.wkbPolygon, ogr.wkbPolygon25D) else [
        g.GetGeometryRef(i) for i in range(g.GetGeometryCount())]
    for p in polys:
        for k in range(p.GetGeometryCount() if p is not None else 0):
            out.append("<LineString><tessellate>1</tessellate><coordinates>" + _coords(p.GetGeometryRef(k))
                       + "</coordinates></LineString>")
    return out


def class_polygons(depth, grid, breaks, min_depth=0.0, simplify_m=None):
    """{class index: [OGR polygons in lon / lat]} from a depth array."""
    from osgeo import gdal, ogr, osr
    gdal.UseExceptions()
    ogr.UseExceptions()
    cls = E.depth_class(depth, breaks, min_depth) + 1          # 0 = dry
    mem = gdal.GetDriverByName("MEM").Create("", grid.cols, grid.rows, 1, gdal.GDT_Byte)
    mem.SetGeoTransform(grid.gt)
    mem.SetProjection(grid.wkt)
    b = mem.GetRasterBand(1)
    b.WriteArray(cls.astype("uint8"))
    b.SetNoDataValue(0)
    srs = R.srs_from_wkt(grid.wkt)
    vds = ogr.GetDriverByName("Memory").CreateDataSource("c")
    lyr = vds.CreateLayer("c", srs=srs, geom_type=ogr.wkbPolygon)
    lyr.CreateField(ogr.FieldDefn("v", ogr.OFTInteger))
    gdal.Polygonize(b, b, lyr, 0, [], callback=None)
    ct = osr.CoordinateTransformation(srs, _ll())
    tol = simplify_m if simplify_m is not None else 0.5 * min(grid.cell_x, grid.cell_y) * (
        R.metres_per_degree(0.0) if R.is_geographic(grid.wkt) else 1.0)
    out = {}
    for f in lyr:
        v = f.GetField("v")
        if not v:
            continue
        g = f.GetGeometryRef().Clone()
        if tol > 0:
            g = g.SimplifyPreserveTopology(tol / (R.metres_per_degree(0.0) if R.is_geographic(grid.wkt) else 1.0))
        if g is None or g.IsEmpty():
            continue
        g.Transform(ct)
        out.setdefault(v - 1, []).append(g)
    return out


def _edge_geoms(extent_gpkg, grid, depth):
    """Flood outline polygons in lon / lat: the run's flood_extent layer, else the depth footprint."""
    from osgeo import ogr, osr
    ogr.UseExceptions()
    geoms = []
    if extent_gpkg and os.path.exists(extent_gpkg):
        ds = ogr.Open(extent_gpkg)
        lay = ds.GetLayerByName("flood_extent") or ds.GetLayer(0)
        srs = lay.GetSpatialRef() or R.srs_from_wkt(grid.wkt)
        srs.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
        ct = osr.CoordinateTransformation(srs, _ll())
        for f in lay:
            g = f.GetGeometryRef()
            if g is None or g.IsEmpty():
                continue
            g = g.Clone()
            g.Transform(ct)
            geoms.append(g)
        ds = None
        if geoms:
            return geoms
    polys = class_polygons(np.where(np.isfinite(depth), 1.0, np.nan), grid, (1e9,), -1.0)
    return [g for v in polys.values() for g in v]


def depth_png(depth, grid, style=None, max_px=2048):
    """(PNG bytes, (north, south, east, west)) of the depth raster warped to lon / lat."""
    from osgeo import gdal
    from .report import MapStyle
    gdal.UseExceptions()
    st = MapStyle.from_dict(style)
    src = R._mem_from_array(np.where(np.isfinite(depth), depth, -9999.0).astype("float32"), grid)
    src.GetRasterBand(1).SetNoDataValue(-9999.0)
    w = gdal.Warp("", src, format="MEM", dstSRS="EPSG:4326", resampleAlg="near", dstNodata=-9999.0,
                  width=0, height=0)
    if max(w.RasterXSize, w.RasterYSize) > max_px:
        f = max_px / float(max(w.RasterXSize, w.RasterYSize))
        w = gdal.Warp("", src, format="MEM", dstSRS="EPSG:4326", resampleAlg="near", dstNodata=-9999.0,
                      width=max(1, int(w.RasterXSize * f)), height=max(1, int(w.RasterYSize * f)))
    a = w.GetRasterBand(1).ReadAsArray().astype("float64")
    ok = a > -9998.0
    stops = st.depth_stops()
    rgba = np.zeros(a.shape + (4,), "uint8")
    vals = np.clip(np.where(ok, a, 0.0), 0.0, stops[-1][0])
    xs = [s[0] for s in stops]
    for ch in range(3):
        rgba[..., ch] = np.interp(vals, xs, [s[1][ch] for s in stops]).astype("uint8")
    rgba[..., 3] = np.where(ok, 210, 0)
    mem = gdal.GetDriverByName("MEM").Create("", a.shape[1], a.shape[0], 4, gdal.GDT_Byte)
    for i in range(4):
        mem.GetRasterBand(i + 1).WriteArray(rgba[..., i])
    path = "/vsimem/flooddepth_kmz_depth.png"
    gdal.GetDriverByName("PNG").CreateCopy(path, mem)
    f = gdal.VSIFOpenL(path, "rb")
    gdal.VSIFSeekL(f, 0, 2)
    size = gdal.VSIFTellL(f)
    gdal.VSIFSeekL(f, 0, 0)
    data = gdal.VSIFReadL(1, size, f)
    gdal.VSIFCloseL(f)
    gdal.Unlink(path)
    gt = w.GetGeoTransform()
    west, north = gt[0], gt[3]
    east, south = west + gt[1] * w.RasterXSize, north + gt[5] * w.RasterYSize
    return data, (north, south, east, west)


def _desc_table(rows):
    return ("<table>" + "".join(f"<tr><td><b>{html.escape(str(k))}</b></td><td>{html.escape(str(v))}</td></tr>"
                                for k, v in rows if v not in (None, "")) + "</table>")


def write_kmz(path, depth_path, breaks=E.DEFAULT_BREAKS, places=None, extent_gpkg=None, style=None,
              title=None, min_depth=0.0, image=True):
    """Write a KMZ. places: {'wkts': [...], 'crs': wkt, 'names': [...]} or None.
    Returns {'path', 'classes': {label: polygons}, 'places', 'size_kb'}."""
    run_dir = os.path.dirname(os.path.abspath(depth_path))
    info = {}
    rj = os.path.join(run_dir, "run.json")
    if os.path.exists(rj):
        try:
            with open(rj, encoding="utf-8") as f:
                info = json.load(f)
        except (OSError, ValueError):
            info = {}
    if style is None:
        style = (info.get("options") or {}).get("map_style")
    if extent_gpkg is None:
        cand = os.path.join(run_dir, "flood_extent.gpkg")
        extent_gpkg = cand if os.path.exists(cand) else None
    depth, grid, _ = R.read_band(depth_path, 1)
    depth = depth.astype("float64")
    labels = E.class_labels(breaks)
    cols = class_colors(breaks, style)
    from .report import MapStyle
    st = MapStyle.from_dict(style)
    ca = grid.cell_area() if not R.is_geographic(grid.wkt) else None
    title = title or f"FloodDepth - {os.path.basename(run_dir)}"
    cls_info = info.get("classification") or {}
    d_info = info.get("depth") or {}

    k = [f'<?xml version="1.0" encoding="UTF-8"?><kml xmlns="{KML_NS}"><Document>',
         f"<name>{html.escape(title)}</name><open>1</open>",
         "<description><![CDATA[" + _desc_table([
             ("Image date", cls_info.get("date")), ("Sensor", cls_info.get("sensor")),
             ("Flooded area", f"{d_info['area_km2']:,.2f} km2" if "area_km2" in d_info else ""),
             ("Mean depth", f"{d_info['mean_m']:.2f} m" if "mean_m" in d_info else ""),
             ("FloodDepth", info.get("version", "")),
             ("Note", "Depths are estimates from satellite imagery and a DEM.")]) + "]]></description>"]
    for i, c in enumerate(cols):
        k.append(f"<Style id='c{i}'><LineStyle><color>{_abgr(c, 255)}</color><width>0.5</width></LineStyle>"
                 f"<PolyStyle><color>{_abgr(c, 179)}</color><outline>0</outline></PolyStyle></Style>")
    k.append(f"<Style id='edge'><LineStyle><color>{_abgr(st.edge)}</color><width>2</width></LineStyle>"
             "<PolyStyle><fill>0</fill></PolyStyle></Style>")
    k.append("<Style id='place'><IconStyle><scale>1.1</scale><Icon><href>"
             "http://maps.google.com/mapfiles/kml/paddle/red-circle.png</href></Icon></IconStyle>"
             "<LabelStyle><scale>0.9</scale></LabelStyle></Style>")
    k.append("<Style id='place_dry'><IconStyle><scale>0.9</scale><Icon><href>"
             "http://maps.google.com/mapfiles/kml/paddle/wht-circle.png</href></Icon></IconStyle>"
             "<LabelStyle><scale>0.8</scale></LabelStyle></Style>")

    # depth classes
    polys = class_polygons(depth, grid, breaks, min_depth)
    cls_n = np.bincount((E.depth_class(depth, breaks, min_depth) + 1).ravel(), minlength=len(labels) + 1)[1:]
    k.append("<Folder><name>Depth classes</name><open>1</open>")
    out_classes = {}
    for i, lab in enumerate(labels):
        gs = polys.get(i, [])
        out_classes[lab] = len(gs)
        if not gs:
            continue
        area = f"{cls_n[i] * ca / 1e6:,.3f} km2" if ca else ""
        parts = [p for g in gs for p in _poly_kml(g)]
        k.append(f"<Placemark><name>{html.escape(lab)}</name><styleUrl>#c{i}</styleUrl>"
                 "<description><![CDATA[" + _desc_table([("Depth", lab), ("Area", area)]) + "]]></description>"
                 "<MultiGeometry>" + "".join(parts) + "</MultiGeometry></Placemark>")
    k.append("</Folder>")

    # flood edge
    edges = _edge_geoms(extent_gpkg, grid, depth)
    lines = [ln for g in edges for ln in _line_kml(g)]
    if lines:
        k.append("<Folder><name>Flood edge</name><Placemark><name>Flood edge</name><styleUrl>#edge</styleUrl>"
                 "<MultiGeometry>" + "".join(lines) + "</MultiGeometry></Placemark></Folder>")

    # places
    nplaces = 0
    if places and places.get("wkts"):
        from osgeo import ogr, osr
        comp = E.companions(depth_path)
        surf = E.Surfaces(depth_path, comp["p10"], comp["p90"], comp["prob"])
        items = E.sample_points(surf, places["wkts"], places.get("crs", ""))
        src = R.srs_from_wkt(places["crs"]) if places.get("crs") else R.srs_from_wkt(grid.wkt)
        ct = osr.CoordinateTransformation(src, _ll())
        names = places.get("names") or [""] * len(items)
        k.append("<Folder><name>Places</name>")
        for w, it, nm in zip(places["wkts"], items, names):
            if not w:
                continue
            g = ogr.CreateGeometryFromWkt(w)
            if g is None or g.IsEmpty():
                continue
            g.Transform(ct)
            if g.GetGeometryCount() > 0:
                g = g.GetGeometryRef(0)
            d = it["depth_max"]
            wet = np.isfinite(d) and d > min_depth
            rows = [("Depth", f"{d:.2f} m" if wet else ("dry" if it["inside"] else "outside the run"))]
            if wet and it.get("p10_max") is not None and it.get("p90_max") is not None:
                rows.append(("P10-P90", f"{it['p10_max']:.2f} - {it['p90_max']:.2f} m"))
            if it.get("prob_max") is not None and np.isfinite(it["prob_max"]):
                rows.append(("Flood probability", f"{100 * it['prob_max']:.0f} %"))
            label = str(nm or "")
            k.append(f"<Placemark><name>{html.escape(label)}</name><styleUrl>#{'place' if wet else 'place_dry'}"
                     "</styleUrl><description><![CDATA[" + _desc_table(rows) + "]]></description>"
                     f"<Point><coordinates>{g.GetX():.7f},{g.GetY():.7f}</coordinates></Point></Placemark>")
            nplaces += 1
        k.append("</Folder>")

    png = None
    if image and np.isfinite(depth).any():
        png, (n, s, e, w) = depth_png(depth, grid, style)
        k.append("<GroundOverlay><name>Depth image</name><visibility>0</visibility>"
                 "<Icon><href>files/depth.png</href></Icon>"
                 f"<LatLonBox><north>{n:.7f}</north><south>{s:.7f}</south><east>{e:.7f}</east><west>{w:.7f}</west>"
                 "</LatLonBox></GroundOverlay>")
    k.append("</Document></kml>")
    if not path.lower().endswith(".kmz"):
        path += ".kmz"
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("doc.kml", "".join(k))
        if png is not None:
            z.writestr("files/depth.png", png)
    return {"path": path, "classes": out_classes, "places": nplaces, "edge_lines": len(lines),
            "size_kb": round(os.path.getsize(path) / 1024.0, 1)}
