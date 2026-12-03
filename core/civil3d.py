# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Civil 3D-geared exports of a run: LandXML TIN surfaces and feature lines, and a DXF. No QGIS imports.

- Surfaces (LandXML <Surface surfType="TIN">): the ground under and around the flood, the water surface
  (a flood run's wse.tif, or a lake level), from an adaptive TIN of the grid (core.dem_tin, from the LandXML
  Road & Terrain tools): every vertex is a grid node, and the TIN fits the grid within a tolerance.
- Feature lines (Civil 3D PlanFeatures): the flood edge or the lake shore at each level, in 3D.
- DXF (R12, read by AutoCAD, Civil 3D, BricsCAD, QGIS): the same as 3D polylines and 3DFACEs, plus water
  surface contours, on FD-* layers.

The LandXML follows the conventions of the LandXML Road & Terrain tools: northing first, metres, the
EPSG code of the grid, ids from 1.
"""

import contextlib
import html
import json
import math
import os
from datetime import datetime

import numpy as np

from . import raster as R
from .dem_tin import adaptive_tin

CIVIL3D_SOURCE = "Autodesk Civil 3D"


def quoteattr(text):
    """An XML attribute value in double quotes (escapes &, <, >, " and ')."""
    return '"' + html.escape(str(text), quote=True) + '"'


def _fmt(v):
    return f"{float(v):.4f}".rstrip("0").rstrip(".")


# ---------------------------------------------------------------- TIN

def tin(z, grid, tolerance=0.1, max_triangles=300000, mask=None):
    """(points (n, 3) map x, y, z; faces (m, 3)) of an adaptive TIN of z (NaN = no data) within tolerance."""
    zz = np.asarray(z, "float64").copy()
    if mask is not None:
        zz[~mask] = np.nan
    if not np.isfinite(zz).any():
        return np.zeros((0, 3)), np.zeros((0, 3), int)
    nodes, faces = adaptive_tin(zz, tolerance, max_triangles=max_triangles)
    nodes = np.asarray(nodes)
    gt = grid.gt
    x = gt[0] + (nodes[:, 1] + 0.5) * gt[1]
    y = gt[3] + (nodes[:, 0] + 0.5) * gt[5]
    return np.column_stack([x, y, zz[nodes[:, 0], nodes[:, 1]]]), np.asarray(faces, int)


# ---------------------------------------------------------------- LandXML

def surface_xml(name, points, faces, desc=""):
    pts = "".join(f'<P id="{k}">{_fmt(y)} {_fmt(x)} {_fmt(z)}</P>' for k, (x, y, z) in enumerate(points, 1))
    fcs = "".join(f"<F>{a + 1} {b + 1} {c + 1}</F>" for a, b, c in faces)
    d = f" desc={quoteattr(desc)}" if desc else ""
    return (f'<Surface name={quoteattr(name)}{d}><Definition surfType="TIN"><Pnts>{pts}</Pnts>'
            f"<Faces>{fcs}</Faces></Definition></Surface>")


def feature_line_xml(name, points, code=""):
    """A PlanFeature of 3D <Line>s that Civil 3D imports as a (siteless) feature line."""
    def p3(p):
        return f"{_fmt(p[1])} {_fmt(p[0])} {_fmt(p[2])}"
    seg = "".join(f"<Line><Start>{p3(a)}</Start><End>{p3(b)}</End></Line>" for a, b in zip(points, points[1:]))
    props = '<Property label="layer" value="C-TOPO-FEAT"/>'
    if code:
        props += f'<Property label="code" value={quoteattr(code)}/>'

    return (f"<PlanFeature name={quoteattr(name)}><CoordGeom>{seg}</CoordGeom>"
            f'<Feature code="FeatureLine" source="{CIVIL3D_SOURCE}">{props}</Feature></PlanFeature>')


def landxml_text(surfaces, feature_lines, epsg=None, project="FloodDepth"):
    """surfaces: [(name, points, faces, desc)]; feature_lines: [(name, points, code)]."""
    now = datetime.now()
    head = (f'<?xml version="1.0" encoding="UTF-8"?>\n'
            f'<LandXML xmlns="http://www.landxml.org/schema/LandXML-1.2" version="1.2" date="{now:%Y-%m-%d}" '
            f'time="{now:%H:%M:%S}"><Units><Metric linearUnit="meter" areaUnit="squareMeter" volumeUnit="cubicMeter" '
            'angularUnit="decimal degrees" directionUnit="decimal degrees"/></Units>')
    if epsg:
        head += f'<CoordinateSystem epsgCode="{int(epsg)}"/>'
    head += f'<Project name={quoteattr(project)}/><Application name="FloodDepth" manufacturer="QGIS plugin"/>'
    names = [s[0] for s in surfaces]
    if len(set(names)) != len(names):
        raise ValueError("Two surfaces have the same name.")
    if surfaces:
        head += "<Surfaces>" + "".join(surface_xml(*s) for s in surfaces if len(s[2])) + "</Surfaces>"
    lines = [f for f in feature_lines if len(f[1]) >= 2]
    if lines:
        head += ("<PlanFeatures name=\"Siteless FeatureLines\">" + "".join(feature_line_xml(*f) for f in lines)
                 + f'<Feature code="FeatureLines" source="{CIVIL3D_SOURCE}"></Feature></PlanFeatures>')
    return head + "</LandXML>\n"


# ---------------------------------------------------------------- DXF R12

class Dxf(object):
    """A minimal ASCII DXF (AC1009): layers, 3D polylines, 3DFACEs, text."""

    def __init__(self):
        self.layers = {}
        self.ents = []

    def layer(self, name, colour=7):
        name = "".join(ch if ch.isalnum() or ch in "-_$" else "_" for ch in name)[:255]
        self.layers.setdefault(name, int(colour))
        return name

    def polyline3d(self, layer, pts, closed=False, colour=None):
        ly = self.layer(layer, colour or 7)
        e = ["0", "POLYLINE", "8", ly, "66", "1", "10", "0", "20", "0", "30", "0", "70", str(8 | (1 if closed else 0))]
        for p in pts:
            e += ["0", "VERTEX", "8", ly, "10", _fmt(p[0]), "20", _fmt(p[1]), "30", _fmt(p[2] if len(p) > 2 else 0),
                  "70", "32"]
        e += ["0", "SEQEND", "8", ly]
        self.ents.append(e)

    def faces(self, layer, points, faces, colour=8):
        ly = self.layer(layer, colour)
        for a, b, c in faces:
            pa, pb, pc = points[a], points[b], points[c]
            self.ents.append(["0", "3DFACE", "8", ly,
                              "10", _fmt(pa[0]), "20", _fmt(pa[1]), "30", _fmt(pa[2]),
                              "11", _fmt(pb[0]), "21", _fmt(pb[1]), "31", _fmt(pb[2]),
                              "12", _fmt(pc[0]), "22", _fmt(pc[1]), "32", _fmt(pc[2]),
                              "13", _fmt(pc[0]), "23", _fmt(pc[1]), "33", _fmt(pc[2])])

    def text(self, layer, x, y, z, height, value, colour=7):
        ly = self.layer(layer, colour)
        self.ents.append(["0", "TEXT", "8", ly, "10", _fmt(x), "20", _fmt(y), "30", _fmt(z), "40", _fmt(height),
                          "1", str(value)])

    def write(self, path):
        out = ["0", "SECTION", "2", "HEADER", "9", "$ACADVER", "1", "AC1009", "9", "$INSUNITS", "70", "6",
               "0", "ENDSEC", "0", "SECTION", "2", "TABLES", "0", "TABLE", "2", "LAYER", "70", str(len(self.layers))]
        for name, col in self.layers.items():
            out += ["0", "LAYER", "2", name, "70", "0", "62", str(col), "6", "CONTINUOUS"]
        out += ["0", "ENDTAB", "0", "ENDSEC", "0", "SECTION", "2", "ENTITIES"]
        for e in self.ents:
            out += e
        out += ["0", "ENDSEC", "0", "EOF"]
        with open(path, "w", encoding="ascii", errors="replace", newline="\r\n") as f:
            f.write("\n".join(out) + "\n")
        return path


# ---------------------------------------------------------------- lines from rasters

def _rings(mask, grid, simplify=None, min_cells=10):
    """Outer and inner rings (lists of (x, y)) of a mask, simplified to half a cell; rings enclosing fewer
    than min_cells cells (specks, pinholes) are left out."""
    from osgeo import gdal, ogr
    gdal.UseExceptions()
    ogr.UseExceptions()
    mem = gdal.GetDriverByName("MEM").Create("", grid.cols, grid.rows, 1, gdal.GDT_Byte)
    mem.SetGeoTransform(grid.gt)
    mem.SetProjection(grid.wkt)
    b = mem.GetRasterBand(1)
    b.WriteArray(mask.astype("uint8"))
    b.SetNoDataValue(0)
    ds = ogr.GetDriverByName("Memory").CreateDataSource("r")
    lyr = ds.CreateLayer("r", srs=R.srs_from_wkt(grid.wkt), geom_type=ogr.wkbPolygon)
    lyr.CreateField(ogr.FieldDefn("v", ogr.OFTInteger))
    gdal.Polygonize(b, b, lyr, 0, [], callback=None)
    tol = 0.5 * min(grid.cell_x, grid.cell_y) if simplify is None else simplify
    out = []
    amin = min_cells * abs(grid.gt[1] * grid.gt[5])
    for f in lyr:
        g = f.GetGeometryRef().SimplifyPreserveTopology(tol) if tol > 0 else f.GetGeometryRef()
        for k in range(g.GetGeometryCount()):
            ring = g.GetGeometryRef(k)
            pts = ring.GetPoints() or []
            poly = ogr.Geometry(ogr.wkbPolygon)
            poly.AddGeometry(ring)
            if len(pts) >= 4 and poly.GetArea() >= amin:
                out.append([(p[0], p[1]) for p in pts])
    return out


def _sample_nearest(arr, grid, xy, reach=3):
    """Values of arr at points, taking the nearest finite cell within reach cells."""
    out = []
    for x, y in xy:
        r, c = grid.xy_to_rowcol(x, y)
        r, c = int(r), int(c)
        v = float("nan")
        for d in range(reach + 1):
            win = arr[max(r - d, 0):r + d + 1, max(c - d, 0):c + d + 1]
            if win.size and np.isfinite(win).any():
                v = float(np.nanmean(win))
                break
        out.append(v)
    return out


def contours(arr, grid, interval, base=0.0):
    """[(level, [(x, y), ...])] water-surface contours."""
    from osgeo import gdal, ogr
    gdal.UseExceptions()
    mem = R._mem_from_array(np.where(np.isfinite(arr), arr, -9999.0).astype("float32"), grid)
    mem.GetRasterBand(1).SetNoDataValue(-9999.0)
    ds = ogr.GetDriverByName("Memory").CreateDataSource("c")
    lyr = ds.CreateLayer("c", srs=R.srs_from_wkt(grid.wkt), geom_type=ogr.wkbLineString)
    lyr.CreateField(ogr.FieldDefn("id", ogr.OFTInteger))
    lyr.CreateField(ogr.FieldDefn("elev", ogr.OFTReal))
    gdal.ContourGenerate(mem.GetRasterBand(1), float(interval), float(base), [], 1, -9999.0, lyr, 0, 1)
    out = []
    for f in lyr:
        g = f.GetGeometryRef()
        pts = g.GetPoints() or []
        if len(pts) >= 2:
            out.append((f.GetField("elev"), [(p[0], p[1]) for p in pts]))
    return out


# ---------------------------------------------------------------- exports

def _epsg(wkt):
    s = R.srs_from_wkt(wkt)
    with contextlib.suppress(RuntimeError):     # not identified: any authority code it carries is still read
        s.AutoIdentifyEPSG()
    code = s.GetAuthorityCode(None)
    return int(code) if code and code.isdigit() else None


def _pad_mask(mask, cells):
    from . import surface as SF
    return SF.proximity_cells(mask) <= cells if cells > 0 else mask


def export_run(run_dir, out_dir=None, tolerance=0.1, max_triangles=300000, ground_pad_m=200.0,
               contour_interval=0.5, landxml=True, dxf=True, dxf_tin=True):
    """LandXML (ground and water surface TINs, flood edge feature lines) and DXF of a Quick flood depth run."""
    from . import dem as DM
    out_dir = out_dir or run_dir
    with open(os.path.join(run_dir, "run.json"), encoding="utf-8") as f:
        info = json.load(f)
    depth, grid, _ = R.read_band(os.path.join(run_dir, "depth.tif"), 1)
    flood = np.isfinite(depth)
    wse_path = os.path.join(run_dir, "wse.tif")
    if os.path.exists(wse_path):
        wse, _ = R.read_on_grid(wse_path, grid, 1, "near")
    else:
        wse = None
    opts = info.get("options") or {}
    paths = [opts.get("dem_path")] + list(opts.get("dem_tiles") or [])
    src, _ = DM.dem_source([p for p in paths if p])
    dem, _ = R.read_on_grid(src, grid, 1, "bilinear", zero_nodata_auto=True)
    dem = dem.astype("float64")
    if wse is None:
        wse = np.where(flood, dem + depth, np.nan)
    pad = int(math.ceil(ground_pad_m / max(grid.cell_x, 1e-9)))
    around = _pad_mask(flood, pad)
    surfaces = []
    gp, gf = tin(dem, grid, tolerance, max_triangles, around)
    surfaces.append(("FD Ground", gp, gf, f"DEM within {ground_pad_m:g} m of the flood; TIN within {tolerance:g} m"))
    wp, wf = tin(np.where(flood, wse, np.nan), grid, tolerance, max_triangles)
    surfaces.append(("FD Water surface", wp, wf, "Flood water surface (wse.tif)"))
    lines = []
    for k, ring in enumerate(_rings(flood, grid)):
        zs = _sample_nearest(wse, grid, ring)
        zs = [v if math.isfinite(v) else float("nan") for v in zs]
        good = [z for z in zs if math.isfinite(z)]
        fill = float(np.median(good)) if good else 0.0
        lines.append((f"Flood edge {k + 1}", [(x, y, z if math.isfinite(z) else fill) for (x, y), z in zip(ring, zs)],
                      "FLOOD_EDGE"))
    res = {"surfaces": {s[0]: len(s[2]) for s in surfaces}, "feature_lines": len(lines)}
    name = os.path.basename(os.path.normpath(run_dir))
    if landxml:
        p = os.path.join(out_dir, "flood_civil3d.xml")
        with open(p, "w", encoding="utf-8") as f:
            f.write(landxml_text(surfaces, lines, _epsg(grid.wkt), project=f"FloodDepth {name}"))
        res["landxml"] = p
    if dxf:
        d = Dxf()
        for nm, pts, code in lines:
            d.polyline3d("FD-FLOOD-EDGE", pts, closed=True, colour=5)
        if contour_interval:
            for lv, pts in contours(np.where(flood, wse, np.nan), grid, contour_interval):
                d.polyline3d("FD-WSE-CONTOUR", [(x, y, lv) for x, y in pts], colour=4)
        if dxf_tin:
            d.faces("FD-TIN-GROUND", gp, gf, colour=8)
            d.faces("FD-TIN-WATER", wp, wf, colour=150)
        p = os.path.join(out_dir, "flood_civil3d.dxf")
        d.write(p)
        res["dxf"] = p
    return res


def export_lake(lake_dir, out_dir=None, tolerance=0.1, max_triangles=300000, ground_pad_m=200.0,
                landxml=True, dxf=True, dxf_tin=True):
    """LandXML (ground TIN, a flat TIN at the highest level) and DXF (shore at every level, 3D) of a lake run."""
    from . import dem as DM
    out_dir = out_dir or lake_dir
    with open(os.path.join(lake_dir, "lake.json"), encoding="utf-8") as f:
        info = json.load(f)
    W, grid, _ = R.read_band(info["outputs"]["fill_level"], 1)
    W = W.astype("float64")
    src, _ = DM.dem_source(info["dem"])
    dem, _ = R.read_on_grid(src, grid, 1, "bilinear", zero_nodata_auto=True)
    dem = dem.astype("float64")
    levels = [r["level"] for r in info.get("levels", [])] or [info["max_level"]]
    top = max(levels)
    wet = np.isfinite(W) & (W <= top)
    around = _pad_mask(wet, int(math.ceil(ground_pad_m / max(grid.cell_x, 1e-9))))
    gp, gf = tin(dem, grid, tolerance, max_triangles, around)
    lp, lf = tin(np.where(wet, top, np.nan), grid, tolerance, max_triangles)
    surfaces = [("FD Ground", gp, gf, f"DEM around the water at {top:g} m"),
                (f"FD Level {top:g}", lp, lf, f"Water at {top:g} m")]
    lines = []
    for L in levels:
        for k, ring in enumerate(_rings(np.isfinite(W) & (W <= L), grid)):
            lines.append((f"Shore {L:g} m - {k + 1}", [(x, y, L) for x, y in ring], f"SHORE_{L:g}"))
    res = {"surfaces": {s[0]: len(s[2]) for s in surfaces}, "feature_lines": len(lines)}
    if landxml:
        p = os.path.join(out_dir, "lake_civil3d.xml")
        with open(p, "w", encoding="utf-8") as f:
            f.write(landxml_text(surfaces, lines, _epsg(grid.wkt), project="FloodDepth lake levels"))
        res["landxml"] = p
    if dxf:
        d = Dxf()
        for nm, pts, code in lines:
            d.polyline3d(f"FD-SHORE-{code.split('_', 1)[1].replace('.', '_')}", pts, closed=True, colour=5)
        for s in info.get("spill", []):
            if s.get("x") is not None:
                d.text("FD-SPILL", s["x"], s["y"], s["level"], max(grid.cell_x, 5.0) * 2,
                       f"Spill to {s['target']}: {s['level']:.2f} m", colour=1)
        if dxf_tin:
            d.faces("FD-TIN-GROUND", gp, gf, colour=8)
        p = os.path.join(out_dir, "lake_civil3d.dxf")
        d.write(p)
        res["dxf"] = p
    return res
