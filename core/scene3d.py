# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Interactive 3D scene: one self-contained HTML file (WebGL 2, offline).

The terrain (DEM, draped with the satellite image or a hillshade, permanent
water and doubtful cells painted on it), the water surface coloured by depth,
the flood edge and any reference lines, opened in the 3D viewer of the
LandXML Road & Terrain GIS Tools (same author; `viewer3d.html`): rotate, pan,
zoom, layer switches and opacity, vertical exaggeration, click to read the
level and depth, saved views, PNG and A3 export.

Meshes are regular grids on the analysis grid, block-averaged so the scene
stays within `max_vertices` per surface; they are packed as the viewer
expects (byte-planar, delta-coded indices, gzip, base64). No QGIS imports.
"""

import base64
import gzip
import html
import json
import math
import os
import time

import numpy as np

from . import raster as R
from . import report as RP

TEMPLATE = os.path.join(os.path.dirname(__file__), "viewer3d.html")
MAX_VERTICES = 600_000
MAX_TEXTURE = 4096          # drape texture, pixels on the long side (WebGL 2 guarantees 2048; desktops 16384)
MAX_POIS = 400
_TYPES = {"<f4": "f4", "<u4": "u4", "u1": "u1"}


def _pack(array, dtype, delta=False):
    """An array packed for the viewer (same encoding as the LandXML scene writer)."""
    data = np.ascontiguousarray(array, dtype=dtype)
    components = data.shape[1] if data.ndim == 2 else 1
    flat = data.T.ravel() if components > 1 else data.ravel()
    if delta:
        steps = np.diff(np.concatenate([[0], flat.astype(np.int64)]))
        flat = ((steps << 1) ^ (steps >> 63)).astype("<u4")
    size = flat.dtype.itemsize
    planes = flat.view(np.uint8).reshape(-1, size).T.tobytes() if size > 1 else flat.tobytes()
    return {"z": base64.b64encode(gzip.compress(planes, 6, mtime=0)).decode("ascii"), "t": _TYPES[dtype],
            "c": components, "d": int(bool(delta))}


def unpack(packed):
    """The array back from `_pack` (tests)."""
    dtype = {"f4": "<f4", "u4": "<u4", "u1": "u1"}[packed["t"]]
    raw = np.frombuffer(gzip.decompress(base64.b64decode(packed["z"])), np.uint8)
    size = np.dtype(dtype).itemsize
    flat = raw.reshape(size, -1).T.copy().view(dtype).ravel() if size > 1 else raw.copy()
    if packed["d"]:
        steps = flat.astype(np.int64)
        flat = np.cumsum((steps >> 1) ^ -(steps & 1)).astype(dtype)
    c = packed["c"]
    return flat.reshape(c, -1).T.copy() if c > 1 else flat


def _block_nanmean(a, step):
    rows, cols = a.shape
    br, bc = -(-rows // step), -(-cols // step)
    pad = np.full((br * step, bc * step), np.nan, dtype="float64")
    pad[:rows, :cols] = a
    blk = pad.reshape(br, step, bc, step)
    with np.errstate(invalid="ignore"):
        n = np.isfinite(blk).sum(axis=(1, 3))
        s = np.nansum(blk, axis=(1, 3))
        return np.where(n > 0, s / np.maximum(n, 1), np.nan)


def _block_nanmin(a, step):
    rows, cols = a.shape
    br, bc = -(-rows // step), -(-cols // step)
    pad = np.full((br * step, bc * step), np.inf, dtype="float64")
    pad[:rows, :cols] = np.where(np.isfinite(a), a, np.inf)
    m = pad.reshape(br, step, bc, step).min(axis=(1, 3))
    return np.where(np.isfinite(m), m, np.nan)


def _block_frac(mask, step):
    return _block_nanmean(np.where(np.isfinite(mask.astype("float64")), mask.astype("float64"), np.nan), step)


def grid_mesh(z, keep, x0, y0, cell):
    """Vertices (x, y, z) at the cells of `z` where `keep`, and two triangles
    per square whose four corners are kept. Returns (xyz, faces, index map)."""
    rows, cols = z.shape
    ok = keep & np.isfinite(z)
    idx = np.full(z.shape, -1, dtype=np.int64)
    rr, cc = np.nonzero(ok)
    idx[rr, cc] = np.arange(rr.size)
    xyz = np.column_stack([x0 + (cc + 0.5) * cell, y0 - (rr + 0.5) * cell, z[rr, cc]])
    a, b = idx[:-1, :-1], idx[:-1, 1:]
    c, d = idx[1:, :-1], idx[1:, 1:]
    quad = (a >= 0) & (b >= 0) & (c >= 0) & (d >= 0)
    f1 = np.column_stack([a[quad], c[quad], b[quad]])
    f2 = np.column_stack([b[quad], c[quad], d[quad]])
    return xyz, np.vstack([f1, f2]), idx


def _classes(stops, unit="m"):
    out = []
    for i, (v, c) in enumerate(stops):
        hi = stops[i + 1][0] if i + 1 < len(stops) else None
        lab = f"{v:g}–{hi:g} {unit}" if hi is not None else f"> {v:g} {unit}"
        out.append({"low": float(v), "high": None if hi is None else float(hi),
                    "color": "#{:02x}{:02x}{:02x}".format(*[int(x) for x in c]), "label": lab})
    return out


def _ring_lines(wkts, crs_wkt, grid_wkt, simplify):
    """Polylines (list of Nx2 arrays) of the outlines of polygons / the lines given as WKT."""
    from osgeo import ogr, osr
    out = []
    ct = None
    if crs_wkt and grid_wkt:
        src, dst = R.srs_from_wkt(crs_wkt), R.srs_from_wkt(grid_wkt)
        if not src.IsSame(dst):
            ct = osr.CoordinateTransformation(src, dst)
    for w in wkts or []:
        g = ogr.CreateGeometryFromWkt(w)
        if g is None:
            continue
        if ct is not None:
            g.Transform(ct)
        if simplify:
            g = g.SimplifyPreserveTopology(simplify)
        stack = [g]
        while stack:
            h = stack.pop()
            n = h.GetGeometryCount()
            if n:
                stack.extend(h.GetGeometryRef(i) for i in range(n))
            elif h.GetPointCount() > 1:
                out.append(np.array([h.GetPoint_2D(i) for i in range(h.GetPointCount())], float))
    return out


def _native_cell_m(path, grid_wkt):
    g = R.grid_of(path)
    c = min(g.cell_x, g.cell_y)
    if R.is_geographic(g.wkt):
        return c * 111320.0
    return c * (R.srs_from_wkt(g.wkt).GetLinearUnits() or 1.0)


def _stretch(a):
    """Bands that are not 8-bit (reflectance, 16-bit) stretched 2-98 % to 0-255."""
    fin = a[np.isfinite(a)]
    if fin.size == 0:
        return np.zeros(a.shape, "float32")
    if fin.max() <= 255 and fin.min() >= 0 and (fin.max() > 2):
        return np.nan_to_num(a, nan=0.0)
    lo, hi = np.percentile(fin, [2, 98])
    return np.clip(255.0 * (np.nan_to_num(a, nan=lo) - lo) / max(hi - lo, 1e-9), 0, 255)


DARK_P98 = 128.0     # an 8-bit image whose 98th percentile is below this is raw reflectance, not a rendered map


def stretch_bands(bands, mode="auto"):
    """0-255 display bands. mode True: one 2-98 % stretch over all bands together (keeps the colour
    balance; for image files such as Sentinel Hub 8-bit Raw bands, reflectance x 255, which QGIS
    renders without a stretch and so look dark). False: as they are (rendered web basemaps).
    'auto': non-8-bit bands stretched each; 8-bit kept unless the image is dark (98th percentile of
    all bands below DARK_P98), then stretched together."""
    fin = np.concatenate([b[np.isfinite(b)] for b in bands]) if bands else np.zeros(0)
    if fin.size == 0:
        return [np.zeros(b.shape, "float32") for b in bands]
    byte = fin.min() >= 0 and 2 < fin.max() <= 255
    if mode == "auto":
        if not byte:
            return [_stretch(b) for b in bands]
        mode = bool(np.percentile(fin, 98) < DARK_P98)
    if not mode:
        return [np.nan_to_num(b, nan=0.0) if byte else _stretch(b) for b in bands]
    lo, hi = np.percentile(fin, [2, 98])
    return [np.clip(255.0 * (np.nan_to_num(b, nan=lo) - lo) / max(hi - lo, 1e-9), 0, 255) for b in bands]


def drape_image(drape_path, box_grid, max_px=MAX_TEXTURE, stretch="auto"):
    """(H x W x 3 uint8 texture of `drape_path` on `box_grid`'s extent, Grid of the texture).

    The texture cell is the finer of the source's own cell and the extent /
    `max_px`: a 0.5 m basemap over a 5 km scene gives a 4096 px texture."""
    b = box_grid.bounds
    w, h = b[2] - b[0], b[3] - b[1]
    try:
        native = _native_cell_m(drape_path, box_grid.wkt)
    except R.RasterError:
        native = 0.0
    cell = max(native, max(w, h) / float(max_px), 1e-6)
    nx, ny = max(2, int(round(w / cell))), max(2, int(round(h / cell)))
    tg = R.Grid(nx, ny, (b[0], w / nx, 0.0, b[3], 0.0, -h / ny), box_grid.wkt)
    bands, empty = [], None
    count = R.data_band_count(R.open_dataset(drape_path))
    for k in ((1, 2, 3) if count >= 3 else (1, 1, 1)):
        a = R.warp_file(drape_path, k, tg, "bilinear")
        if a is None:
            return None, tg
        e = ~np.isfinite(a)
        empty = e if empty is None else (empty & e)
        bands.append(a)
    tex = np.clip(np.dstack(stretch_bands(bands, stretch)), 0, 255).astype("uint8")
    drape_image.empty = empty      # cells the basemap does not cover (filled from the vertex colours later)
    return tex, tg


def _jpeg_data_url(rgb, quality=85):
    from osgeo import gdal
    h, w, _ = rgb.shape
    mem = gdal.GetDriverByName("MEM").Create("", w, h, 3, gdal.GDT_Byte)
    for i in range(3):
        mem.GetRasterBand(i + 1).WriteArray(rgb[:, :, i])
    name = f"/vsimem/flooddepth_drape_{os.getpid()}_{id(rgb)}.jpg"
    with R.quiet():
        gdal.GetDriverByName("JPEG").CreateCopy(name, mem, options=[f"QUALITY={int(quality)}"])
    f = gdal.VSIFOpenL(name, "rb")
    gdal.VSIFSeekL(f, 0, 2)
    size = gdal.VSIFTellL(f)
    gdal.VSIFSeekL(f, 0, 0)
    data = gdal.VSIFReadL(1, size, f)
    gdal.VSIFCloseL(f)
    for n in (name, name + ".aux.xml"):
        if gdal.VSIStatL(n) is not None:
            gdal.Unlink(n)
    return "data:image/jpeg;base64," + base64.b64encode(data).decode("ascii")


def _paint(tex, mask, color, keep):
    """Blend `color` into the texture where the (coarse) `mask` is set."""
    if mask is None or not mask.any():
        return
    th, tw = tex.shape[:2]
    rr = np.minimum((np.arange(th) * mask.shape[0]) // th, mask.shape[0] - 1)
    cc = np.minimum((np.arange(tw) * mask.shape[1]) // tw, mask.shape[1] - 1)
    m = mask[rr[:, None], cc[None, :]]
    tex[m] = (keep * tex[m] + (1.0 - keep) * np.array(color, float)).astype("uint8")


def _points(points, grid_wkt):
    """[(x, y, label, color)] in the grid CRS from [(wkts, crs_wkt, labels, color)]."""
    from osgeo import ogr, osr
    out = []
    for wkts, crs, labels, color in points or []:
        ct = None
        if crs and grid_wkt:
            a, b = R.srs_from_wkt(crs), R.srs_from_wkt(grid_wkt)
            if not a.IsSame(b):
                ct = osr.CoordinateTransformation(a, b)
        for w, lab in zip(wkts, labels):
            g = ogr.CreateGeometryFromWkt(w) if w else None
            if g is None:
                continue
            if ct is not None:
                g.Transform(ct)
            if g.GetGeometryCount():
                g = g.GetGeometryRef(0)
            if g.GetPointCount() < 1:
                continue
            out.append((g.GetX(0), g.GetY(0), str(lab if lab is not None else "").strip(), color))
    return out


def fill_template(title, data, review=None):
    """The viewer page with the scene and the review notes in it. Each placeholder is filled exactly once,
    in its own script tag, so the viewer's own code (which mentions them) is left alone."""
    with open(TEMPLATE, encoding="utf-8") as f:
        template = f.read()
    payload = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    notes = json.dumps(review or {"version": 1, "comments": [], "views": []}, ensure_ascii=False,
                       separators=(",", ":")).replace("<", "\\u003c")
    holder = '<script id="review-data" type="application/json">__REVIEW__</script>'
    scene_holder = '<script id="scene-data" type="application/json">__SCENE__</script>'
    head, rest = template.split(scene_holder, 1)
    middle, tail = rest.split(holder, 1)
    return (head.replace("__TITLE__", html.escape(title), 1) + scene_holder.replace("__SCENE__", payload)
            + middle + holder.replace("__REVIEW__", notes) + tail)


def stage_range(terrain_z, water_levels, origin_z, cell, stops):
    """Slider range for the rising-water sweep (a constant level over the terrain mesh): from the
    lowest terrain to 1 m above the 95th percentile of the mapped water levels (a few upland water
    cells would otherwise stretch the range far above the floodplain), or to the terrain's 75th
    percentile when no water is mapped. Levels relative to the scene origin; `observed` is the
    median mapped water level. The viewer also takes a typed level outside the range."""
    tz = np.asarray(terrain_z, "float64")
    tz = tz[np.isfinite(tz)]
    if tz.size < 3:
        return None
    lo = float(np.min(tz))
    wl = None if water_levels is None else np.asarray(water_levels, "float64")
    wl = None if wl is None or not np.isfinite(wl).any() else wl[np.isfinite(wl)]
    top = float(np.percentile(wl, 95)) + 1.0 if wl is not None else float(np.percentile(tz, 75))
    top = min(max(top, lo + 0.5), float(np.max(tz)))
    obs = float(np.median(wl)) if wl is not None else None
    return {"min": round(lo - origin_z, 3), "max": round(top - origin_z, 3),
            "observed": None if obs is None else round(obs - origin_z, 3), "cell": float(cell),
            "classes": _classes(stops)}


def write_scene(path, grid, dem, flood, wse, depth, evidence=None, other=None, backdrop=None, style=None,
                extent_wkts=None, extent_crs=None, lines=None, title="Flood depth - 3D scene",
                max_vertices=MAX_VERTICES, vertical_exaggeration=None, drape_path=None, drape_credit=None,
                points=None, drape_stretch="auto", review=None, stage_fill=None, stage_seed=None,
                stage_limits=None, water_name=None, stage_stops=None, stops_title=None, upper_depth=None,
                upper_name=None):
    """Write the 3D scene HTML. `lines`: [(name, kind, wkts, crs_wkt, '#rrggbb')] drawn on the
    terrain (connectivity features, area of interest). `drape_path`: a georeferenced RGB image
    (e.g. a basemap rendered by QGIS) draped as a texture at its own resolution, with
    `drape_credit` shown in the corner. `points`: [(wkts, crs_wkt, labels, '#rrggbb')] - places
    (towns, schools, hospitals) shown as labelled pins. `stage_stops`: [(label, level)] - named levels
    (a lake series' dates, a lake run's levels) the viewer steps through. `upper_depth`: the P90 depth,
    drawn as a faint shell over the ground where the upper bound floods. Returns a dict with what was
    written."""
    st = RP.MapStyle.from_dict(style)
    flood = np.asarray(flood, bool)
    if not flood.any():
        raise ValueError("No flood cells: nothing to show in 3D.")
    r0, r1, c0, c1 = _window(flood)
    win = (slice(r0, r1), slice(c0, c1))
    step = max(1, int(math.ceil(math.sqrt((r1 - r0) * (c1 - c0) / float(max_vertices)))))
    cell = grid.cell_x * step
    x0 = grid.gt[0] + c0 * grid.gt[1]
    y0 = grid.gt[3] + r0 * grid.gt[5]
    z = _block_nanmean(np.asarray(dem, "float64")[win], step)
    fl = _block_frac(flood[win], step) >= 0.5
    ws = _block_nanmean(np.where(flood, wse, np.nan)[win], step)
    dp = _block_nanmean(np.where(flood, depth, np.nan)[win], step)

    # terrain colours: the image (or hillshade + tint), permanent water and doubtful cells painted on
    sub = R.Grid(z.shape[1], z.shape[0], (x0, cell, 0.0, y0, 0.0, -cell), grid.wkt)
    rgb, drape = None, "hillshade and elevation tint"
    tex = tex_grid = None
    if drape_path:
        try:
            tex, tex_grid = drape_image(drape_path, sub, stretch=drape_stretch)
            if tex is not None and float(tex.reshape(-1, 3).std(axis=0).max()) < 2.0:
                tex = None     # a flat colour: the basemap did not render (no tiles came back)
            if tex is not None and backdrop is None:
                # no satellite image: the basemap also gives the vertex colours
                rgb = np.dstack([R.warp_array(tex.astype("float32")[:, :, i], tex_grid, sub, "average") / 255.0
                                 for i in range(3)])
                drape = drape_credit or os.path.basename(str(drape_path))
        except (R.RasterError, RuntimeError, ValueError):
            tex = None
    if backdrop is not None:
        try:
            bd = backdrop(sub)
            if bd is not None:
                rgb, drape = bd[0], bd[1]
        except Exception:  # noqa: BLE001 - the scene must not fail on the drape
            rgb = None
    if tex is not None:
        drape = f"{drape_credit or 'basemap'} (switch to '{drape}' under Ground colour)"
    if rgb is not None:
        ok = np.all(np.isfinite(rgb), axis=-1)
        base = np.where(ok[..., None], 255.0 * np.nan_to_num(rgb), RP._base_image(z, cell, None))
    else:
        base = RP._base_image(z, cell, None)
    if other is not None:
        ow = _block_frac(np.asarray(other, bool)[win], step) >= 0.5
        base[ow] = 0.15 * base[ow] + 0.85 * np.array(st.permanent, float)
        if tex is not None:
            _paint(tex, ow, st.permanent, 0.4)
    mud = np.zeros(z.shape, bool)
    if evidence is not None:
        ev = np.asarray(evidence)[win]
        dbt = _block_frac(ev == 5, step) >= 0.5
        base[dbt] = 0.25 * base[dbt] + 0.75 * np.array(st.doubtful, float)
        # erosion / deposition: the mud and debris a flash flood leaves after the water drained
        mud = (_block_frac(ev == 3, step) >= 0.5) & fl
        base[mud] = 0.2 * base[mud] + 0.8 * np.array(st.mud, float)
        if tex is not None:
            _paint(tex, dbt, st.doubtful, 0.45)
    base = np.clip(base, 0, 255).astype("uint8")
    if tex is not None:
        empty = getattr(drape_image, "empty", None)
        if empty is not None and empty.any():
            th, tw = tex.shape[:2]
            rr = np.minimum((np.arange(th) * base.shape[0]) // th, base.shape[0] - 1)
            cc = np.minimum((np.arange(tw) * base.shape[1]) // tw, base.shape[1] - 1)
            tex[empty] = base[rr[:, None], cc[None, :]][empty]

    t_xyz, t_faces, t_idx = grid_mesh(z, np.isfinite(z), x0, y0, cell)
    t_rgb = base[np.isfinite(z)]
    w_keep = fl & np.isfinite(ws) & ~mud
    w_xyz, w_faces, w_idx = grid_mesh(ws, w_keep, x0, y0, cell)
    w_depth = np.nan_to_num(dp[w_keep], nan=0.0)
    stops = st.depth_stops()
    w_rgb = np.clip(RP.ramp(w_depth, stops), 0, 255).astype("uint8")

    m_keep = mud & np.isfinite(z)
    m_xyz, m_faces, _ = grid_mesh(np.where(m_keep, z + 0.3, np.nan), m_keep, x0, y0, cell)
    m_depth = np.nan_to_num(dp[m_keep], nan=0.0)
    shade = np.clip(0.75 + 0.25 * (m_xyz[:, 2] - np.nanmin(z)) / max(float(np.nanmax(z) - np.nanmin(z)), 1.0), 0.6, 1.0) \
        if len(m_xyz) else np.zeros(0)
    m_rgb = np.clip(np.array(st.mud, float)[None, :] * shade[:, None], 0, 255).astype("uint8")

    u_xyz = u_faces = None
    if upper_depth is not None:
        ud = np.asarray(upper_depth, "float64")[win]
        u_ok = np.where(np.isfinite(ud) & (ud > 0.02), 1.0, 0.0)
        u_keep = (_block_frac(u_ok > 0, step) >= 0.5) & np.isfinite(z)
        u_z = z + np.nan_to_num(_block_nanmean(np.where(ud > 0.02, ud, np.nan), step), nan=0.0)
        u_xyz, u_faces, _ = grid_mesh(np.where(u_keep, u_z, np.nan), u_keep, x0, y0, cell)
        if not len(u_faces):
            u_xyz = u_faces = None

    allz = np.concatenate([t_xyz[:, 2], w_xyz[:, 2]]) if len(w_xyz) else t_xyz[:, 2]
    origin = np.array([float(t_xyz[:, 0].mean()), float(t_xyz[:, 1].mean()), float(np.nanmin(allz))])
    lo, hi = np.nanpercentile(t_xyz[:, 2], [5, 95])
    size = math.hypot((c1 - c0) * grid.cell_x, (r1 - r0) * grid.cell_y)
    ve = vertical_exaggeration or float(np.clip(round(0.06 * size / max(hi - lo, 1.0), 1), 1.0, 8.0))

    def rel(p):
        return (np.asarray(p, float) - origin).astype("float32")

    srs = R.srs_from_wkt(grid.wkt)
    try:
        srs.AutoIdentifyEPSG()
    except RuntimeError:
        pass
    code = srs.GetAuthorityCode(None)
    surfaces = [
        {"id": "terrain", "name": "Terrain", "role": "existing", "mesh": "terrain", "style": None,
         "opacity": 1.0, "lift": 0.0},
        {"id": "water", "name": water_name or "Flood water (by depth)", "role": "water", "mesh": "water",
         "style": {"attribute": "depth", "unit": "m", "classes": _classes(stops)}, "opacity": 0.9,
         "lift": 0.03, "depth_label": "Depth"},
    ]
    meshes = {"terrain": {"positions": _pack(rel(t_xyz), "<f4"), "colors": _pack(t_rgb, "u1"),
                          "indices": _pack(t_faces.ravel(), "<u4", delta=True), "depth": None}}
    if len(w_faces):
        meshes["water"] = {"positions": _pack(rel(w_xyz), "<f4"), "colors": _pack(w_rgb, "u1"),
                           "indices": _pack(w_faces.ravel(), "<u4", delta=True),
                           "depth": _pack(w_depth.astype("float32"), "<f4")}
    else:
        surfaces.pop()
    if len(m_faces):
        hx = "#{:02x}{:02x}{:02x}".format
        surfaces.append({"id": "mud", "name": "Mud and debris (erosion / deposition)", "role": "mud", "mesh": "mud",
                         "style": {"attribute": "evidence", "unit": "",
                                   "classes": [{"low": None, "high": None, "color": hx(*st.mud),
                                                "label": "Mud, debris, scour (flood trace)"}]},
                         "opacity": 1.0, "lift": 0.0, "depth_label": "Flood depth when it passed"})
        meshes["mud"] = {"positions": _pack(rel(m_xyz), "<f4"), "colors": _pack(m_rgb, "u1"),
                         "indices": _pack(m_faces.ravel(), "<u4", delta=True),
                         "depth": _pack(m_depth.astype("float32"), "<f4")}

    if u_faces is not None:
        hx = "#{:02x}{:02x}{:02x}".format
        col = (158, 154, 200)      # lavender: apart from the depth ramp's blues
        surfaces.append({"id": "upper", "name": upper_name or "Upper bound (P90) water", "role": "upper",
                         "mesh": "upper", "style": {"attribute": "", "unit": "",
                                                    "classes": [{"low": None, "high": None, "color": hx(*col),
                                                                 "label": "Water if the depth is at its P90"}]},
                         "opacity": 0.35, "lift": 0.02, "visible": False})
        meshes["upper"] = {"positions": _pack(rel(u_xyz), "<f4"),
                           "colors": _pack(np.tile(np.array(col, "uint8"), (len(u_xyz), 1)), "u1"),
                           "indices": _pack(u_faces.ravel(), "<u4", delta=True), "depth": None}

    def on_terrain(xy, lift=0.0):
        rr_ = np.clip(((y0 - xy[:, 1]) / cell).astype(int), 0, z.shape[0] - 1)
        cc_ = np.clip(((xy[:, 0] - x0) / cell).astype(int), 0, z.shape[1] - 1)
        zz = np.where(np.isfinite(ws[rr_, cc_]), ws[rr_, cc_], z[rr_, cc_])
        ok = np.isfinite(zz)
        return np.column_stack([xy[ok], zz[ok] + lift])

    out_lines = []
    budget = 80_000

    def add_lines(name, kind, wkts, crs, color, width=2.5):
        nonlocal budget
        for ln in _ring_lines(wkts, crs, grid.wkt, simplify=cell * 0.75):
            if budget <= 0:
                return
            if len(ln) < 2:
                continue
            p = on_terrain(ln, 0.05)
            if len(p) < 2:
                continue
            budget -= len(p)
            out_lines.append({"id": f"{kind}-{len(out_lines) + 1}", "name": name, "kind": kind,
                              "points": [[round(float(v), 3) for v in q] for q in rel(p)],
                              "color": color, "width": width, "lift": 0.1, "properties": {}})

    hx = "#{:02x}{:02x}{:02x}".format
    if extent_wkts:
        big = [w for w in extent_wkts]
        add_lines("Flood edge", "Flood edge", big, extent_crs, hx(*st.edge), 2.0)
    for name, kind, wkts, crs, color in lines or []:
        add_lines(name, kind, wkts, crs, color, 3.0)

    labels = []
    pois = [q for q in _points(points, grid.wkt)
            if x0 <= q[0] <= x0 + z.shape[1] * cell and y0 - z.shape[0] * cell <= q[1] <= y0]
    if pois:
        pin = max(0.03 * size / ve, 5.0)
        for x, y, lab, color in pois[:MAX_POIS]:
            g = on_terrain(np.array([[x, y]], float), 0.0)
            if not len(g):
                continue
            top = g[0] + np.array([0.0, 0.0, pin])
            out_lines.append({"id": f"poi-{len(out_lines) + 1}", "name": "Places", "kind": "Places",
                              "points": [[round(float(v), 3) for v in q] for q in rel(np.vstack([g[0], top]))],
                              "color": color, "width": 2.0, "lift": 0.0, "properties": {"name": lab}})
            if lab:
                labels.append({"text": lab, "position": [round(float(v), 3) for v in rel(top)], "lift": 0.0,
                               "kind": "poi", "color": color})
    if len(m_xyz):
        k = int(np.argmax(m_depth))
        labels.append({"text": f"Mud and debris: {mud.sum() * cell * cell / 1e6:.2f} km²",
                       "position": [round(float(v), 3) for v in rel(m_xyz[k])], "lift": 8.0, "kind": "label"})
    if len(w_xyz):
        k = int(np.argmax(w_depth))
        labels.append({"text": f"Deepest: {w_depth[k]:.1f} m", "position": [round(float(v), 3) for v in rel(w_xyz[k])],
                       "lift": 5.0, "kind": "label"})
    ext_min = rel(np.nanmin(np.vstack([t_xyz, w_xyz]) if len(w_xyz) else t_xyz, axis=0))
    ext_max = rel(np.nanmax(np.vstack([t_xyz, w_xyz]) if len(w_xyz) else t_xyz, axis=0))
    centre = ((ext_min + ext_max) / 2.0).tolist()
    views = [{"name": n, "direction": d, "distance": 0.95 * size, "target": [round(v, 3) for v in centre],
              "view_angle": 30.0} for n, d in (("South-west", [-0.6, -0.8, 0.55]), ("South-east", [0.8, -0.5, 0.6]),
                                               ("From above", [0.0, -0.05, 1.0]))]
    data = {"format": "landxmltools-scene", "version": 2, "generator": "FloodDepth",
            "created": time.strftime("%Y-%m-%dT%H:%M:%S"), "title": title,
            "source": {"file": title}, "crs": {"authid": f"EPSG:{code}" if code else "", "wkt": ""},
            "units": {"horizontal": "meter", "vertical": "meter"}, "origin": [float(v) for v in origin],
            "extent": {"min": [float(v) for v in ext_min], "max": [float(v) for v in ext_max]},
            "vertical_exaggeration": ve, "background": "#ffffff",
            "ground_mode": "exported", "contours": False,
            "surfaces": surfaces, "meshes": meshes, "lines": out_lines, "labels": labels, "views": views}
    stage = stage_range(t_xyz[:, 2], ws[w_keep] if w_keep.any() else None, origin[2], cell, stops)
    if stage is not None:
        if stage_limits is not None:
            lo_, hi_, at_ = stage_limits
            stage["min"], stage["max"] = round(lo_ - origin[2], 3), round(hi_ - origin[2], 3)
            stage["observed"] = None if at_ is None else round(at_ - origin[2], 3)
            stage["observed_label"] = "run's highest level"
        try:
            fill = stage_fill
            if fill is None:
                from .lake import fill_level
                seeds = flood if stage_seed is None else np.asarray(stage_seed, bool)
                fill = fill_level(np.asarray(dem, "float64"), seeds, max_level=stage["max"] + origin[2] + 0.5)
            fc = _block_nanmin(np.asarray(fill, "float64")[win], step)
            fv = fc[np.isfinite(z)] - origin[2]
            meshes["terrain"]["fill"] = _pack(np.where(np.isfinite(fv), fv, 1e9).astype("float32"), "<f4")
            stage["connected"] = True
        except Exception:  # noqa: BLE001 - without fill levels the slider is a constant level everywhere
            stage["connected"] = False
        if stage_stops:
            stage["stops"] = [{"label": str(lab), "level": round(float(v) - origin[2], 3)}
                              for lab, v in stage_stops if v is not None and math.isfinite(float(v))]
            stage["stops_title"] = stops_title or "Named levels"
        data["stage"] = stage
    if tex is not None:
        data["ground_mode"] = "basemap"
        tb = tex_grid.bounds
        lo_ = rel([tb[0], tb[1], 0.0])
        hi_ = rel([tb[2], tb[3], 0.0])
        data["drape"] = {"image": _jpeg_data_url(tex), "box": [float(lo_[0]), float(lo_[1]), float(hi_[0]), float(hi_[1])],
                         "credit": drape_credit or "", "pixels": [int(tex.shape[1]), int(tex.shape[0])],
                         "cell_m": round(float(tex_grid.cell_x), 2)}
    with open(path, "w", encoding="utf-8") as f:
        f.write(fill_template(title, data, review))
    return {"path": str(path), "step": step, "cell_m": cell, "terrain_triangles": int(len(t_faces)),
            "water_triangles": int(len(w_faces)), "mud_triangles": int(len(m_faces)),
            "upper_triangles": 0 if u_faces is None else int(len(u_faces)), "drape": drape, "vertical_exaggeration": ve,
            "lines": len(out_lines), "places": len(pois[:MAX_POIS]),
            "drape_texture": data.get("drape", {}).get("pixels"), "drape_cell_m": data.get("drape", {}).get("cell_m"),
            "size_mb": round(os.path.getsize(path) / 1e6, 2)}


def _window(flood):
    rows, cols = flood.shape
    rr, cc = np.nonzero(flood)
    pad = max(30, int(0.3 * max(np.ptp(rr), np.ptp(cc))))
    return (max(0, rr.min() - pad), min(rows, rr.max() + pad + 1), max(0, cc.min() - pad), min(cols, cc.max() + pad + 1))


def scene_bounds(out_dir):
    """(CRS WKT, (xmin, ymin, xmax, ymax)) the scene of a finished run covers: the flood plus its margin."""
    with open(os.path.join(out_dir, "run.json"), encoding="utf-8") as f:
        outs = json.load(f).get("outputs", {})
    depth, grid, _ = R.read_band(outs["depth"], 1)
    flood = np.isfinite(depth)
    if not flood.any():
        return grid.wkt, grid.bounds
    r0, r1, c0, c1 = _window(flood)
    gt = grid.gt
    return grid.wkt, (gt[0] + c0 * gt[1], gt[3] + r1 * gt[5], gt[0] + c1 * gt[1], gt[3] + r0 * gt[5])


def scene_from_folder(out_dir, path=None, max_vertices=MAX_VERTICES, style=None, extra_lines=None,
                      vertical_exaggeration=None, drape_path=None, drape_credit=None, points=None,
                      drape_stretch="auto"):
    """Rebuild the arrays of a finished Quick flood depth run (run.json and its rasters) and write
    the scene. The DEM is read again from the path recorded in run.json."""
    from . import dem as DM
    from . import imagery as IMG
    with open(os.path.join(out_dir, "run.json"), encoding="utf-8") as f:
        info = json.load(f)
    o, outs = info.get("options", {}), info.get("outputs", {})
    depth, grid, _ = R.read_band(outs["depth"], 1)
    flood = np.isfinite(depth)
    src, _ = DM.dem_source([o["dem_path"]] + list(o.get("dem_tiles") or []), grid.bounds, grid.wkt)
    dem, _ = R.read_on_grid(src, grid, 1, "bilinear", zero_nodata_auto=True)
    evid = None
    if outs.get("evidence") and os.path.exists(outs["evidence"]):
        evid, _, _ = R.read_band(outs["evidence"], 1)
    wse = np.where(flood, dem + depth, np.nan)      # water level (also for HAND runs, whose wse.tif is a height)
    other = None
    if outs.get("water_mask") and os.path.exists(outs["water_mask"]):
        wm, _ = R.read_on_grid(outs["water_mask"], grid, 1, "near")
        other = wm == 2
    if o.get("permanent_raster"):
        from .pipeline import permanent_from_raster
        pr, _ = R.read_on_grid(o["permanent_raster"], grid, 1, "near")
        pw, _ = permanent_from_raster(pr, o.get("permanent_values") or "auto")
        other = pw if other is None else (other | pw)
    sc = None
    if o.get("image_paths"):
        try:
            sc = IMG.scene_from_paths(o["image_paths"])
        except ValueError:
            sc = None

    def bd(g):
        return IMG.backdrop(sc, g) if sc is not None else None
    ext = []
    gp = outs.get("extent")
    if gp and os.path.exists(gp):
        from osgeo import ogr
        ds = ogr.Open(gp)
        lay = ds.GetLayerByName("flood_extent")
        ext = [f.GetGeometryRef().ExportToWkt() for f in lay] if lay is not None else []
        ds = None
    up = None
    if outs.get("p90") and os.path.exists(outs["p90"]):
        up, _ = R.read_on_grid(outs["p90"], grid, 1, "near")
    return write_scene(path or os.path.join(out_dir, "scene3d.html"), grid, dem, flood, wse, depth, evidence=evid,
                       other=other, backdrop=bd, style=style or o.get("map_style"), extent_wkts=ext,
                       extent_crs=grid.wkt, lines=extra_lines, title=f"Flood depth - {os.path.basename(out_dir)}",
                       max_vertices=max_vertices, vertical_exaggeration=vertical_exaggeration,
                       drape_path=drape_path, drape_credit=drape_credit, points=points, drape_stretch=drape_stretch,
                       upper_depth=up)


def scene_from_lake(out_dir, path=None, max_vertices=MAX_VERTICES, vertical_exaggeration=None, drape_path=None,
                    drape_credit=None, drape_stretch="auto"):
    """The 3D scene of a Lake and reservoir levels run: terrain, the water at the highest level, the
    spill points as pins, and the level slider filling connected ground from the fill levels."""
    from . import dem as DM
    with open(os.path.join(out_dir, "lake.json"), encoding="utf-8") as f:
        info = json.load(f)
    outs = info["outputs"]
    W, grid, _ = R.read_band(outs["fill_level"], 1)
    W = W.astype("float64")
    src, _ = DM.dem_source(info["dem"])
    dem, _ = R.read_on_grid(src, grid, 1, "bilinear", zero_nodata_auto=True)
    dem = dem.astype("float64")
    levels = [r["level"] for r in info.get("levels", [])]
    top = max(levels) if levels else info["max_level"]
    flood = np.isfinite(W) & (W <= top)
    if "depth_top" in outs and os.path.exists(outs["depth_top"]):
        depth, _, _ = R.read_band(outs["depth_top"], 1)
        depth = depth.astype("float64")
    else:
        depth = np.where(flood, top - dem, np.nan)
    wse = np.where(flood, top, np.nan)
    pts = []
    sp = [s for s in info.get("spill", []) if s.get("x") is not None]
    if sp:
        pts.append(([f"POINT({s['x']} {s['y']})" for s in sp], grid.wkt,
                    [f"Spill to {s['target']}: {s['level']:.2f} m" for s in sp], "#d7301f"))
    return write_scene(path or os.path.join(out_dir, "scene3d.html"), grid, dem, flood, wse, depth,
                       title=f"Lake and reservoir levels - {os.path.basename(os.path.normpath(out_dir))}",
                       max_vertices=max_vertices, vertical_exaggeration=vertical_exaggeration, drape_path=drape_path,
                       drape_credit=drape_credit, drape_stretch=drape_stretch, points=pts or None, stage_fill=W,
                       stage_limits=(min(info["start_level"], float(np.nanmin(W))), info["max_level"], top),
                       water_name=f"Water at {top:g} m (by depth)", stage_stops=_lake_stops(info), stops_title="Levels")


def _lake_stops(info):
    stops = [(f"{r['level']:g} m" + (" (past the spill)" if r.get("above_spill") else ""), r["level"])
             for r in info.get("levels", [])]
    for s_ in info.get("spill", []):
        if s_.get("level") is not None:
            stops.append((f"Spill to {s_['target']}", s_["level"]))
    return sorted(stops, key=lambda t: t[1])


def scene_from_series(out_dir, path=None, max_vertices=MAX_VERTICES, vertical_exaggeration=None, drape_path=None,
                      drape_credit=None, drape_stretch="auto"):
    """The 3D scene of a Lake level from mapped extents run: terrain, the water at the latest date, and
    the level slider with the dates as stops (each date shows the lake at its shoreline level)."""
    from . import dem as DM
    with open(os.path.join(out_dir, "lake_series.json"), encoding="utf-8") as f:
        info = json.load(f)
    W, grid, _ = R.read_band(info["outputs"]["fill_level"], 1)
    W = W.astype("float64")
    src, _ = DM.dem_source(info["dem"])
    dem, _ = R.read_on_grid(src, grid, 1, "bilinear", zero_nodata_auto=True)
    dem = dem.astype("float64")
    rows = [r for r in info["rows"] if r.get("shore_level") is not None and math.isfinite(r["shore_level"])]
    if not rows:
        raise ValueError("No date has a shoreline level: nothing to show in 3D.")
    last = rows[-1]["shore_level"]
    flood = np.isfinite(W) & (W <= last)
    depth = np.where(flood, last - dem, np.nan)
    depth[depth <= 0] = np.nan
    flood &= np.isfinite(depth)
    lo = min(r["shore_level"] for r in rows)
    hi = max(r["shore_level"] for r in rows)
    return write_scene(path or os.path.join(out_dir, "scene3d.html"), grid, dem, flood, np.where(flood, last, np.nan),
                       depth, title=f"Lake level from mapped extents - {info.get('title', '')}".rstrip(" -"),
                       max_vertices=max_vertices, vertical_exaggeration=vertical_exaggeration, drape_path=drape_path,
                       drape_credit=drape_credit, drape_stretch=drape_stretch, stage_fill=W,
                       stage_limits=(lo - 2.0, hi + 3.0, last), water_name=f"Water on {rows[-1]['date']} (by depth)",
                       stage_stops=[(r["date"], r["shore_level"]) for r in rows], stops_title="Dates")
