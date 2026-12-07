# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Exposure: buildings, roads and places by flood depth class. No QGIS imports.

Inputs are a run's depth raster and, when present, its uncertainty rasters
(depth_p10 / depth_p90 / flood_probability on the same grid). Features come
as WKT + CRS WKT; an entry may be None (no geometry) and keeps its place, so
results line up with the caller's features.

Sampling
- polygons (buildings): every cell the footprint touches (GDAL ALL_TOUCHED);
  a footprint that loses all its cells to a neighbour in the same cell is
  sampled at its centroid. The feature depth is the deepest touched cell.
- points (places, building points): the cell under the point.
- lines (roads): cut into pieces of at most half a cell, each piece sampled
  at its middle; lengths are measured in metres (UTM when the grid is in
  degrees).

Ensemble: when the run kept its members (ensemble_members.npz), every member
is counted on its own: a feature is exposed in a member when its footprint
has a flooded cell (or at least `min_share` of its cells flooded), at that
member's depth. Each feature gets the share of members it is exposed in
(its exposure probability); totals get their P10 / P50 / P90 across members,
and the expected count is the sum of the feature probabilities.

Low / high case: the same counts with the P10 and P90 depth rasters. These
are cell-wise percentiles of the ensemble, so they bracket the spread but
are not percentiles of the count. Without a members file the expected count
is the sum of each feature's highest cell probability (a lower bound on the
chance that any of its cells floods).
"""

import html
import math

import numpy as np

from . import raster as R
from . import style as ST

DEFAULT_BREAKS = (0.5, 1.0, 2.0)
KINDS = ("buildings", "roads", "places")
KIND_LABEL = {"buildings": "Buildings", "roads": "Roads", "places": "Places"}


class Items(list):
    """Per-feature results; .members holds the per-member results when the run kept its members:
    {'cls': int8 [M, n] depth class or -1} for points / polygons, {'len': [M, n] flooded m} for lines."""
    members = None


def parse_breaks(text):
    """'0.5, 1, 2' -> (0.5, 1.0, 2.0); sorted, positive, unique."""
    if text is None or str(text).strip() == "":
        return DEFAULT_BREAKS
    try:
        vals = sorted({float(t) for t in str(text).replace(";", ",").split(",") if t.strip()})
    except ValueError:
        raise ValueError(f"Depth class limits must be numbers separated by commas, e.g. 0.5, 1, 2 (got '{text}').")
    vals = tuple(v for v in vals if v > 0)
    if not vals:
        raise ValueError("Give at least one depth class limit above 0 m, e.g. 0.5, 1, 2.")
    return vals


def class_labels(breaks):
    """['0-0.5 m', '0.5-1 m', '1-2 m', '> 2 m'] for breaks (0.5, 1, 2)."""
    edges = [0.0] + list(breaks)
    out = [f"{edges[i]:g}-{edges[i + 1]:g} m" for i in range(len(breaks))]
    return out + [f"> {breaks[-1]:g} m"]


def depth_class(d, breaks, min_depth=0.0):
    """Class index 0..n of depth array d (-1 where not flooded / NaN)."""
    d = np.asarray(d, dtype="float64")
    out = np.searchsorted(np.asarray(breaks, dtype="float64"), d, side="left").astype("int32")
    out[~(np.isfinite(d) & (d > min_depth))] = -1
    return out


class Surfaces(object):
    """The depth raster and its optional companions, read on the depth grid."""

    def __init__(self, depth_path, p10_path=None, p90_path=None, prob_path=None, members_path=None):
        self.grid = R.grid_of(R.open_dataset(depth_path))
        self.members = None
        if members_path:
            from . import members as MB
            self.members = MB.Members(members_path)
        self.depth, _ = R.read_on_grid(depth_path, self.grid, 1, "near")
        self.p10 = self._opt(p10_path)
        self.p90 = self._opt(p90_path)
        self.prob = self._opt(prob_path)
        self.paths = {"depth": depth_path, "p10": p10_path, "p90": p90_path, "prob": prob_path,
                      "members": members_path}

    def _opt(self, path):
        if not path:
            return None
        a, _ = R.read_on_grid(path, self.grid, 1, "near")
        return a

    def at(self, rr, cc):
        """Values at cells (rr, cc); NaN outside the grid."""
        rr = np.asarray(rr, dtype="int64")
        cc = np.asarray(cc, dtype="int64")
        inside = (rr >= 0) & (cc >= 0) & (rr < self.grid.rows) & (cc < self.grid.cols)
        r2, c2 = np.where(inside, rr, 0), np.where(inside, cc, 0)
        out = {}
        for k in ("depth", "p10", "p90", "prob"):
            a = getattr(self, k)
            if a is None:
                out[k] = None
                continue
            v = a[r2, c2].astype("float64")
            v[~inside] = np.nan
            out[k] = v
        out["inside"] = inside
        return out


def _member_classes(surf, rr, cc, owner, n, breaks, min_depth=0.0, min_share=0.0):
    """Depth class of each feature in each member (-1 = not exposed), from the cells (rr, cc) that
    belong to feature `owner`. Exposed: at least max(1, min_share x its cells) flooded."""
    wet, dep = surf.members.at(rr, cc)
    total = np.bincount(owner, minlength=n)
    need = np.maximum(1.0, np.ceil(min_share * total))
    out = np.full((wet.shape[0], n), -1, dtype="int8")
    for m in range(wet.shape[0]):
        w = wet[m] & (dep[m] > min_depth)
        cnt = np.bincount(owner[w], minlength=n)
        mx = np.full(n, np.nan)
        if w.any():
            t = np.full(n, -np.inf)
            np.maximum.at(t, owner[w], dep[m][w].astype("float64"))
            mx = np.where(np.isfinite(t), t, np.nan)
        out[m] = depth_class(np.where(cnt >= need, mx, np.nan), breaks, min_depth)
    return out


def _ct(src_wkt, dst_wkt):
    from osgeo import osr
    s = R.srs_from_wkt(src_wkt) if src_wkt else R.srs_from_wkt(dst_wkt)
    d = R.srs_from_wkt(dst_wkt)
    return None if s.IsSame(d) else osr.CoordinateTransformation(s, d)


def _xy_to_rc(grid, x, y):
    gt = grid.gt
    c = np.floor((np.asarray(x) - gt[0]) / gt[1]).astype("int64")
    r = np.floor((np.asarray(y) - gt[3]) / gt[5]).astype("int64")
    return r, c


def _metric_wkt(grid):
    """The grid CRS if projected, else the UTM zone at the grid centre."""
    if not R.is_geographic(grid.wkt):
        return grid.wkt
    b = grid.bounds
    return R.srs_from_epsg(R.utm_epsg((b[0] + b[2]) / 2.0, (b[1] + b[3]) / 2.0)).ExportToWkt()


def _nan_stats(vals):
    v = np.asarray(vals, dtype="float64")
    v = v[np.isfinite(v)]
    if v.size == 0:
        return float("nan"), float("nan")
    return float(v.max()), float(v.mean())


# -- samplers -----------------------------------------------------------

def sample_points(surf, wkts, crs_wkt, breaks=DEFAULT_BREAKS, min_depth=0.0):
    """Per point: depth, p10, p90, prob (NaN when outside / dry / no geometry).
    A multipoint uses its first point."""
    from osgeo import ogr
    ogr.UseExceptions()
    ct = _ct(crs_wkt, surf.grid.wkt)
    n = len(wkts)
    xs = np.full(n, np.nan)
    ys = np.full(n, np.nan)
    for i, w in enumerate(wkts):
        if not w:
            continue
        g = ogr.CreateGeometryFromWkt(w)
        if g is None or g.IsEmpty():
            continue
        if ct is not None:
            g.Transform(ct)
        if g.GetGeometryCount() > 0 and g.GetGeometryType() not in (ogr.wkbPoint, ogr.wkbPoint25D):
            g = g.GetGeometryRef(0)
        xs[i], ys[i] = g.GetX(), g.GetY()
    ok = np.isfinite(xs)
    rr, cc = _xy_to_rc(surf.grid, np.where(ok, xs, surf.grid.gt[0] - 1e9), np.where(ok, ys, 0))
    s = surf.at(rr, cc)
    s["inside"] = s["inside"] & ok
    out = Items({"depth_max": _f(s["depth"][i]), "depth_mean": _f(s["depth"][i]),
                 "p10_max": _f(s["p10"][i]) if s["p10"] is not None else None,
                 "p90_max": _f(s["p90"][i]) if s["p90"] is not None else None,
                 "prob_max": _f(s["prob"][i]) if s["prob"] is not None else None,
                 "inside": bool(s["inside"][i])} for i in range(n))
    if getattr(surf, "members", None) is not None:
        k = np.nonzero(ok)[0]
        out.members = {"cls": _member_classes(surf, rr[k], cc[k], k, n, breaks, min_depth)}
    return out


def _f(v):
    v = float(v)
    return v if math.isfinite(v) else float("nan")


def sample_polygons(surf, wkts, crs_wkt, breaks=DEFAULT_BREAKS, min_depth=0.0, min_share=0.0):
    """Per footprint: deepest and mean depth of the touched cells, P10 / P90 /
    probability maxima, share of its cells flooded. Footprints that keep no cell use their
    centroid. min_share > 0: a footprint counts as flooded only when at least that share of its
    cells is flooded."""
    from osgeo import gdal, ogr
    ogr.UseExceptions()
    grid = surf.grid
    ct = _ct(crs_wkt, grid.wkt)
    n = len(wkts)
    mem = gdal.GetDriverByName("MEM").Create("", grid.cols, grid.rows, 1, gdal.GDT_Int32)
    mem.SetGeoTransform(grid.gt)
    mem.SetProjection(grid.wkt)
    vds = ogr.GetDriverByName("Memory").CreateDataSource("b")
    lyr = vds.CreateLayer("b", srs=R.srs_from_wkt(grid.wkt), geom_type=ogr.wkbUnknown)
    lyr.CreateField(ogr.FieldDefn("fid1", ogr.OFTInteger))
    cent = np.full((n, 2), np.nan)
    has = np.zeros(n, bool)
    lyr.StartTransaction()
    for i, w in enumerate(wkts):
        if not w:
            continue
        g = ogr.CreateGeometryFromWkt(w)
        if g is None or g.IsEmpty():
            continue
        if ct is not None:
            g.Transform(ct)
        c = g.Centroid()
        if c is not None and not c.IsEmpty():
            cent[i] = (c.GetX(), c.GetY())
        has[i] = True
        f = ogr.Feature(lyr.GetLayerDefn())
        f.SetGeometry(g)
        f.SetField("fid1", i + 1)
        lyr.CreateFeature(f)
    lyr.CommitTransaction()
    gdal.RasterizeLayer(mem, [1], lyr, options=["ATTRIBUTE=fid1", "ALL_TOUCHED=TRUE"])
    ids = mem.GetRasterBand(1).ReadAsArray()
    stats = {}
    sel = ids > 0
    fid = ids[sel].astype("int64") - 1
    for k in ("depth", "p10", "p90", "prob"):
        a = getattr(surf, k)
        if a is None:
            stats[k] = None
            continue
        v = a[sel].astype("float64")
        fin = np.isfinite(v)
        mx = np.full(n, -np.inf)
        np.maximum.at(mx, fid[fin], v[fin])
        mx[~np.isfinite(mx)] = np.nan
        stats[k] = mx
        if k == "depth":
            sm = np.bincount(fid[fin], weights=v[fin], minlength=n)
            ct_ = np.bincount(fid[fin], minlength=n)
            with np.errstate(invalid="ignore", divide="ignore"):
                stats["mean"] = np.where(ct_ > 0, sm / np.maximum(ct_, 1), np.nan)
    seen = np.bincount(fid, minlength=n) > 0
    lone = has & ~seen & np.isfinite(cent[:, 0])
    if lone.any():
        rr, cc = _xy_to_rc(grid, cent[lone, 0], cent[lone, 1])
        s = surf.at(rr, cc)
        for k in ("depth", "p10", "p90", "prob"):
            if stats[k] is not None:
                stats[k][lone] = s[k]
        stats["mean"][lone] = s["depth"]
        seen = seen | lone
    b = grid.bounds
    inside_c = (cent[:, 0] >= b[0]) & (cent[:, 0] <= b[2]) & (cent[:, 1] >= b[1]) & (cent[:, 1] <= b[3])
    # the cells of every footprint (and the centroid cell of the lone ones)
    cr, cc_ = np.nonzero(sel)
    own = fid
    if lone.any():
        lr, lc = _xy_to_rc(grid, cent[lone, 0], cent[lone, 1])
        cr = np.concatenate([cr, lr])
        cc_ = np.concatenate([cc_, lc])
        own = np.concatenate([own, np.nonzero(lone)[0]])
    sv = surf.at(cr, cc_)["depth"]
    wet_cells = np.bincount(own[np.isfinite(sv) & (sv > min_depth)], minlength=n)
    all_cells = np.bincount(own, minlength=n)
    share = np.where(all_cells > 0, wet_cells / np.maximum(all_cells, 1), 0.0)
    if min_share > 0:
        short = share < min_share
        for k in ("depth", "p10", "p90"):
            if stats[k] is not None:
                stats[k] = np.where(short, np.nan, stats[k])
    out = Items()
    for i in range(n):
        out.append({"depth_max": _f(stats["depth"][i]), "depth_mean": _f(stats["mean"][i]),
                    "p10_max": _f(stats["p10"][i]) if stats["p10"] is not None else None,
                    "p90_max": _f(stats["p90"][i]) if stats["p90"] is not None else None,
                    "prob_max": _f(stats["prob"][i]) if stats["prob"] is not None else None,
                    "wet_share": float(share[i]),
                    "inside": bool(has[i] and (seen[i] or inside_c[i]))})
    if getattr(surf, "members", None) is not None:
        out.members = {"cls": _member_classes(surf, cr, cc_, own, n, breaks, min_depth, min_share)}
    return out


def sample_lines(surf, wkts, crs_wkt, breaks, min_depth=0.0):
    """Per line: length (m), flooded length with the depth / P10 / P90 rasters,
    length per depth class, expected flooded length, depth / P90 / prob maxima."""
    from osgeo import ogr
    ogr.UseExceptions()
    grid = surf.grid
    mwkt = _metric_wkt(grid)
    to_m = _ct(crs_wkt, mwkt)
    to_g = _ct(mwkt, grid.wkt)
    cell_m = min(grid.cell_x, grid.cell_y) * (R.metres_per_degree(0.0) if R.is_geographic(grid.wkt) else 1.0)
    step = max(0.5, 0.5 * cell_m)
    n = len(wkts)
    mids, lens, owner = [], [], []
    total = np.zeros(n)
    for i, w in enumerate(wkts):
        if not w:
            continue
        g = ogr.CreateGeometryFromWkt(w)
        if g is None or g.IsEmpty():
            continue
        if to_m is not None:
            g.Transform(to_m)
        parts = [g] if g.GetGeometryCount() == 0 else [g.GetGeometryRef(j) for j in range(g.GetGeometryCount())]
        for p in parts:
            pts = np.array(p.GetPoints() or [], dtype="float64")
            if pts.ndim != 2 or len(pts) < 2:
                continue
            pts = pts[:, :2]
            seg = np.diff(pts, axis=0)
            sl = np.hypot(seg[:, 0], seg[:, 1])
            for k in range(len(sl)):
                if sl[k] <= 0:
                    continue
                m = int(math.ceil(sl[k] / step))
                t = (np.arange(m) + 0.5) / m
                mids.append(pts[k] + np.outer(t, seg[k]))
                lens.append(np.full(m, sl[k] / m))
                owner.append(np.full(m, i, dtype="int64"))
            total[i] += float(sl.sum())
    res = Items({"length_m": float(total[i]), "inside": False} for i in range(n))
    if not mids:
        for r in res:
            r.update({"flooded_m": 0.0, "flooded_p10_m": None, "flooded_p90_m": None, "expected_m": None,
                      "by_class_m": [0.0] * (len(breaks) + 1), "depth_max": float("nan"),
                      "p90_max": None, "prob_max": None})
        return res
    xy = np.vstack(mids)
    ln = np.concatenate(lens)
    ow = np.concatenate(owner)
    if to_g is not None:
        g2 = np.array(to_g.TransformPoints(xy.tolist()), dtype="float64")[:, :2]
    else:
        g2 = xy
    rr, cc = _xy_to_rc(grid, g2[:, 0], g2[:, 1])
    s = surf.at(rr, cc)
    nc = len(breaks) + 1

    def fl_len(arr):
        if arr is None:
            return None
        wet = np.isfinite(arr) & (arr > min_depth)
        return np.bincount(ow[wet], weights=ln[wet], minlength=n)

    best = fl_len(s["depth"])
    lo = fl_len(s["p10"])
    hi = fl_len(s["p90"])
    exp = None
    if s["prob"] is not None:
        p = np.nan_to_num(s["prob"], nan=0.0)
        exp = np.bincount(ow, weights=ln * p, minlength=n)
    cl = depth_class(s["depth"], breaks, min_depth)
    by = np.zeros((n, nc))
    w = cl >= 0
    np.add.at(by, (ow[w], cl[w]), ln[w])
    inside = np.bincount(ow, weights=s["inside"].astype("float64"), minlength=n) > 0

    def mx(arr):
        if arr is None:
            return None
        o = np.full(n, -np.inf)
        f = np.isfinite(arr)
        np.maximum.at(o, ow[f], arr[f])
        o[~np.isfinite(o)] = np.nan
        return o
    dmax, p90m, pm = mx(s["depth"]), mx(s["p90"]), mx(s["prob"])
    res = Items(res)
    if getattr(surf, "members", None) is not None:
        wet, dep = surf.members.at(rr, cc)
        res.members = {"len": np.stack([np.bincount(ow[w], weights=ln[w], minlength=n)
                                        for w in (wet & (dep > min_depth))])}
    for i in range(n):
        res[i].update({"inside": bool(inside[i]), "flooded_m": float(best[i]),
                       "flooded_p10_m": None if lo is None else float(lo[i]),
                       "flooded_p90_m": None if hi is None else float(hi[i]),
                       "expected_m": None if exp is None else float(exp[i]),
                       "by_class_m": [float(x) for x in by[i]],
                       "depth_max": _f(dmax[i]), "p90_max": None if p90m is None else _f(p90m[i]),
                       "prob_max": None if pm is None else _f(pm[i])})
    return res


# -- summaries ----------------------------------------------------------

def summarise_items(items, breaks, min_depth=0.0):
    """Counts by class (best / low / high) for points or polygons; adds
    'depth_class' and 'flooded' to each item."""
    nc = len(breaks) + 1
    labels = class_labels(breaks)
    best = np.zeros(nc, int)
    lo = np.zeros(nc, int)
    hi = np.zeros(nc, int)
    has_lo = any(it.get("p10_max") is not None for it in items)
    has_hi = any(it.get("p90_max") is not None for it in items)
    has_p = any(it.get("prob_max") is not None for it in items)
    expected = 0.0
    inside = 0
    for it in items:
        inside += int(it["inside"])
        c = int(depth_class([it["depth_max"]], breaks, min_depth)[0])
        it["depth_class"] = labels[c] if c >= 0 else ""
        it["flooded"] = int(c >= 0)
        if c >= 0:
            best[c] += 1
        if has_lo and it.get("p10_max") is not None:
            c1 = int(depth_class([it["p10_max"]], breaks, min_depth)[0])
            if c1 >= 0:
                lo[c1] += 1
        if has_hi and it.get("p90_max") is not None:
            c2 = int(depth_class([it["p90_max"]], breaks, min_depth)[0])
            if c2 >= 0:
                hi[c2] += 1
        if has_p and it.get("prob_max") is not None and math.isfinite(it["prob_max"]):
            expected += it["prob_max"]
    out = {"total": len(items), "inside": inside, "labels": labels,
           "best": best.tolist(), "low": lo.tolist() if has_lo else None, "high": hi.tolist() if has_hi else None,
           "flooded": int(best.sum()), "flooded_low": int(lo.sum()) if has_lo else None,
           "flooded_high": int(hi.sum()) if has_hi else None,
           "expected": expected if has_p else None, "expected_method": "highest cell probability" if has_p else None}
    mb = getattr(items, "members", None)
    if mb is not None and "cls" in mb:
        cls = mb["cls"]
        exposed = cls >= 0
        prob = exposed.mean(axis=0)
        for it, p_ in zip(items, prob):
            it["prob_exposed"] = float(p_)
        tot = exposed.sum(axis=1)
        byc = np.stack([(cls == c).sum(axis=1) for c in range(nc)], axis=1)
        out.update({"members": int(cls.shape[0]), "member_counts": tot.tolist(),
                    "flooded_p10_p50_p90": _pct(tot), "by_class_p10_p50_p90": [_pct(byc[:, c]) for c in range(nc)],
                    "expected": float(prob.sum()), "expected_method": "ensemble members (any cell flooded)"})
    return out


def _pct(x):
    x = np.asarray(x, dtype="float64")
    return [float(np.percentile(x, q)) for q in (10, 50, 90)]


def summarise_lines(items, breaks, min_depth=0.0):
    labels = class_labels(breaks)
    nc = len(breaks) + 1
    by = np.zeros(nc)
    for it in items:
        by += np.asarray(it["by_class_m"])
        c = int(depth_class([it["depth_max"]], breaks, min_depth)[0])
        it["depth_class"] = labels[c] if c >= 0 else ""
        it["flooded"] = int(it["flooded_m"] > 0)

    def tot(k):
        vals = [it[k] for it in items if it.get(k) is not None]
        return float(sum(vals)) / 1000.0 if vals else None
    out = {"total": len(items), "inside": sum(int(it["inside"]) for it in items), "labels": labels,
           "length_km": sum(it["length_m"] for it in items) / 1000.0,
           "best_km": (by / 1000.0).tolist(), "flooded_km": tot("flooded_m"),
           "flooded_low_km": tot("flooded_p10_m"), "flooded_high_km": tot("flooded_p90_m"),
           "expected_km": tot("expected_m"), "segments_flooded": sum(it["flooded"] for it in items)}
    mb = getattr(items, "members", None)
    if mb is not None and "len" in mb:
        km = mb["len"].sum(axis=1) / 1000.0
        out.update({"members": int(km.size), "flooded_km_p10_p50_p90": _pct(km), "expected_km": float(km.mean())})
    return out


def assess(depth_path, layers, breaks=DEFAULT_BREAKS, min_depth=0.0, p10_path=None, p90_path=None,
           prob_path=None, progress=None, members_path=None, min_share=0.0):
    """layers: {kind: {'wkts': [...], 'crs': wkt, 'geom': 'point'|'polygon'|'line', 'names': [...]}}.
    Returns {'breaks', 'labels', 'surfaces', kind: {'items': [...], 'summary': {...}}}."""
    surf = Surfaces(depth_path, p10_path, p90_path, prob_path, members_path)
    out = {"breaks": list(breaks), "labels": class_labels(breaks), "min_depth": min_depth, "min_share": min_share,
           "surfaces": {k: v for k, v in surf.paths.items() if v}}
    todo = [k for k in KINDS if k in layers and layers[k] and layers[k].get("wkts")]
    for i, kind in enumerate(todo):
        L = layers[kind]
        if progress:
            progress(i / max(1, len(todo)), f"Exposure: {KIND_LABEL[kind].lower()}")
        geom = L.get("geom", "point")
        if geom == "line":
            items = sample_lines(surf, L["wkts"], L.get("crs", ""), breaks, min_depth)
            summ = summarise_lines(items, breaks, min_depth)
        else:
            if geom == "polygon":
                items = sample_polygons(surf, L["wkts"], L.get("crs", ""), breaks, min_depth, min_share)
            else:
                items = sample_points(surf, L["wkts"], L.get("crs", ""), breaks, min_depth)
            summ = summarise_items(items, breaks, min_depth)
        names = L.get("names")
        if names:
            for it, nm in zip(items, names):
                it["name"] = "" if nm is None else str(nm)
        out[kind] = {"items": items, "summary": summ, "geom": geom}
    if progress:
        progress(1.0, "Exposure: done")
    return out


# -- report -------------------------------------------------------------

def _n(v, nd=0):
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "-"
    return f"{v:,.{nd}f}"


def _range(lo, hi, nd=0):
    if lo is None or hi is None:
        return ""
    return f"{_n(lo, nd)} - {_n(hi, nd)}"


def bars_svg(labels, best, low=None, high=None, unit=""):
    """Horizontal bars per class with a P10-P90 whisker."""
    w, row, left, right = 560, 30, 92, 80
    vals = [v for v in list(best) + list(high or []) + list(low or []) if v is not None]
    vmax = max([1e-9] + vals)
    h = row * len(labels) + 26
    cols = ["#c6dbef", "#6baed6", "#3182bd", "#08519c", "#08306b", "#041a3d"]
    out = [f"<svg class='chart' viewBox='0 0 {w} {h}' xmlns='http://www.w3.org/2000/svg' role='img' "
           f"style='max-width:{w}px'>"]
    span = w - left - right
    for i, lab in enumerate(labels):
        y = 10 + i * row
        bw = span * best[i] / vmax
        c = cols[min(i, len(cols) - 1)]
        out.append(f"<text class='ax' x='{left - 8}' y='{y + 15}' text-anchor='end'>{html.escape(lab)}</text>")
        out.append(f"<rect x='{left}' y='{y + 3}' width='{bw:.1f}' height='18' rx='3' fill='{c}'/>")
        if low is not None and high is not None:
            x1, x2 = left + span * low[i] / vmax, left + span * high[i] / vmax
            out.append(f"<line x1='{x1:.1f}' x2='{x2:.1f}' y1='{y + 12}' y2='{y + 12}' stroke='#e39a26' "
                       "stroke-width='2'/>")
            for xx in (x1, x2):
                out.append(f"<line x1='{xx:.1f}' x2='{xx:.1f}' y1='{y + 6}' y2='{y + 18}' stroke='#e39a26' "
                           "stroke-width='2'/>")
        txt = _n(best[i], 1 if unit else 0) + (f" {unit}" if unit else "")
        out.append(f"<text class='ax' x='{left + max(bw, (span * high[i] / vmax) if high else 0) + 8:.1f}' "
                   f"y='{y + 15}'>{html.escape(txt)}</text>")
    out.append("</svg>")
    return "".join(out)


def write_report(path, res, title="Flood exposure", facts=None, top=25):
    """exposure.html in the FloodDepth report look."""
    labels = res["labels"]
    has_unc = "p10" in res["surfaces"] or "p90" in res["surfaces"]
    facts = list(facts or [])
    facts.append(("Depth classes", ", ".join(labels)))
    h = [ST.head(f"FloodDepth - {title}"), ST.band(title, facts), "<main class='wrap'>", ST.PRINT_HINT,
         "<div class='kpis'>"]
    for kind in KINDS:
        if kind not in res:
            continue
        s = res[kind]["summary"]
        if res[kind]["geom"] == "line":
            v = f"{_n(s['flooded_km'], 1)} km"
            if s.get("flooded_km_p10_p50_p90"):
                q = s["flooded_km_p10_p50_p90"]
                sm = f"ensemble P10-P90: {_range(q[0], q[2], 1)} km; "
            else:
                r = _range(s["flooded_low_km"], s["flooded_high_km"], 1)
                sm = f"P10-P90 depth rasters: {r} km; " if r else ""
            sm += f"of {_n(s['length_km'], 1)} km"
            name = "Roads flooded"
        else:
            v = _n(s["flooded"])
            if s.get("flooded_p10_p50_p90"):
                q = s["flooded_p10_p50_p90"]
                sm = f"ensemble P10-P90: {_range(q[0], q[2])}; "
            else:
                r = _range(s["flooded_low"], s["flooded_high"])
                sm = f"P10-P90 depth rasters: {r}; " if r else ""
            sm += f"of {_n(s['inside'])} in the area"
            name = f"{KIND_LABEL[kind]} flooded"
        h.append(f"<div class='kpi'><b>{html.escape(v)}</b><span>{html.escape(name)}</span>"
                 f"<small>{html.escape(sm)}</small></div>")
    h.append("</div>")
    ens = any(res[k]["summary"].get("members") for k in KINDS if k in res)
    share = res.get("min_share") or 0.0
    rule = (f"at least {100 * share:g} % of the cells under it flooded" if share > 0
            else "any cell under it flooded (buildings: every cell the footprint touches)")
    if ens:
        h.append("<div class='note'>A feature counts as flooded with " + rule + "; its depth class is the deepest "
                 "of those cells. <i>Ensemble P10 / P50 / P90</i>: the count in each of the "
                 f"{max(res[k]['summary'].get('members') or 0 for k in KINDS if k in res)} uncertainty members, "
                 "counted on its own, then its 10th, 50th and 90th percentiles. <i>Expected</i>: the sum over "
                 "features of the share of members in which each is flooded (for roads, the mean flooded "
                 "length).</div>")
    else:
        h.append("<div class='note'>A feature counts as flooded with " + rule + ". The P10 and P90 columns "
                 "repeat the count with the low- and high-case depth rasters of the uncertainty ensemble: a "
                 "bracket on the spread, not a percentile of the count (the run kept no ensemble members). "
                 "<i>Expected</i> is the sum of each feature's highest cell probability, a lower bound.</div>")
    no = 0
    for kind in KINDS:
        if kind not in res:
            continue
        no += 1
        s = res[kind]["summary"]
        line = res[kind]["geom"] == "line"
        h.append(f"<section class='card keep'><h2><span class='no'>{no}</span>{KIND_LABEL[kind]}</h2>")
        if line:
            h.append(bars_svg(labels, s["best_km"], unit="km"))
            h.append("<table class='grid'><tr><th>Depth class</th><th>Length (km)</th></tr>")
            for lab, v in zip(labels, s["best_km"]):
                h.append(f"<tr><td>{html.escape(lab)}</td><td>{_n(v, 2)}</td></tr>")
            h.append(f"<tr><td><b>Flooded</b></td><td><b>{_n(s['flooded_km'], 2)}</b></td></tr></table>")
            extra = []
            if s["flooded_low_km"] is not None:
                extra.append(f"low case (P10 depth) {_n(s['flooded_low_km'], 2)} km")
            if s["flooded_high_km"] is not None:
                extra.append(f"high case (P90 depth) {_n(s['flooded_high_km'], 2)} km")
            if s["expected_km"] is not None:
                extra.append(f"expected {_n(s['expected_km'], 2)} km")
            h.append(f"<p class='sub'>{_n(s['segments_flooded'])} of {_n(s['total'])} road features cross the "
                     f"flood; network length {_n(s['length_km'], 1)} km"
                     + (f"; {'; '.join(extra)}" if extra else "") + ".</p>")
        else:
            bc = s.get("by_class_p10_p50_p90")
            if bc:
                h.append(bars_svg(labels, s["best"], [q[0] for q in bc], [q[2] for q in bc]))
                h.append("<p class='sub'>Bars: count with depth.tif. Orange: ensemble P10 to P90 of the count.</p>")
                hdr = ("<tr><th>Depth class</th><th>Count</th><th>Ensemble P10</th><th>P50</th><th>P90</th>"
                       "<th>P10 / P90 depth rasters</th></tr>")
            else:
                h.append(bars_svg(labels, s["best"], s["low"], s["high"]))
                if s["low"] is not None and s["high"] is not None:
                    h.append("<p class='sub'>Bars: count with depth.tif. Orange: from the low-case (P10 depth) to "
                             "the high-case (P90 depth) count.</p>")
                hdr = "<tr><th>Depth class</th><th>Count</th>" + (
                    "<th>Low (P10 depth)</th><th>High (P90 depth)</th>" if has_unc else "") + "</tr>"
            h.append("<table class='grid'>" + hdr)
            for i, lab in enumerate(labels):
                if bc:
                    h.append(f"<tr><td>{html.escape(lab)}</td><td>{_n(s['best'][i])}</td><td>{_n(bc[i][0])}</td>"
                             f"<td>{_n(bc[i][1])}</td><td>{_n(bc[i][2])}</td>"
                             f"<td>{_range(s['low'][i] if s['low'] else None, s['high'][i] if s['high'] else None)}"
                             "</td></tr>")
                else:
                    h.append(f"<tr><td>{html.escape(lab)}</td><td>{_n(s['best'][i])}</td>"
                             + (f"<td>{_n(s['low'][i]) if s['low'] else '-'}</td>"
                                f"<td>{_n(s['high'][i]) if s['high'] else '-'}</td>" if has_unc else "") + "</tr>")
            if bc:
                q = s["flooded_p10_p50_p90"]
                h.append(f"<tr><td><b>Flooded</b></td><td><b>{_n(s['flooded'])}</b></td><td>{_n(q[0])}</td>"
                         f"<td>{_n(q[1])}</td><td>{_n(q[2])}</td>"
                         f"<td>{_range(s['flooded_low'], s['flooded_high'])}</td></tr></table>")
            else:
                h.append(f"<tr><td><b>Flooded</b></td><td><b>{_n(s['flooded'])}</b></td>"
                         + (f"<td>{_n(s['flooded_low'])}</td><td>{_n(s['flooded_high'])}</td>" if has_unc else "")
                         + "</tr></table>")
            ex = (f"; expected {_n(s['expected'], 1)} ({s.get('expected_method')})"
                  if s["expected"] is not None else "")
            h.append(f"<p class='sub'>{_n(s['inside'])} of {_n(s['total'])} features lie in the analysis area"
                     f"{ex}.</p>")
            named = [it for it in res[kind]["items"] if it.get("flooded") and it.get("name")]
            if named:
                named.sort(key=lambda it: -it["depth_max"])
                h.append(f"<h3>Deepest {min(top, len(named))} named {KIND_LABEL[kind].lower()}</h3>"
                         "<table class='grid'><tr><th>Name</th><th>Depth (m)</th>"
                         + ("<th>P10-P90 (m)</th>" if has_unc else "") + "<th>Probability</th></tr>")
                for it in named[:top]:
                    pr = it.get("prob_exposed", it.get("prob_max"))
                    h.append(f"<tr><td>{html.escape(it['name'])}</td><td>{_n(it['depth_max'], 2)}</td>"
                             + (f"<td>{_range(it.get('p10_max'), it.get('p90_max'), 2)}</td>" if has_unc else "")
                             + f"<td>{'-' if pr is None else _n(pr * 100, 0) + ' %'}</td></tr>")
                h.append("</table>")
        h.append("</section>")
    h.append("<section class='card'><h2><span class='no'>%d</span>Inputs</h2><table>" % (no + 1))
    for k, v in res["surfaces"].items():
        h.append(f"<tr><th>{html.escape(k)}</th><td class='path'>{html.escape(str(v))}</td></tr>")
    h.append(f"<tr><th>Flooded when depth above</th><td>{res['min_depth']:g} m</td></tr></table></section>")
    page = ST.finish(h, "Depths are estimates from imagery and a DEM; check them against local knowledge before use.")
    with open(path, "w", encoding="utf-8") as f:
        f.write(page)
    return path


def companions(depth_path):
    """depth_p10.tif / depth_p90.tif / flood_probability.tif next to a run's depth raster."""
    import os
    d = os.path.dirname(os.path.abspath(depth_path))
    out = {}
    for key, name in (("p10", "depth_p10.tif"), ("p90", "depth_p90.tif"), ("prob", "flood_probability.tif"),
                      ("members", "ensemble_members.npz")):
        p = os.path.join(d, name)
        out[key] = p if os.path.exists(p) else None
    return out
