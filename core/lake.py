# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Lake and reservoir levels on a DEM. No QGIS imports.

The core is the *fill level* W of every cell: the lowest water level at which
the cell is under water connected to the seed (the lake, a reservoir pool, a
river reach). It is the minimax path height from the seed,

    W = z                                 on the seed cells
    W = max(z, min over the 8 neighbours of W)   elsewhere,

i.e. a priority-flood seeded at the water body rather than at the DEM edge
(Barnes, Lehman and Mulla 2014). It is computed by frontier relaxation in
water-level order, as in QEHT's depression filling (same author), and only up
to `max_level`. From W alone:

- the extent at level L is W <= L (connected ground only, not a bathtub);
- depth = L - bed, area and volume at every level (the stage-area-volume, or
  elevation-area-capacity, curve);
- the level at which a feature first floods is min W under it;
- the spill (sill) level towards a target is min W over the target, and the
  sill itself is where the fill levels from both sides meet at that height.

Barriers (dam crests, dykes, embankments, road formations) are lines or
polygons burnt into the DEM at their crest level (a wall when no crest is
given) before W is computed. A lake bed (bathymetry) only changes depths and
volumes: connectivity is decided by the DEM surface.

Volumes are above the bed surface given: without bathymetry, a DEM's lake
surface is the water level on the day it was made, so the volume below that
level is not counted.
"""

import csv
import html
import json
import math
import os
import time

import numpy as np

from . import raster as R
from . import style as ST

NB = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
BATCH = 4096
BATCH_FRACTION = 0.05
MAX_EXTENT_LEVELS = 30


class LakeError(Exception):
    pass


# ---------------------------------------------------------------- fill level

def fill_level(z, seeds, max_level=None, progress=None):
    """W (float64, NaN where not reached or above max_level) from seed cells.

    z: elevations with NaN for NoData (never entered). seeds: bool mask; seed
    cells take W = z. Cells whose W would exceed max_level are not expanded."""
    z = np.asarray(z, dtype="float64")
    rows, cols = z.shape
    valid = np.isfinite(z)
    seeds = np.asarray(seeds, bool) & valid
    if not seeds.any():
        raise LakeError("The seed does not cover any DEM cell: draw it inside the water body, within the DEM.")
    cap = np.inf if max_level is None else float(max_level)
    Wd = cols + 2
    P = np.full((rows + 2) * Wd, np.inf)
    Z = np.full((rows + 2, cols + 2), np.inf)
    Z[1:-1, 1:-1] = np.where(valid, z, np.inf)
    Zf = Z.reshape(-1)
    V = np.zeros((rows + 2, cols + 2), bool)
    V[1:-1, 1:-1] = valid
    S = np.zeros((rows + 2, cols + 2), bool)
    S[1:-1, 1:-1] = seeds
    Vf, Sf = V.reshape(-1), S.reshape(-1)
    P[Sf] = Zf[Sf]
    offs = np.array([dr * Wd + dc for dr, dc in NB], dtype=np.int64)
    updatable = Vf & ~Sf
    pending = np.flatnonzero(Sf & (P <= cap))
    slot = np.zeros(P.size, dtype=np.int64)
    n_valid = max(int(Vf.sum()), 1)
    it = 0
    while pending.size:
        it += 1
        k = max(BATCH, int(BATCH_FRACTION * pending.size))
        if pending.size > k:
            sel = np.zeros(pending.size, bool)
            sel[np.argpartition(P[pending], k)[:k]] = True
            front, pending = pending[sel], pending[~sel]
        else:
            front, pending = pending, pending[:0]
        cand = (front[:, None] + offs[None, :]).reshape(-1)
        cand = cand[updatable[cand]]
        pos = np.arange(cand.size)
        slot[cand] = pos
        cand = cand[slot[cand] == pos]
        if cand.size == 0:
            continue
        m = P[cand[:, None] + offs[None, :]].min(axis=1)
        new = np.maximum(Zf[cand], m)
        ch = new < P[cand]
        if ch.any():
            P[cand[ch]] = new[ch]
            grow = cand[ch & (new <= cap)]
            if grow.size:
                pending = np.concatenate([pending, grow])
                pos = np.arange(pending.size)
                slot[pending] = pos
                pending = pending[slot[pending] == pos]
        if progress is not None and it % 200 == 0:
            done = int(np.isfinite(P[Vf]).sum())
            progress(min(0.99, done / float(n_valid)), "Fill levels from the water body")
    W = P.reshape(rows + 2, cols + 2)[1:-1, 1:-1].copy()
    W[~valid | (W > cap)] = np.nan
    W[~np.isfinite(W)] = np.nan
    return W


# ---------------------------------------------------------------- inputs on the grid

def _ogr():
    from osgeo import ogr
    ogr.UseExceptions()
    return ogr


def _layer(grid, wkts, crs_wkt, values=None):
    """In-memory OGR layer (grid CRS) of the geometries, with field v."""
    from osgeo import osr
    ogr = _ogr()
    srs = R.srs_from_wkt(grid.wkt)
    src = R.srs_from_wkt(crs_wkt) if crs_wkt else srs
    ct = None if src.IsSame(srs) else osr.CoordinateTransformation(src, srs)
    ds = ogr.GetDriverByName("Memory").CreateDataSource("m")
    lyr = ds.CreateLayer("m", srs=srs, geom_type=ogr.wkbUnknown)
    lyr.CreateField(ogr.FieldDefn("v", ogr.OFTReal))
    n = 0
    for i, w in enumerate(wkts or []):
        if not w:
            continue
        g = ogr.CreateGeometryFromWkt(w)
        if g is None or g.IsEmpty():
            continue
        if ct is not None:
            g.Transform(ct)
        f = ogr.Feature(lyr.GetLayerDefn())
        f.SetGeometry(g)
        f.SetField("v", float(values[i]) if values is not None and values[i] is not None else 1.0)
        lyr.CreateFeature(f)
        n += 1
    return ds, lyr, n


def rasterize(grid, wkts, crs_wkt, values=None, fill=0.0, all_touched=True, dtype="float64"):
    """Burn geometries (value v, or 1) onto the grid."""
    from osgeo import gdal
    ds, lyr, n = _layer(grid, wkts, crs_wkt, values)
    gtype = gdal.GDT_Float64 if dtype == "float64" else gdal.GDT_Int32
    mem = gdal.GetDriverByName("MEM").Create("", grid.cols, grid.rows, 1, gtype)
    mem.SetGeoTransform(grid.gt)
    mem.SetProjection(grid.wkt)
    b = mem.GetRasterBand(1)
    b.Fill(fill)
    if n:
        opts = ["ATTRIBUTE=v"] + (["ALL_TOUCHED=TRUE"] if all_touched else [])
        gdal.RasterizeLayer(mem, [1], lyr, options=opts)
    return b.ReadAsArray().astype(dtype), n


def burn_barriers(z, grid, wkts, crs_wkt, crests=None, default_crest=None):
    """z with barriers raised to their crest (never lowered). A barrier with no
    crest (and no default) is a wall: it is not overtopped within the run.
    Returns (z, barrier mask, crest array with NaN off the barriers)."""
    if not wkts:
        return z, np.zeros(z.shape, bool), np.full(z.shape, np.nan)
    vals = []
    for i in range(len(wkts)):
        c = crests[i] if crests is not None and i < len(crests) else None
        c = default_crest if c is None or (isinstance(c, float) and not math.isfinite(c)) else c
        vals.append(1e9 if c is None else float(c))
    crest, n = rasterize(grid, wkts, crs_wkt, vals, fill=np.nan)
    m = np.isfinite(crest)
    z2 = z.copy()
    z2[m] = np.where(np.isfinite(z[m]), np.maximum(z[m], crest[m]), crest[m])
    crest[crest >= 1e8] = np.inf
    return z2, m, np.where(m, crest, np.nan)


def bed_surface(z, bed=None, mode="elevation", ref_level=None):
    """The bottom used for depths and volumes: the DEM, lowered by a bathymetry
    raster where it has values. mode 'elevation': bed levels; 'depth': depths
    below ref_level (e.g. GLOBathy, depths below the lake surface)."""
    if bed is None:
        return z.copy()
    b = np.asarray(bed, "float64")
    if mode == "depth":
        if ref_level is None:
            raise LakeError("A bathymetry given as depths needs the water level it is measured from.")
        b = float(ref_level) - np.abs(b)
    ok = np.isfinite(b)
    out = z.copy()
    out[ok] = np.where(np.isfinite(z[ok]), np.minimum(z[ok], b[ok]), b[ok])
    return out


# ---------------------------------------------------------------- curves

def parse_levels(text):
    """'990, 991.5' or '990:1000:0.5' (start:stop:step) -> sorted list."""
    t = (text or "").strip()
    if not t:
        return []
    if ":" in t:
        p = [float(x) for x in t.split(":")]
        if len(p) != 3 or p[2] <= 0 or p[1] < p[0]:
            raise ValueError("Write a level range as start:stop:step, e.g. 990:1000:0.5.")
        n = int(math.floor((p[1] - p[0]) / p[2] + 1e-9)) + 1
        if n > 2000:
            raise ValueError("That range gives more than 2000 levels: use a larger step.")
        return [round(p[0] + i * p[2], 6) for i in range(n)]
    try:
        return sorted({float(x) for x in t.replace(";", ",").split(",") if x.strip()})
    except ValueError:
        raise ValueError(f"Levels must be numbers separated by commas, or start:stop:step (got '{text}').")


class Curve(object):
    """Area (m2) and volume (m3) at any level from W, the bed and the cell area."""

    def __init__(self, W, bed, cell_area):
        ok = np.isfinite(W) & np.isfinite(bed)
        w = W[ok].astype("float64")
        b = bed[ok].astype("float64")
        order = np.argsort(w, kind="stable")
        self.w = w[order]
        self.cell_area = float(cell_area)
        self.cum_n = np.arange(1, self.w.size + 1, dtype="float64")
        self.cum_b = np.cumsum(b[order])

    def area(self, level):
        L = np.atleast_1d(np.asarray(level, "float64"))
        k = np.searchsorted(self.w, L, side="right")
        out = k * self.cell_area
        return out if np.ndim(level) else float(out[0])

    def volume(self, level):
        L = np.atleast_1d(np.asarray(level, "float64"))
        k = np.searchsorted(self.w, L, side="right")
        sb = np.where(k > 0, self.cum_b[np.maximum(k - 1, 0)], 0.0)
        out = (k * L - sb) * self.cell_area
        return out if np.ndim(level) else float(out[0])

    def level_at_volume(self, v, lo, hi):
        """The level holding volume v (bisection between lo and hi; NaN outside)."""
        if not (self.volume(lo) <= v <= self.volume(hi)):
            return float("nan")
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if self.volume(mid) < v:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def level_at_area(self, a, lo, hi):
        if not (self.area(lo) <= a <= self.area(hi)):
            return float("nan")
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if self.area(mid) < a:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)


def curve_table(curve, lo, hi, step):
    lv = np.arange(lo, hi + step * 0.5, step)
    a = curve.area(lv)
    v = curve.volume(lv)
    return [{"level": round(float(L), 4), "area_km2": float(A) / 1e6, "volume_mcm": float(V) / 1e6}
            for L, A, V in zip(lv, a, v)]


# ---------------------------------------------------------------- spill points

def spill(W_seed, z, target, max_level=None):
    """Sill between the seed and a target mask: the level and the saddle cell.
    {'level', 'row', 'col', 'reached'}; level NaN when the target is not
    reached below max_level."""
    t = np.asarray(target, bool) & np.isfinite(z)
    if not t.any():
        return {"level": float("nan"), "row": None, "col": None, "reached": False}
    tw = W_seed[t]
    if not np.isfinite(tw).any():
        return {"level": float("nan"), "row": None, "col": None, "reached": False}
    S = float(np.nanmin(tw))
    W_t = fill_level(z, t, max_level=S + 1e-6)
    tol = 1e-6 + 1e-9 * abs(S)
    ws = np.where(np.isfinite(W_seed), W_seed, np.inf)
    wt = np.where(np.isfinite(W_t), W_t, np.inf)

    def nmin(a):
        pad = np.pad(a, 1, constant_values=np.inf)
        out = np.full(a.shape, np.inf)
        for dr, dc in NB:
            out = np.minimum(out, pad[1 + dr:1 + dr + a.shape[0], 1 + dc:1 + dc + a.shape[1]])
        return out
    ground_at = np.isfinite(z) & (np.abs(z - S) <= max(0.005, tol))
    seed_side = nmin(ws) < S - tol
    target_side = nmin(wt) < S - tol
    for cand in (ground_at & seed_side & target_side,               # a sharp pass: touches both sides
                 ground_at & seed_side & (wt <= S + tol),            # a flat pass: the seed-side edge of it
                 ground_at & (ws <= S + tol) & (wt <= S + tol)):
        if cand.any():
            break
    rr, cc = np.nonzero(cand)
    if rr.size == 0:
        return {"level": S, "row": None, "col": None, "reached": True}
    k = rr.size // 2
    order = np.lexsort((cc, rr))
    return {"level": S, "row": int(rr[order[k]]), "col": int(cc[order[k]]), "reached": True, "cells": int(rr.size)}


def spill_ensemble(zb, seed, targets, grid, sigma, corr_m=150.0, members=20, rng_seed=42, max_level=None):
    """Spill level of each target under DEM error: [members, targets] array (NaN: not reached).

    Each member adds one correlated DEM error field to the terrain and refills
    from the seed; the spill level is the lowest fill level on the target."""
    from . import uncertainty as U
    rng = np.random.default_rng(rng_seed)
    out = np.full((members, len(targets)), np.nan)
    corr_cells = corr_m / max(grid.cell_x, 1e-9)
    for k in range(members):
        zk = zb + U.correlated_noise(zb.shape, sigma, corr_cells, rng)
        Wk = fill_level(zk, seed & np.isfinite(zk), max_level=max_level)
        for j, t in enumerate(targets):
            tw = Wk[t & np.isfinite(zk)]
            if tw.size and np.isfinite(tw).any():
                out[k, j] = float(np.nanmin(tw))
    return out


def edge_mask(z):
    valid = np.isfinite(z)
    e = np.zeros(z.shape, bool)
    e[0, :] = e[-1, :] = True
    e[:, 0] = e[:, -1] = True
    pad = np.pad(~valid, 1, constant_values=True)
    near = np.zeros(z.shape, bool)
    for dr, dc in NB:
        near |= pad[1 + dr:1 + dr + z.shape[0], 1 + dc:1 + dc + z.shape[1]]
    return valid & (e | near)


# ---------------------------------------------------------------- features

class _ArraySurface(object):
    """Adapter so core.exposure samplers read -W (their maxima become minima of W)."""

    def __init__(self, grid, arr):
        self.grid = grid
        self.depth = arr
        self.p10 = self.p90 = self.prob = None

    def at(self, rr, cc):
        rr = np.asarray(rr, "int64")
        cc = np.asarray(cc, "int64")
        inside = (rr >= 0) & (cc >= 0) & (rr < self.grid.rows) & (cc < self.grid.cols)
        v = self.depth[np.where(inside, rr, 0), np.where(inside, cc, 0)].astype("float64")
        v[~inside] = np.nan
        return {"depth": v, "p10": None, "p90": None, "prob": None, "inside": inside}


def first_levels(W, grid, layer):
    """Level at which each feature first floods (min W under it; NaN when not
    within the run). layer: {'wkts', 'crs', 'geom'}."""
    from . import exposure as E
    surf = _ArraySurface(grid, np.where(np.isfinite(W), -W, np.nan))
    geom = layer.get("geom", "point")
    if geom == "line":
        items = E.sample_lines(surf, layer["wkts"], layer.get("crs", ""), (1e9,), -1e18)
        return [(-it["depth_max"] if np.isfinite(it["depth_max"]) else float("nan"), it["length_m"]) for it in items]
    fn = E.sample_polygons if geom == "polygon" else E.sample_points
    items = fn(surf, layer["wkts"], layer.get("crs", ""))
    return [(-it["depth_max"] if np.isfinite(it["depth_max"]) else float("nan"), None) for it in items]


def line_flooded_length(W, grid, layer, level):
    """Flooded length (m) of each line at a level."""
    from . import exposure as E
    surf = _ArraySurface(grid, np.where(np.isfinite(W) & (W <= level), 1.0, np.nan))
    items = E.sample_lines(surf, layer["wkts"], layer.get("crs", ""), (1e9,), 0.0)
    return [it["flooded_m"] for it in items]


# ---------------------------------------------------------------- run

class LakeOptions(object):
    def __init__(self, dem_paths, seed_wkts, seed_crs, out_dir, levels=None, max_level=None, start_level=None,
                 curve_step=None, aoi_wkts=None, aoi_crs=None, barrier_wkts=None, barrier_crs=None, barrier_crests=None,
                 barrier_default_crest=None, bed_path=None, bed_mode="elevation", bed_ref_level=None,
                 target_wkts=None, target_crs=None, target_names=None, edge_spill=False, layers=None,
                 depth_rasters="top", title=None, cell=0.0, target_volume=None, target_area=None,
                 spill_members=0, sigma_dem=None, corr_m=150.0, rng_seed=42):
        self.dem_paths = list(dem_paths) if isinstance(dem_paths, (list, tuple)) else [dem_paths]
        self.seed_wkts, self.seed_crs = list(seed_wkts or []), seed_crs
        self.out_dir = out_dir
        self.levels = list(levels or [])
        self.max_level, self.start_level = max_level, start_level
        self.curve_step = curve_step
        self.aoi_wkts, self.aoi_crs = aoi_wkts, aoi_crs
        self.barrier_wkts, self.barrier_crs = list(barrier_wkts or []), barrier_crs
        self.barrier_crests, self.barrier_default_crest = barrier_crests, barrier_default_crest
        self.bed_path, self.bed_mode, self.bed_ref_level = bed_path, bed_mode, bed_ref_level
        self.target_wkts, self.target_crs = list(target_wkts or []), target_crs
        self.target_names = target_names
        self.edge_spill = edge_spill
        self.layers = layers or {}
        self.depth_rasters = depth_rasters
        self.title = title
        self.cell = cell
        self.target_volume, self.target_area = target_volume, target_area
        self.spill_members, self.sigma_dem, self.corr_m, self.rng_seed = spill_members, sigma_dem, corr_m, rng_seed


def _bounds_of(wkts, crs_wkt):
    ogr = _ogr()
    env = None
    for w in wkts or []:
        if not w:
            continue
        g = ogr.CreateGeometryFromWkt(w)
        if g is None or g.IsEmpty():
            continue
        e = g.GetEnvelope()
        env = e if env is None else (min(env[0], e[0]), max(env[1], e[1]), min(env[2], e[2]), max(env[3], e[3]))
    if env is None:
        return None
    return (env[0], env[2], env[1], env[3])


def _polygonize(mask, grid, path, layer, fields, append=False):
    """Write mask polygons (dissolved into one multipolygon) with fields."""
    from osgeo import gdal
    ogr = _ogr()
    mem = gdal.GetDriverByName("MEM").Create("", grid.cols, grid.rows, 1, gdal.GDT_Byte)
    mem.SetGeoTransform(grid.gt)
    mem.SetProjection(grid.wkt)
    b = mem.GetRasterBand(1)
    b.WriteArray(mask.astype("uint8"))
    b.SetNoDataValue(0)
    srs = R.srs_from_wkt(grid.wkt)
    tmp = ogr.GetDriverByName("Memory").CreateDataSource("p")
    tl = tmp.CreateLayer("p", srs=srs, geom_type=ogr.wkbPolygon)
    tl.CreateField(ogr.FieldDefn("v", ogr.OFTInteger))
    gdal.Polygonize(b, b, tl, 0, [], callback=None)
    multi = ogr.Geometry(ogr.wkbMultiPolygon)
    for f in tl:
        multi.AddGeometry(f.GetGeometryRef().Clone())
    drv = ogr.GetDriverByName("GPKG")
    ds = drv.Open(path, 1) if (append and os.path.exists(path)) else drv.CreateDataSource(path)
    lyr = ds.GetLayerByName(layer)
    if lyr is None:
        lyr = ds.CreateLayer(layer, srs=srs, geom_type=ogr.wkbMultiPolygon)
        for name, val in fields:
            lyr.CreateField(ogr.FieldDefn(name, ogr.OFTReal if isinstance(val, float) else
                                          (ogr.OFTInteger if isinstance(val, int) else ogr.OFTString)))
    f = ogr.Feature(lyr.GetLayerDefn())
    f.SetGeometry(multi)
    for name, val in fields:
        f.SetField(name, val)
    lyr.CreateFeature(f)
    ds = None
    return path


def _write_points(path, layer, grid, rows, fields_spec, append=True):
    """Point layer from [(x, y, {field: value})]."""
    ogr = _ogr()
    srs = R.srs_from_wkt(grid.wkt)
    drv = ogr.GetDriverByName("GPKG")
    ds = drv.Open(path, 1) if (append and os.path.exists(path)) else drv.CreateDataSource(path)
    lyr = ds.CreateLayer(layer, srs=srs, geom_type=ogr.wkbPoint)
    for name, kind in fields_spec:
        lyr.CreateField(ogr.FieldDefn(name, {"r": ogr.OFTReal, "i": ogr.OFTInteger, "s": ogr.OFTString}[kind]))
    for x, y, vals in rows:
        f = ogr.Feature(lyr.GetLayerDefn())
        g = ogr.Geometry(ogr.wkbPoint)
        g.AddPoint_2D(float(x), float(y))
        f.SetGeometry(g)
        for k, v in vals.items():
            if v is not None and not (isinstance(v, float) and not math.isfinite(v)):
                f.SetField(k, v)
        lyr.CreateFeature(f)
    ds = None


def run_lake(opt, progress=None, log=None):
    """Run the lake / reservoir analysis; writes the outputs and returns the info dict."""
    from . import dem as DM
    t0 = time.time()
    say = log or (lambda m: None)
    prog = progress or (lambda f, m: None)
    os.makedirs(opt.out_dir, exist_ok=True)
    if not opt.seed_wkts:
        raise LakeError("Give the water body: a polygon, line or point inside the lake, reservoir pool or river.")
    levels = sorted(set(float(x) for x in opt.levels))
    aoi = _bounds_of(opt.aoi_wkts, opt.aoi_crs) if opt.aoi_wkts else None
    aoi_crs = opt.aoi_crs
    if aoi is None:
        sb = _bounds_of(opt.seed_wkts, opt.seed_crs)
        if sb is None:
            raise LakeError("The water body has no geometry.")
    src, notes = DM.dem_source(opt.dem_paths, aoi, aoi_crs)
    grid, gnotes = R.analysis_grid(src, aoi, aoi_crs, cell=opt.cell)
    notes += gnotes
    prog(0.05, "Reading the DEM")
    z, _ = R.read_on_grid(src, grid, 1, "bilinear", zero_nodata_auto=True)
    z = z.astype("float64")
    if not np.isfinite(z).any():
        raise LakeError("The DEM has no data over the area.")
    if opt.aoi_wkts:
        inside, _ = rasterize(grid, opt.aoi_wkts, opt.aoi_crs, fill=0.0, all_touched=True)
        z[inside < 0.5] = np.nan
    ground = z.copy()
    zb, bmask, crest = burn_barriers(z, grid, opt.barrier_wkts, opt.barrier_crs, opt.barrier_crests,
                                     opt.barrier_default_crest)
    seed, nseed = rasterize(grid, opt.seed_wkts, opt.seed_crs, fill=0.0, all_touched=True)
    seed = (seed > 0.5) & np.isfinite(zb) & ~bmask
    if not seed.any():
        raise LakeError("The water body does not cover any DEM cell inside the area (or only barrier cells).")
    seed_z = ground[seed]
    seed_level = float(np.nanpercentile(seed_z, 10))
    start = opt.start_level if opt.start_level is not None else seed_level
    top = opt.max_level if opt.max_level is not None else (max(levels) if levels else None)
    if top is None:
        raise LakeError("Give the levels to map (e.g. 990:1000:0.5) or a highest level.")
    if levels and max(levels) > top:
        top = max(levels)
    prog(0.1, "Fill levels from the water body")
    W = fill_level(zb, seed, max_level=top, progress=lambda f, m: prog(0.1 + 0.5 * f, m))
    W[bmask & ~(np.isfinite(W))] = np.nan
    bed = None
    bed_note = "DEM surface (the DEM's own water surface is the floor: volume below it is not counted)"
    if opt.bed_path:
        bv, _ = R.read_on_grid(opt.bed_path, grid, 1, "bilinear")
        bed = bed_surface(ground, bv.astype("float64"), opt.bed_mode, opt.bed_ref_level)
        bed_note = (f"bathymetry {os.path.basename(opt.bed_path)} ({opt.bed_mode}"
                    + (f" below {opt.bed_ref_level:g} m" if opt.bed_mode == "depth" else "") + ") under the DEM")
    else:
        bed = ground
    bedv = np.where(np.isfinite(bed), bed, zb)
    cell_area = grid.cell_area()
    curve = Curve(W, bedv, cell_area)
    step = opt.curve_step or max(0.01, round((top - min(start, float(np.nanmin(W)))) / 200.0, 2) or 0.1)
    lo_curve = math.floor(min(start, float(np.nanmin(W))) / step) * step
    table = curve_table(curve, lo_curve, top, step)
    v0 = curve.volume(start)
    a0 = curve.area(start)

    info = {"title": opt.title or "Lake and reservoir levels", "grid": {"cols": grid.cols, "rows": grid.rows,
            "cell_m": grid.cell_x, "crs": R.srs_from_wkt(grid.wkt).GetName()}, "notes": notes,
            "seed_cells": int(seed.sum()), "seed_level_p10": seed_level, "start_level": start, "max_level": top,
            "bed": bed_note, "barriers": int(len(opt.barrier_wkts)), "levels": [], "spill": [], "warnings": [],
            "dem": opt.dem_paths}
    if opt.bed_path is None:
        info["warnings"].append("Volumes are above the DEM surface. Under a lake, a DEM holds the water surface of "
                                "the day it was made: volume changes between levels above it are right, absolute "
                                "volumes below it need bathymetry (e.g. GLOBathy, a survey).")
    if bmask.any():
        crests = crest[np.isfinite(crest)]
        lowc = float(np.min(crests)) if crests.size else float("inf")
        info["barrier_lowest_crest"] = lowc if math.isfinite(lowc) else None
        if math.isfinite(lowc) and top >= lowc:
            info["warnings"].append(f"Levels from {lowc:.2f} m reach the lowest barrier crest: above it, water "
                                    "crosses the barrier wherever the ground behind is lower.")
    reach = np.isfinite(W)
    first_spill = None
    edge = edge_mask(np.where(np.isfinite(zb), zb, np.nan))
    if levels and (edge & reach & (W <= max(levels))).any():
        lv_edge = float(np.nanmin(W[edge]))
        info["warnings"].append(f"From {lv_edge:.2f} m the water reaches the edge of the area: beyond it the "
                                "extent and volume are cut off. Give a larger area.")
        info["edge_level"] = lv_edge

    # levels: extents, areas, volumes, depth rasters
    gpkg = os.path.join(opt.out_dir, "lake_levels.gpkg")
    if os.path.exists(gpkg):
        os.remove(gpkg)
    prog(0.65, "Extents and depths")
    shown = levels if len(levels) <= MAX_EXTENT_LEVELS else levels[::int(math.ceil(len(levels) / MAX_EXTENT_LEVELS))]
    for L in levels:
        A, Vv = curve.area(L), curve.volume(L)
        wet = reach & (W <= L)
        d = np.where(wet, L - bedv, np.nan)
        row = {"level": L, "area_km2": A / 1e6, "volume_mcm": Vv / 1e6, "d_area_km2": (A - a0) / 1e6,
               "d_volume_mcm": (Vv - v0) / 1e6, "max_depth_m": float(np.nanmax(d)) if wet.any() else 0.0,
               "mean_depth_m": float(np.nanmean(d)) if wet.any() else 0.0}
        info["levels"].append(row)
        if L in shown and wet.any():
            _polygonize(wet, grid, gpkg, "extents", [("level", float(L)), ("area_km2", row["area_km2"]),
                                                     ("volume_mcm", row["volume_mcm"]),
                                                     ("d_volume_mcm", row["d_volume_mcm"])], append=True)
        if opt.depth_rasters == "all":
            R.write_raster(os.path.join(opt.out_dir, f"depth_{L:g}.tif"), d.astype("float32"), grid)
    outs = {"fill_level": os.path.join(opt.out_dir, "fill_level.tif"), "levels_gpkg": gpkg,
            "curve_csv": os.path.join(opt.out_dir, "stage_area_volume.csv")}
    R.write_raster(outs["fill_level"], np.where(reach, W, np.nan).astype("float32"), grid,
                   tags={"description": "Level (m) at which each cell is first under water connected to the water body"})
    if levels:
        L = max(levels)
        d = np.where(reach & (W <= L), L - bedv, np.nan)
        outs["depth_top"] = os.path.join(opt.out_dir, "depth_top.tif")
        R.write_raster(outs["depth_top"], d.astype("float32"), grid, tags={"level": f"{L:g}"})
    with open(outs["curve_csv"], "w", newline="", encoding="utf-8") as f:
        w_ = csv.writer(f)
        w_.writerow(["level_m", "area_km2", "volume_mcm", "volume_above_start_mcm"])
        for r in table:
            w_.writerow([f"{r['level']:.3f}", f"{r['area_km2']:.6f}", f"{r['volume_mcm']:.6f}",
                         f"{r['volume_mcm'] - v0 / 1e6:.6f}"])
    info["curve"] = table
    info["start_area_km2"], info["start_volume_mcm"] = a0 / 1e6, v0 / 1e6

    # inverse questions
    hi_ = top
    if opt.target_volume is not None:
        info["level_for_volume"] = {"volume_mcm": opt.target_volume,
                                    "level": curve.level_at_volume(v0 + opt.target_volume * 1e6, start, hi_)}
    if opt.target_area is not None:
        info["level_for_area"] = {"area_km2": opt.target_area,
                                  "level": curve.level_at_area(opt.target_area * 1e6, start, hi_)}

    # spill points
    prog(0.75, "Spill levels")
    sp_rows = []
    targets = []
    if opt.target_wkts:
        for i, w in enumerate(opt.target_wkts):
            if not w:
                continue
            m, _ = rasterize(grid, [w], opt.target_crs, fill=0.0, all_touched=True)
            name = (opt.target_names[i] if opt.target_names and i < len(opt.target_names) else "") or f"Target {i + 1}"
            targets.append((name, m > 0.5))
    if opt.edge_spill:
        targets.append(("Edge of the area (overflow out of the basin)", edge & ~seed))
    for name, m in targets:
        s = spill(W, zb, m, max_level=top)
        x = y = None
        if s.get("row") is not None:
            x, y = grid.rowcol_to_xy(s["row"] + 0.5, s["col"] + 0.5)
        row = {"target": name, "level": s["level"], "x": x, "y": y, "reached": s["reached"]}
        if s["reached"]:
            below = s["level"] - max(1e-3, 1e-7 * abs(s["level"]))      # just before the water crosses the sill
            row["volume_from_start_mcm"] = (curve.volume(below) - v0) / 1e6
            row["area_km2"] = curve.area(below) / 1e6
            row["rise_m"] = s["level"] - start
            if bmask.any() and s.get("row") is not None and bmask[s["row"], s["col"]]:
                row["over_barrier"] = True
        info["spill"].append(row)
        if x is not None:
            sp_rows.append((x, y, {"target": name, "level": s["level"], "rise_m": row.get("rise_m"),
                                   "vol_mcm": row.get("volume_from_start_mcm")}))
    if targets and opt.spill_members and opt.spill_members > 0:
        from . import uncertainty as U
        sig = opt.sigma_dem or U.dem_sigma_from_name(opt.dem_paths[0] if opt.dem_paths else "")[0]
        prog(0.78, f"Spill levels under DEM error ({opt.spill_members} members, {sig:g} m)")
        se = spill_ensemble(zb, seed, [m for _, m in targets], grid, sig, opt.corr_m, int(opt.spill_members),
                            opt.rng_seed, max_level=top)
        info["spill_ensemble"] = {"members": int(opt.spill_members), "sigma_dem_m": float(sig),
                                  "corr_m": float(opt.corr_m), "seed": int(opt.rng_seed), "levels": se.tolist()}
        for j, row in enumerate(info["spill"]):
            col = se[:, j]
            row["reached_share"] = float(np.isfinite(col).mean())
            if np.isfinite(col).any():
                row["level_p10"], row["level_p50"], row["level_p90"] = [float(x) for x in
                                                                        np.nanpercentile(col, [10, 50, 90])]
    if sp_rows:
        spec = [("target", "s"), ("level", "r"), ("rise_m", "r"), ("vol_mcm", "r")]
        _write_points(gpkg, "spill_points", grid, sp_rows, spec)

    reached = [s_["level"] for s_ in info["spill"] if s_["reached"]]
    if reached:
        first_spill = min(reached)
        info["first_spill_level"] = first_spill
        above = [r_["level"] for r_ in info["levels"] if r_["level"] > first_spill]
        for r_ in info["levels"]:
            r_["above_spill"] = r_["level"] > first_spill
        if above:
            info["warnings"].append(f"Levels above {first_spill:.2f} m are past a spill level: the still-water extent "
                                    "then fills the connected target to the same level, whereas the water would "
                                    "flow over the sill into it. Read those rows as 'what is under that level', "
                                    "not as a lake that holds it.")

    # features: first flood level
    prog(0.85, "Roads, buildings and places")
    feats = {}
    for kind, layer in (opt.layers or {}).items():
        if not layer or not layer.get("wkts"):
            continue
        fl = first_levels(W, grid, layer)
        rows_ = []
        for i, (lv, length) in enumerate(fl):
            r = {"first_level": lv, "rise_m": (lv - start) if np.isfinite(lv) else float("nan")}
            if length is not None:
                r["length_m"] = length
            if layer.get("names"):
                r["name"] = layer["names"][i]
            rows_.append(r)
        summ = []
        for L in levels:
            n = sum(1 for r in rows_ if np.isfinite(r["first_level"]) and r["first_level"] <= L)
            item = {"level": L, "count": n}
            if layer.get("geom") == "line":
                item["flooded_km"] = sum(line_flooded_length(W, grid, layer, L)) / 1000.0
            summ.append(item)
        feats[kind] = {"items": rows_, "by_level": summ, "geom": layer.get("geom")}
    info["features"] = feats
    info["outputs"] = outs
    info["seconds"] = round(time.time() - t0, 1)
    prog(0.95, "Report")
    info["grid_obj"] = grid
    rep = os.path.join(opt.out_dir, "lake_report.html")
    write_report(rep, info, W, ground, bedv, grid, levels)
    outs["report"] = rep
    info.pop("grid_obj", None)
    with open(os.path.join(opt.out_dir, "lake.json"), "w", encoding="utf-8") as f:
        out = {k: v for k, v in info.items() if k != "features"}
        out["features"] = {k: {"by_level": v["by_level"]} for k, v in feats.items()}
        json.dump(out, f, indent=1, default=float)
    outs["json"] = os.path.join(opt.out_dir, "lake.json")
    say(f"Done in {info['seconds']} s")
    prog(1.0, "Done")
    return info


# ---------------------------------------------------------------- report

LEVEL_COLOURS = ["#c6dbef", "#9ecae1", "#6baed6", "#4292c6", "#2171b5", "#08519c", "#08306b"]


def _n(v, nd=2):
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "-"
    return f"{v:,.{nd}f}"


def curve_svg(table, start=None, marks=None, w=620, h=260):
    """Area and volume against level (level on x)."""
    if len(table) < 2:
        return ""
    L = [r["level"] for r in table]
    A = [r["area_km2"] for r in table]
    V = [r["volume_mcm"] for r in table]
    l0, l1 = min(L), max(L)
    amax = max(A) * 1.08 or 1.0
    vmax = max(V) * 1.08 or 1.0
    Lm, Rm, T, B = 56, 58, 26, 36
    pw, ph = w - Lm - Rm, h - T - B
    X = (lambda v: Lm + pw * (v - l0) / max(l1 - l0, 1e-9))
    Ya = (lambda v: T + ph * (1 - v / amax))
    Yv = (lambda v: T + ph * (1 - v / vmax))
    p = [f"<svg class='chart' viewBox='0 0 {w} {h}' style='max-width:{w}px' role='img' "
         "aria-label='Stage-area-volume curve'>"]
    for k in range(5):
        y = T + ph * k / 4
        p.append(f"<line x1='{Lm}' x2='{w - Rm}' y1='{y:.1f}' y2='{y:.1f}' stroke='currentColor' stroke-opacity='.12'/>")
        p.append(f"<text class='ax' x='{Lm - 6}' y='{y + 4:.1f}' text-anchor='end'>{amax * (1 - k / 4):,.3g}</text>")
        p.append(f"<text class='ax' x='{w - Rm + 6}' y='{y + 4:.1f}'>{vmax * (1 - k / 4):,.3g}</text>")
    for k in range(6):
        v = l0 + (l1 - l0) * k / 5
        p.append(f"<text class='ax' x='{X(v):.1f}' y='{h - 14}' text-anchor='middle'>{v:,.1f}</text>")
    p.append(f"<text class='ax' x='{Lm + pw / 2:.1f}' y='{h - 1}' text-anchor='middle'>Water level (m)</text>")
    p.append(f"<text class='ax' x='{Lm - 6}' y='14' text-anchor='end' fill='#2171b5'>km²</text>"
             f"<text class='ax' x='{w - Rm + 6}' y='14' fill='#e39a26'>million m³</text>")
    if start is not None and l0 <= start <= l1:
        p.append(f"<line x1='{X(start):.1f}' x2='{X(start):.1f}' y1='{T}' y2='{T + ph}' stroke='#5d6377' "
                 "stroke-dasharray='4 3'/>"
                 f"<text class='ax' x='{X(start) + 4:.1f}' y='{T + 12}'>start</text>")
    for name, lv in (marks or []):
        if lv is not None and math.isfinite(lv) and l0 <= lv <= l1:
            p.append(f"<line x1='{X(lv):.1f}' x2='{X(lv):.1f}' y1='{T}' y2='{T + ph}' stroke='#d7301f' "
                     "stroke-dasharray='2 3'/>"
                     f"<text class='ax' x='{X(lv) + 4:.1f}' y='{T + 26}' fill='#d7301f'>{html.escape(name)}</text>")
    p.append("<polyline fill='none' stroke='#2171b5' stroke-width='2.2' points='"
             + " ".join(f"{X(a):.1f},{Ya(b):.1f}" for a, b in zip(L, A)) + "'/>")
    p.append("<polyline fill='none' stroke='#e39a26' stroke-width='2.2' points='"
             + " ".join(f"{X(a):.1f},{Yv(b):.1f}" for a, b in zip(L, V)) + "'/>")
    p.append("</svg>")
    return "".join(p)


def _map(W, ground, grid, levels, spills, max_px=1800, frame_level=None):
    """Extents by level over the relief, with spill points; framed on the water up to frame_level
    (the first spill level: beyond it the extent runs into the target)."""
    from . import report as RP
    fl = frame_level if frame_level is not None else (max(levels) if levels else np.inf)
    reach = np.isfinite(W) & (W <= fl)
    fr = RP.flood_frame(reach if reach.any() else np.isfinite(ground), share=0.99, pad_frac=0.25)
    r0, r1, c0, c1 = fr[:4]
    step = max(1, int(math.ceil(max(r1 - r0, c1 - c0) / float(max_px))))
    sub = (slice(r0, r1, step), slice(c0, c1, step))
    g = ground[sub]
    up = RP.map_up(g.shape)          # small frames: enlarged so the shorelines print thin and sharp
    base = RP.supersample(RP._base_image(g, grid.cell_x * step, None), up)
    Ws = np.repeat(np.repeat(W[sub], up, 0), up, 1)
    layers = []
    lv = levels if len(levels) <= len(LEVEL_COLOURS) else list(np.linspace(min(levels), max(levels), len(LEVEL_COLOURS)))
    for i, L in enumerate(sorted(lv, reverse=True)):
        col = LEVEL_COLOURS[len(LEVEL_COLOURS) - 1 - min(i, len(LEVEL_COLOURS) - 1)]
        rgb = tuple(int(col[k:k + 2], 16) for k in (1, 3, 5))
        layers.append((np.isfinite(Ws) & (Ws <= L), rgb, 0.85))
    img = RP._compose(base, layers)
    for L in lv:
        o = RP._outline(np.isfinite(Ws) & (Ws <= L))
        img[o] = (8, 37, 78)
    h, w = img.shape[:2]
    b64 = RP._png_b64(img)
    svg = RP._svg_map(b64, w, h, grid.cell_x * step / up, label="Extents by level")
    marks = []
    for s in spills:
        if s.get("x") is None:
            continue
        r, c = grid.xy_to_rowcol(s["x"], s["y"])
        px, py = (c - c0 + 0.5) / step * up, (r - r0 + 0.5) / step * up
        if 0 <= px < w and 0 <= py < h:
            fs = max(w, h) / 45.0
            marks.append(f"<circle cx='{px:.1f}' cy='{py:.1f}' r='{max(w, h) / 90:.1f}' fill='#d7301f' "
                         "stroke='#fff' "
                         f"stroke-width='{fs / 8:.1f}'/><text x='{px + max(w, h) / 60:.1f}' y='{py + fs / 3:.1f}' "
                         f"font-size='{fs:.1f}' fill='#d7301f' font-weight='700' font-family='system-ui,sans-serif' "
                         f"stroke='#fff' stroke-width='{fs / 6:.1f}' paint-order='stroke'>"
                         f"Spill to {html.escape(s['target'][:30])}: "
                         f"{s['level']:.2f} m</text>")
    if marks:
        svg = svg.replace("</svg>", "".join(marks) + "</svg>")
    legend = "".join(f"<span><i style='background:{LEVEL_COLOURS[min(i, len(LEVEL_COLOURS) - 1)]}'></i>{L:g} m</span>"
                     for i, L in enumerate(sorted(lv)))
    return svg, legend


def write_report(path, info, W, ground, bed, grid, levels):
    facts = [("DEM", ", ".join(os.path.basename(p) for p in info["dem"])),
             ("Grid", f"{grid.cols:,} x {grid.rows:,}, {grid.cell_x:g} m"),
             ("Start level", f"{info['start_level']:.2f} m"), ("Bed", info["bed"].split(" (")[0])]
    h = [ST.head(f"FloodDepth - {info['title']}"),
         ST.band(info["title"], facts, kicker="FloodDepth - lake and reservoir levels"),
         "<main class='wrap'>", ST.PRINT_HINT, "<div class='kpis'>"]
    held = [r for r in info["levels"] if not r.get("above_spill")]
    top = held[-1] if held else (info["levels"][-1] if info["levels"] else None)
    if top:
        h.append(f"<div class='kpi'><b>{_n(top['area_km2'])} km²</b><span>Water area at {top['level']:g} m</span>"
                 f"<small>+{_n(top['d_area_km2'])} km² on the start level</small></div>")
        h.append(f"<div class='kpi'><b>{_n(top['d_volume_mcm'])} Mm³</b><span>Volume added to {top['level']:g} m</span>"
                 f"<small>million m³ above {info['start_level']:.2f} m</small></div>")
    for s in info["spill"][:2]:
        if s["reached"]:
            h.append(f"<div class='kpi'><b>{s['level']:.2f} m</b><span>Spill to {html.escape(s['target'][:40])}</span>"
                     f"<small>+{_n(s.get('rise_m'))} m; {_n(s.get('volume_from_start_mcm'))} Mm³ from the start</small></div>")
    h.append("</div>")
    for wmsg in info["warnings"]:
        h.append(f"<div class='note warn'>{html.escape(wmsg)}</div>")
    no = 0
    if levels:
        no += 1
        fsp = info.get("first_spill_level")
        svg, legend = _map(W, ground, grid, levels, info["spill"],
                           frame_level=(fsp - 1e-3) if fsp is not None and fsp < max(levels) else None)
        h.append(f"<section class='card'><h2><span class='no'>{no}</span>Extents by level</h2>{svg}"
                 f"<div class='sw'>{legend}</div>"
                 "<p class='sub'>Only ground connected to the water body at each level is shown; hollows behind "
                 "higher ground stay dry until the water reaches them.</p></section>")
    no += 1
    marks = [(s["target"][:18], s["level"]) for s in info["spill"] if s["reached"]]
    h.append(f"<section class='card keep'><h2><span class='no'>{no}</span>Stage-area-volume curve</h2>"
             + curve_svg(info["curve"], info["start_level"], marks)
             + "<p class='sub'>Blue: water area (km², left axis). Orange: volume above the bed (million m³, right axis). "
               "The full table is in stage_area_volume.csv.</p></section>")
    if info["levels"]:
        no += 1
        h.append(f"<section class='card keep'><h2><span class='no'>{no}</span>Levels</h2><table class='grid'>"
                 "<tr><th>Level (m)</th><th>Area (km²)</th><th>Added area (km²)</th><th>Volume (Mm³)</th>"
                 "<th>Added volume (Mm³)</th><th>Max depth (m)</th></tr>")
        for r in info["levels"]:
            mark = " <span class='pill'>past a spill</span>" if r.get("above_spill") else ""
            h.append(f"<tr><td>{r['level']:g}{mark}</td><td>{_n(r['area_km2'], 3)}</td><td>{_n(r['d_area_km2'], 3)}</td>"
                     f"<td>{_n(r['volume_mcm'], 3)}</td><td>{_n(r['d_volume_mcm'], 3)}</td>"
                     f"<td>{_n(r['max_depth_m'])}</td></tr>")
        h.append("</table></section>")
    if info["spill"]:
        no += 1
        h.append(f"<section class='card keep'><h2><span class='no'>{no}</span>Spill levels</h2><table class='grid'>"
                 "<tr><th>Towards</th><th>Spill level (m)</th>"
                 + ("<th>DEM error P10-P90 (m)</th>" if info.get("spill_ensemble") else "")
                 + "<th>Rise (m)</th><th>Volume to the sill (Mm³)</th><th>Area at the sill (km²)</th></tr>")
        se = info.get("spill_ensemble")
        for s in info["spill"]:
            if s["reached"]:
                over = " (over a barrier)" if s.get("over_barrier") else ""
                band = (f"<td>{_n(s.get('level_p10'))} - {_n(s.get('level_p90'))}</td>" if se else "")
                h.append(f"<tr><td>{html.escape(s['target'])}{over}</td><td>{s['level']:.2f}</td>{band}"
                         f"<td>{_n(s.get('rise_m'))}</td><td>{_n(s.get('volume_from_start_mcm'), 3)}</td>"
                         f"<td>{_n(s.get('area_km2'), 3)}</td></tr>")
            else:
                h.append(f"<tr><td>{html.escape(s['target'])}</td><td colspan='{5 if se else 4}'>not reached below "
                         f"{info['max_level']:.2f} m</td></tr>")
        h.append("</table><p class='sub'>The spill level is the lowest water level at which the water body connects "
                 "to the target; the point marks the sill (spill_points in lake_levels.gpkg). The volume and area are "
                 "the water body's just below the sill, from the start level, without inflow, evaporation or outflow."
                 + (f" DEM error: the spill level in {se['members']} members, each with a correlated DEM error of "
                    f"{se['sigma_dem_m']:g} m ({se['corr_m']:g} m correlation, seed {se['seed']}); a sill is a single "
                    "low point, so its level carries the full DEM error, unlike a level averaged along a shoreline."
                    if se else "") + "</p></section>")
    for kind, f in (info.get("features") or {}).items():
        no += 1
        label = {"buildings": "Buildings", "roads": "Roads", "places": "Places"}.get(kind, kind.title())
        h.append(f"<section class='card keep'><h2><span class='no'>{no}</span>{label}: first flooded</h2>"
                 "<table class='grid'><tr><th>Level (m)</th><th>Under water</th>"
                 + ("<th>Road length (km)</th>" if f["geom"] == "line" else "") + "</tr>")
        for r in f["by_level"]:
            h.append(f"<tr><td>{r['level']:g}</td><td>{r['count']:,}</td>"
                     + (f"<td>{_n(r.get('flooded_km'), 2)}</td>" if f["geom"] == "line" else "") + "</tr>")
        h.append("</table>")
        named = [r for r in f["items"] if r.get("name") and np.isfinite(r["first_level"])]
        if named:
            named.sort(key=lambda r: r["first_level"])
            h.append("<h3>First to flood</h3><table class='grid'><tr><th>Name</th><th>First flooded at (m)</th>"
                     "<th>Rise from start (m)</th></tr>")
            for r in named[:25]:
                h.append(f"<tr><td>{html.escape(str(r['name']))}</td><td>{r['first_level']:.2f}</td>"
                         f"<td>{_n(r['rise_m'])}</td></tr>")
            h.append("</table>")
        h.append("</section>")
    if info.get("level_for_volume") or info.get("level_for_area"):
        no += 1
        h.append(f"<section class='card keep'><h2><span class='no'>{no}</span>Inverse</h2><table>")
        if info.get("level_for_volume"):
            q = info["level_for_volume"]
            h.append(f"<tr><th>Level after adding {q['volume_mcm']:g} Mm³</th><td>{_n(q['level'])} m</td></tr>")
        if info.get("level_for_area"):
            q = info["level_for_area"]
            h.append(f"<tr><th>Level with a water area of {q['area_km2']:g} km²</th><td>{_n(q['level'])} m</td></tr>")
        h.append("</table></section>")
    no += 1
    h.append(f"<section class='card'><h2><span class='no'>{no}</span>How it was made</h2><p>Each cell's fill level is the "
             "lowest water level at which it is under water connected to the water body (a priority-flood from the "
             "water body). An extent is every cell at or below the level; depth is the level minus the bed. Barriers "
             "are raised to their crest before the fill. This is a level-pool (still water) estimate: no inflow, "
             "flow, wind set-up or seepage. Its accuracy is the DEM's: a 1 m DEM error moves a gentle shoreline by "
             "the slope's run over 1 m.</p><table>"
             f"<tr><th>Grid</th><td>{html.escape(info['grid']['crs'])}, {info['grid']['cell_m']:g} m</td></tr>"
             f"<tr><th>Water body</th><td>{info['seed_cells']:,} cells, 10th percentile ground {info['seed_level_p10']:.2f} m"
             "</td></tr>"
             f"<tr><th>Bed for volumes</th><td>{html.escape(info['bed'])}</td></tr>"
             f"<tr><th>Barriers</th><td>{info['barriers']}</td></tr>"
             f"<tr><th>Run time</th><td>{info['seconds']} s</td></tr></table></section>")
    page = ST.finish(h, "A still-water estimate on the DEM; check it against surveyed levels before design use.")
    with open(path, "w", encoding="utf-8") as f:
        f.write(page)
    return path
