# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Lake level, area and volume change from water extents mapped on several dates. No QGIS imports.

For each date the water extent (polygons, or a water mask such as a FloodDepth
water_mask.tif) gives two independent level estimates on the DEM:

- shoreline level: the median of the ground along the waterline, taken halfway
  between each water-edge cell and its dry neighbour (as FloodDepth does for
  flood edges), with its spread (P10-P90) - the level the shoreline sits at;
- area-matched level: the level at which the DEM's connected fill from the
  lake (core.lake) covers the mapped area - the level the area implies.

They agree when the DEM and the mapping agree; a gap points at a DEM that
holds an old water surface, a shoreline under trees, or a mapping error.
Volumes come from the DEM's stage-volume curve, so volume *changes* between
dates above the DEM's own water surface need no bathymetry.

Satellite altimetry levels (e.g. DAHITI, Hydroweb; CSV of date, level) can be
given to compare: the median difference is the datum offset between the
altimetry reference and the DEM.
"""

import csv
import datetime as dt
import html
import json
import math
import os

import numpy as np

from . import lake as LK
from . import raster as R
from . import style as ST

NB4 = [(-1, 0), (1, 0), (0, -1), (0, 1)]


def shoreline_level(z, water, valid=None, edge_exclude=None):
    """(median, p10, p90, n) of the waterline levels of a water mask on z."""
    z = np.asarray(z, "float64")
    water = np.asarray(water, bool)
    valid = np.isfinite(z) if valid is None else (np.asarray(valid, bool) & np.isfinite(z))
    vals = []
    rows, cols = z.shape
    for dr, dc in NB4:
        a = water[max(0, -dr):rows - max(0, dr), max(0, -dc):cols - max(0, dc)]
        b = water[max(0, dr):rows - max(0, -dr), max(0, dc):cols - max(0, -dc)]
        va = valid[max(0, -dr):rows - max(0, dr), max(0, -dc):cols - max(0, dc)]
        vb = valid[max(0, dr):rows - max(0, -dr), max(0, dc):cols - max(0, -dc)]
        za = z[max(0, -dr):rows - max(0, dr), max(0, -dc):cols - max(0, dc)]
        zb = z[max(0, dr):rows - max(0, -dr), max(0, dc):cols - max(0, -dc)]
        m = a & ~b & va & vb
        if edge_exclude is not None:
            ea = edge_exclude[max(0, -dr):rows - max(0, dr), max(0, -dc):cols - max(0, dc)]
            m &= ~ea
        if m.any():
            vals.append(0.5 * (za[m] + zb[m]))
    if not vals:
        return float("nan"), float("nan"), float("nan"), 0
    v = np.concatenate(vals)
    p10, p50, p90 = np.percentile(v, [10, 50, 90])
    return float(p50), float(p10), float(p90), int(v.size)


def level_ensemble(z, masks, grid, sigma, corr_m=150.0, members=50, seed=42, edge_exclude=None, valids=None):
    """Shoreline level of every mask under DEM error: [members, dates] array.

    Each member adds one spatially correlated error field (standard deviation
    sigma, correlation length corr_m) to the DEM and re-reads the median
    waterline level of every date on it. The same field serves every date of
    a member, as one DEM serves the whole series, so a level change carries
    only the part of the error that differs between the two shorelines. A
    constant offset of the whole DEM (datum, bias) is not in it: it moves
    every level alike and cancels in changes. valids: per mask, the cells
    whose water state is known (None: all)."""
    from . import uncertainty as U
    rng = np.random.default_rng(seed)
    corr_cells = corr_m / max(grid.cell_x, 1e-9)
    out = np.full((members, len(masks)), np.nan)
    for k in range(members):
        zk = z + U.correlated_noise(z.shape, sigma, corr_cells, rng)
        for j, m in enumerate(masks):
            if m.any():
                out[k, j] = shoreline_level(zk, m, valid=None if valids is None else valids[j],
                                            edge_exclude=edge_exclude)[0]
    return out


def dem_water_surface(z, water, min_share=0.2):
    """The flat water surface a DEM holds inside a lake (its level on the day the DEM was made), or None.

    DEM producers flatten water bodies; the most common 0.1 m height bin under the water then holds a
    large share of its cells."""
    v = z[water & np.isfinite(z)]
    if v.size < 50:
        return None
    b = np.round(v, 1)
    vals, cnt = np.unique(b, return_counts=True)
    k = int(np.argmax(cnt))
    return float(vals[k]) if cnt[k] >= min_share * v.size else None


def read_netcdf_levels(path):
    """[(date, level)] from a lake water level netCDF such as the Copernicus C3S Lake Water Level product
    (time in days since a date, water_surface_height_above_reference_datum). netCDF4 when installed, else
    GDAL's multidimensional API (QGIS builds ship the netCDF driver)."""
    tname, hname = "time", "water_surface_height_above_reference_datum"
    try:
        import netCDF4
        with netCDF4.Dataset(path) as d:
            hv = d.variables.get(hname) or next(v for k, v in d.variables.items() if "height" in k or "level" in k)
            t = d.variables[tname]
            units = t.units
            times = [float(x) for x in t[:]]
            vals = [float(x) for x in np.ma.filled(hv[:].astype("float64"), np.nan)]
            datum = getattr(d, "surface_reference", "")
    except ImportError:
        from osgeo import gdal
        gdal.UseExceptions()
        ds = gdal.OpenEx(path, gdal.OF_MULTIDIM_RASTER)
        root = ds.GetRootGroup()
        t = root.OpenMDArray(tname)
        units = next((a.Read() for a in t.GetAttributes() if a.GetName() == "units"), "days since 1950-01-01")
        times = [float(x) for x in t.ReadAsArray()]
        names = root.GetMDArrayNames()
        hn = hname if hname in names else next(n for n in names if "height" in n or "level" in n)
        vals = [float(x) for x in root.OpenMDArray(hn).ReadAsArray()]
        datum = next((a.Read() for a in root.GetAttributes() if a.GetName() == "surface_reference"), "")
    base = _parse_date(units.split("since", 1)[1].strip()) if "since" in units else dt.date(1950, 1, 1)
    scale = 1.0 / 86400.0 if units.startswith("second") else (1.0 / 24.0 if units.startswith("hour") else 1.0)
    out = [(base + dt.timedelta(days=tt * scale), v) for tt, v in zip(times, vals) if math.isfinite(v) and abs(v) < 1e5]
    read_netcdf_levels.datum = datum
    return sorted(out)


def read_altimetry(path):
    """[(date, level)] from a CSV with a date column and a level column (names found by keyword; DAHITI
    and Hydroweb exports work), or a netCDF (C3S Lake Water Level). Dates as YYYY-MM-DD (time part
    ignored) or decimal years."""
    if str(path).lower().endswith((".nc", ".nc4")):
        return read_netcdf_levels(path)
    rows = []
    with open(path, encoding="utf-8-sig", errors="replace") as f:
        lines = [ln for ln in f if ln.strip() and not ln.lstrip().startswith("#")]
    if not lines:
        return rows
    delim = next((d for d in (";", ",", "\t") if d in lines[0]), None)
    rd = [ln.strip().split(delim) if delim else ln.split() for ln in lines]
    if not rd:
        return rows
    head = [h.strip().lower() for h in rd[0]]
    di = next((i for i, h in enumerate(head) if "date" in h or "time" in h), None)
    li = next((i for i, h in enumerate(head) if any(k in h for k in ("level", "height", "wse", "stage", "elev"))), None)
    body = rd[1:] if di is not None or li is not None else rd
    di = 0 if di is None else di
    li = 1 if li is None else li
    for r in body:
        if len(r) <= max(di, li):
            continue
        d = _parse_date(r[di])
        try:
            lv = float(r[li])
        except ValueError:
            continue
        if d is not None and math.isfinite(lv):
            rows.append((d, lv))
    return sorted(rows)


def _parse_date(text):
    t = str(text).strip()
    try:
        return dt.date.fromisoformat(t[:10])
    except ValueError:
        pass
    try:
        y = float(t)
        if 1900 < y < 2200:
            yi = int(y)
            start = dt.date(yi, 1, 1)
            days = (dt.date(yi + 1, 1, 1) - start).days
            return start + dt.timedelta(days=int(round((y - yi) * days)))
    except ValueError:
        pass
    return None


def run_lake_series(dem_paths, extents, out_dir, aoi_wkts=None, aoi_crs=None, max_level=None, altimetry=None,
                    altimetry_days=10, cell=0.0, title=None, progress=None, members=50, sigma_dem=None,
                    corr_m=150.0, seed=42):
    """extents: [(date 'YYYY-MM-DD', {'wkts', 'crs'} or {'mask': path, 'values': (1, 2)})], any order.
    members: DEM-error ensemble of the shoreline levels (0 = off); sigma_dem None = preset from the DEM name.
    Returns the info dict; writes lake_series.csv, lake_series.html and lake_series.gpkg."""
    from . import dem as DM
    rng_seed = int(seed)                       # `seed` is reused below for the fill's seed cells
    prog = progress or (lambda f, m: None)
    os.makedirs(out_dir, exist_ok=True)
    if len(extents) < 1:
        raise LK.LakeError("Give the water extent of at least one date.")
    ext = sorted(extents, key=lambda e: e[0])
    bounds, bwkt = None, None
    for _, e in ext:
        if e.get("wkts"):
            b = LK._bounds_of(e["wkts"], e.get("crs"))
            if b is not None and (bwkt is None or bwkt == e.get("crs")):
                bwkt = e.get("crs")
                bounds = b if bounds is None else (min(bounds[0], b[0]), min(bounds[1], b[1]),
                                                   max(bounds[2], b[2]), max(bounds[3], b[3]))
        elif e.get("mask"):
            g = R.grid_of(e["mask"])
            b = g.bounds
            if bwkt is None or bwkt == g.wkt:
                bwkt = g.wkt
                bounds = b if bounds is None else (min(bounds[0], b[0]), min(bounds[1], b[1]),
                                                   max(bounds[2], b[2]), max(bounds[3], b[3]))
    aoi = LK._bounds_of(aoi_wkts, aoi_crs) if aoi_wkts else None
    aoi_wkt = aoi_crs
    if aoi is None and bounds is not None:
        pad = 0.15 * max(bounds[2] - bounds[0], bounds[3] - bounds[1])
        aoi = (bounds[0] - pad, bounds[1] - pad, bounds[2] + pad, bounds[3] + pad)
        aoi_wkt = bwkt
    src, notes = DM.dem_source(dem_paths, aoi, aoi_wkt)
    grid, gn = R.analysis_grid(src, aoi, aoi_wkt, cell=cell)
    notes += gn
    z, _ = R.read_on_grid(src, grid, 1, "bilinear", zero_nodata_auto=True)
    z = z.astype("float64")
    if aoi_wkts:
        inside, _ = LK.rasterize(grid, aoi_wkts, aoi_crs, fill=0.0)
        z[inside < 0.5] = np.nan
    edge = LK.edge_mask(z)
    masks, raw, known = [], [], []
    for i, (date, e) in enumerate(ext):
        prog(0.05 + 0.3 * i / len(ext), f"Water extent {date}")
        if e.get("mask"):
            a, _ = R.read_on_grid(e["mask"], grid, 1, "near")
            vals = e.get("values") or (1, 2)
            m = np.isin(np.nan_to_num(a, nan=-1).astype("int64"), list(vals))
            # NoData in the extent raster (cloud, no image) is unknown, not dry: no waterline against it
            kn = np.isfinite(a)
        else:
            r_, _ = LK.rasterize(grid, e["wkts"], e.get("crs"), fill=0.0, all_touched=False)
            m = r_ > 0.5
            kn = np.ones(m.shape, bool)
        raw.append(m)
        masks.append(m & np.isfinite(z))
        known.append(kn)
    lake_area = grid.cell_area()
    k_ref = int(np.argmin([m.sum() for m in raw]))
    ref = masks[k_ref]
    dem_surface = dem_water_surface(z, ref)
    top = max_level
    if top is None:
        zs = [shoreline_level(z, m, valid=k, edge_exclude=edge)[2] for m, k in zip(masks, known) if m.any()]
        top = (max(v for v in zs if math.isfinite(v)) + 5.0) if zs else float(np.nanpercentile(z, 75))
    prog(0.4, "Fill levels from the smallest extent")
    seed = ref
    if not seed.any():
        ref_raw = raw[k_ref]
        # a DEM that masks water as NoData (GEM-15 does): seed from the valid ground around the water
        from .classify import dilate
        for r in (1, 2, 4, 8, 16):
            seed = dilate(ref_raw, r) & np.isfinite(z)
            if seed.any():
                notes.append(f"The DEM has no data under the smallest water extent (water masked as NoData); the "
                             f"fill starts from the ground within {r} cell(s) of it.")
                break
    W = LK.fill_level(z, seed, max_level=top)
    curve = LK.Curve(W, z, lake_area)
    lo = float(np.nanmin(W))
    alt = read_altimetry(altimetry) if altimetry else []
    rows = []
    for (date, _), m, mr, kn in zip(ext, masks, raw, known):
        lvl, p10, p90, n = shoreline_level(z, m, valid=kn, edge_exclude=edge)
        area = float(mr.sum()) * lake_area                          # the mapped water, with or without DEM below it
        la = curve.level_at_area(float(m.sum()) * lake_area, lo, top)   # matched on the DEM's own cells
        row = {"date": date, "area_km2": area / 1e6, "shore_level": lvl, "shore_p10": p10, "shore_p90": p90,
               "shore_n": n, "area_level": la,
               "volume_mcm": curve.volume(lvl) / 1e6 if math.isfinite(lvl) else float("nan"),
               "edge_share": float((m & edge).sum()) / max(int(m.sum()), 1)}
        row["at_dem_surface"] = bool(dem_surface is not None and math.isfinite(lvl) and lvl - dem_surface < 0.5)
        row["inconsistent"] = bool(math.isfinite(lvl) and math.isfinite(la) and abs(lvl - la) > 1.0)
        if alt:
            d0 = dt.date.fromisoformat(date)
            near = min(alt, key=lambda a: abs((a[0] - d0).days))
            if abs((near[0] - d0).days) <= altimetry_days:
                row["altimetry"] = near[1]
                row["altimetry_date"] = near[0].isoformat()
        rows.append(row)
    ens = None
    if members and members > 0:
        from . import uncertainty as U
        sig = sigma_dem if sigma_dem else U.dem_sigma_from_name(dem_paths[0] if dem_paths else "")[0]
        prog(0.6, f"Level ensemble ({members} members, DEM error {sig:g} m)")
        ens = level_ensemble(z, masks, grid, sig, corr_m, members, rng_seed, edge, valids=known)
        for j, r in enumerate(rows):
            col = ens[:, j]
            if np.isfinite(col).any():
                r["level_p10"], r["level_p50"], r["level_p90"] = [float(x) for x in np.nanpercentile(col, [10, 50, 90])]
                d = col - ens[:, 0]
                if np.isfinite(d).any():
                    r["d_level_p10"], r["d_level_p90"] = [float(x) for x in np.nanpercentile(d, [10, 90])]
    v0 = rows[0]["volume_mcm"]
    for r in rows:
        r["d_volume_mcm"] = r["volume_mcm"] - v0 if math.isfinite(r["volume_mcm"]) and math.isfinite(v0) else float("nan")
        r["d_level_m"] = r["shore_level"] - rows[0]["shore_level"]
        r["d_area_km2"] = r["area_km2"] - rows[0]["area_km2"]
    info = {"title": title or "Lake level from mapped extents", "rows": rows, "notes": notes, "dem": dem_paths,
            "grid": {"cols": grid.cols, "rows": grid.rows, "cell_m": grid.cell_x}, "warnings": []}
    if ens is not None:
        info["level_ensemble"] = {"members": int(members), "sigma_dem_m": float(sig), "corr_m": float(corr_m),
                                  "seed": rng_seed, "levels": ens.tolist(),
                                  "method": "correlated DEM error added per member, one field for all dates; "
                                            "median waterline level per date"}
    info["dem_water_surface"] = dem_surface
    pairs = [r for r in rows if "altimetry" in r and math.isfinite(r["shore_level"])]
    good = [r for r in pairs if not r["at_dem_surface"] and not r["inconsistent"]]
    use = good or pairs
    if use:
        off = [r["altimetry"] - r["shore_level"] for r in use]
        info["altimetry_offset_m"] = float(np.median(off))
        info["altimetry_pairs"] = len(off)
        info["altimetry_pairs_dropped"] = len(pairs) - len(use)
        for r in pairs:
            r["altimetry_diff"] = r["altimetry"] - r["shore_level"]
    for r in rows:
        if r["at_dem_surface"]:
            info["warnings"].append(f"{r['date']}: the shoreline is at the DEM's own water surface ({dem_surface:.2f} m, "
                                    "the lake's level when the DEM was made): the level is only known to be at or "
                                    "below it. Left out of the altimetry offset.")
        if r["edge_share"] > 0.01:
            info["warnings"].append(f"{r['date']}: the water touches the edge of the area or the DEM; give a larger "
                                    "area of interest (those shoreline cells are left out).")
        if r["inconsistent"]:
            info["warnings"].append(f"{r['date']}: shoreline level {r['shore_level']:.2f} m and area-matched level "
                                    f"{r['area_level']:.2f} m differ by more than 1 m: check the mapped extent "
                                    "(missed water under vegetation, floating plants) and the DEM's age.")
    outs = {"csv": os.path.join(out_dir, "lake_series.csv"), "html": os.path.join(out_dir, "lake_series.html"),
            "gpkg": os.path.join(out_dir, "lake_series.gpkg"), "fill_level": os.path.join(out_dir, "fill_level.tif")}
    R.write_raster(outs["fill_level"], W.astype("float32"), grid)
    with open(outs["csv"], "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        cols = ["date", "area_km2", "shore_level", "shore_p10", "shore_p90", "shore_n", "area_level", "volume_mcm",
                "d_level_m", "d_area_km2", "d_volume_mcm", "altimetry", "altimetry_date", "level_p10", "level_p90",
                "d_level_p10", "d_level_p90"]
        w.writerow(cols)
        for r in rows:
            w.writerow([("" if r.get(c) is None else (f"{r[c]:.4f}" if isinstance(r[c], float) else r[c])) for c in cols])
    if os.path.exists(outs["gpkg"]):
        os.remove(outs["gpkg"])
    for r, m in zip(rows, masks):
        if m.any():
            LK._polygonize(m, grid, outs["gpkg"], "extents", [("date", r["date"]), ("area_km2", r["area_km2"]),
                                                              ("level", r["shore_level"]),
                                                              ("d_volume_mcm", r["d_volume_mcm"])], append=True)
    write_series_report(outs["html"], info, z, grid, masks)
    info["outputs"] = outs
    outs["json"] = os.path.join(out_dir, "lake_series.json")
    with open(outs["json"], "w", encoding="utf-8") as f:
        json.dump(info, f, indent=1, default=str)
    prog(1.0, "Done")
    return info


def _n(v, nd=2):
    return "-" if v is None or (isinstance(v, float) and not math.isfinite(v)) else f"{v:,.{nd}f}"


def write_series_report(path, info, z, grid, masks):
    ens = info.get("level_ensemble")
    from . import report as RP
    from .series import _line_svg
    rows = info["rows"]
    dates = [r["date"] for r in rows]
    h = [ST.head("FloodDepth - " + info["title"]),
         ST.band(info["title"], [("Dates", f"{dates[0]} to {dates[-1]}" if len(dates) > 1 else dates[0]),
                                 ("DEM", ", ".join(os.path.basename(p) for p in info["dem"])),
                                 ("Grid", f"{info['grid']['cell_m']:g} m")],
                 kicker="FloodDepth - lake level from mapped extents"),
         "<main class='wrap'>", ST.PRINT_HINT, "<div class='kpis'>"]
    if len(rows) > 1:
        a, b = rows[0], rows[-1]
        h.append(f"<div class='kpi'><b>{b['d_level_m']:+.2f} m</b><span>Level change</span>"
                 f"<small>{_n(a['shore_level'])} to {_n(b['shore_level'])} m (shoreline)</small></div>")
        h.append(f"<div class='kpi'><b>{b['d_area_km2']:+,.2f} km²</b><span>Area change</span>"
                 f"<small>{_n(a['area_km2'])} to {_n(b['area_km2'])} km²</small></div>")
        h.append(f"<div class='kpi'><b>{b['d_volume_mcm']:+,.1f} Mm³</b><span>Volume change</span>"
                 "<small>million m³, from the DEM curve</small></div>")
    if "altimetry_offset_m" in info:
        drop = info.get("altimetry_pairs_dropped") or 0
        h.append(f"<div class='kpi'><b>{info['altimetry_offset_m']:+.2f} m</b><span>Altimetry minus DEM level</span>"
                 f"<small>median of {info['altimetry_pairs']} date(s)" + (f"; {drop} flagged left out" if drop else "")
                 + "</small></div>")
    h.append("</div>")
    for wm in info["warnings"]:
        h.append(f"<div class='note warn'>{html.escape(wm)}</div>")
    no = 1
    if len(rows) > 1:
        series = [("Shoreline level", [r["shore_level"] for r in rows], [r["shore_p10"] for r in rows],
                   [r["shore_p90"] for r in rows], "#2171b5"),
                  ("Area-matched level", [r["area_level"] for r in rows], None, None, "#e39a26")]
        h.append(f"<section class='card keep'><h2><span class='no'>{no}</span>Level, area and volume</h2>"
                 + _line_svg(dates, series, "m", "Level (blue: shoreline, band P10-P90; orange: from the area)",
                             w=980, h=230, floor=True)
                 + "<div class='twocol'>"
                 + _line_svg(dates, [("Area", [r["area_km2"] for r in rows], None, None, "#2171b5")], "km²", "Water area",
                             floor=True)
                 + _line_svg(dates, [("Volume", [r["d_volume_mcm"] for r in rows], None, None, "#e39a26")], "Mm³",
                             "Volume change since the first date")
                 + "</div></section>")
        no += 1
    h.append(f"<section class='card keep'><h2><span class='no'>{no}</span>Dates</h2><table class='grid'><tr>"
             "<th>Date</th><th>Area (km²)</th><th>Shoreline level (m)</th><th>Along the shore P10-P90 (m)</th>"
             + ("<th>DEM error P10-P90 (m)</th><th>Change since first, P10-P90 (m)</th>" if ens else "")
             + "<th>Area-matched level (m)</th><th>Volume change (Mm³)</th>"
             + ("<th>Altimetry (m)</th>" if "altimetry_offset_m" in info else "") + "</tr>")
    for r in rows:
        h.append(f"<tr><td>{r['date']}</td><td>{_n(r['area_km2'], 3)}</td><td>{_n(r['shore_level'])}</td>"
                 f"<td>{_n(r['shore_p10'])} - {_n(r['shore_p90'])}</td>"
                 + (f"<td>{_n(r.get('level_p10'))} - {_n(r.get('level_p90'))}</td>"
                    f"<td>{_n(r.get('d_level_p10'))} - {_n(r.get('d_level_p90'))}</td>" if ens else "")
                 + f"<td>{_n(r['area_level'])}</td><td>{_n(r['d_volume_mcm'], 2)}</td>"
                 + (f"<td>{_n(r.get('altimetry'))}</td>" if "altimetry_offset_m" in info else "") + "</tr>")
    h.append("</table>")
    if ens:
        h.append(f"<div class='note'>Along the shore: the spread of the waterline heights around the lake on the "
                 f"DEM (local DEM error, wind set-up, mis-mapped shore). DEM error: the median level in "
                 f"{ens['members']} members, each with a spatially correlated DEM error of {ens['sigma_dem_m']:g} m "
                 f"({ens['corr_m']:g} m correlation, seed {ens['seed']}); one error field serves all dates, so the "
                 "change since the first date carries only the part that differs between the shorelines. A constant "
                 "offset of the whole DEM is not included: it moves every level alike (see the altimetry "
                 "offset).</div>")
    h.append("</section>")
    no += 1
    # map: shorelines by date over the relief
    allm = np.zeros(z.shape, bool)
    for m in masks:
        allm |= m
    fr = RP.flood_frame(allm, share=0.98, pad_frac=0.1)
    r0, r1, c0, c1 = fr[:4]
    step = max(1, int(math.ceil(max(r1 - r0, c1 - c0) / float(RP.MAP_PX))))
    sub = (slice(r0, r1, step), slice(c0, c1, step))
    up = RP.map_up(z[sub].shape)     # small frames: enlarged so the shorelines print thin and sharp

    def fine(a):
        return np.repeat(np.repeat(a, up, 0), up, 1)
    img = RP._compose(RP.supersample(RP._base_image(z[sub], grid.cell_x * step, None), up),
                      [(fine(masks[0][sub]), (158, 202, 225), 0.7)])
    cols = ["#08519c", "#2171b5", "#4292c6", "#e39a26", "#d7301f", "#7f2704"]
    for i, m in enumerate(masks):
        o = RP._outline(fine(m[sub]))
        c = cols[int(round(i * (len(cols) - 1) / max(len(masks) - 1, 1)))]
        img[o] = tuple(int(c[k:k + 2], 16) for k in (1, 3, 5))
    hh, ww = img.shape[:2]
    h.append(f"<section class='card'><h2><span class='no'>{no}</span>Shorelines</h2>"
             + RP._svg_map(RP._png_b64(img), ww, hh, grid.cell_x * step / up, label="Shorelines by date")
             + "<div class='sw'>" + "".join(
                 f"<span><i style='background:{cols[int(round(i * (len(cols) - 1) / max(len(masks) - 1, 1)))]}'></i>"
                 f"{html.escape(r['date'])}</span>" for i, r in enumerate(rows)) + "</div></section>")
    page = ST.finish(h, "Levels are as good as the DEM along the shore and the mapped waterline.")
    with open(path, "w", encoding="utf-8") as f:
        f.write(page)
