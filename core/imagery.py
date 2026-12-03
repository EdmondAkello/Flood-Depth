# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""From satellite files to a water mask, automatically.

classify_image() is the whole classification step: identify the bands,
read them onto one grid, build the water index, mask bright cloud, pick a
threshold, clean the mask, and optionally remove permanent water seen in a
pre-event image. Every decision is recorded in `info` for the report.

Modes
-----
water  : water at the time of the image (NDWI, MNDWI, or dark SAR).
trace  : flood TRACE after the water has gone - vegetation lost between a
         pre-event and a post-event image (NDVI drop). For flash floods
         and debris flows (e.g. Mai Mahiu, 29 April 2024) the water drains
         within hours and no optical image shows it; the stripped
         vegetation and fresh sediment do. A trace is not a water extent:
         depths derived from it describe the flood that left the trace and
         carry more uncertainty.
"""

import os

import numpy as np

from . import raster as R
from . import classify as C
from . import sensors as S

CONFIDENT_MNDWI = 0.3   # calibrated on Sen1Floods11 (benchmarks/sen1floods11.py): area bias 1.04

INDEX_NAMES = {"consensus": "NDWI + confident MNDWI (NDWI water, or MNDWI > max(its threshold, 0.3))",
               "ndwi": "NDWI (green, NIR) - McFeeters 1996",
               "mndwi": "MNDWI (green, SWIR1) - Xu 2006",
               "sar": "SAR backscatter (dark = water)",
               "dndvi": "NDVI change post - pre (vegetation loss)"}


SIDECARS = (".ovr", ".aux.xml", ".aux", ".msk", ".xml", ".tfw", ".wld", ".prj", ".rrd")


def scene_from_paths(paths, overrides=None):
    paths = [str(p) for p in paths if p and not str(p).lower().endswith(SIDECARS)]
    if not paths:
        raise ValueError("No image file was given.")
    for p in paths:
        if not os.path.exists(p):
            raise ValueError(f"{p} does not exist.")
    return S.identify(paths, R.band_info, overrides)


def _ref_grid(scene, roles):
    """The grid of the first available role's file, cut to `scene.crop`
    (bounds, wkt) when an area of interest was given."""
    p = None
    for r in roles:
        if r in scene.sources:
            p = scene.sources[r][0]
            break
    if p is None:
        p = next(iter(scene.sources.values()))[0]
    g = R.grid_of(p)
    crop = getattr(scene, "crop", None)
    return R.crop_grid(g, crop[0], crop[1]) if crop else g


def set_crop(scene, bounds, wkt):
    """Read only the part of the image inside `bounds` (any CRS)."""
    if scene is not None and bounds is not None:
        scene.crop = (tuple(bounds), wkt)
    return scene


def read_role(scene, role, grid, notes):
    p, b = scene.sources[role]
    a, g, nt = R.read_band(p, b, bounds=grid.bounds, bounds_wkt=grid.wkt)
    for t in nt:
        if t not in notes:
            notes.append(f"{os.path.basename(p)}: {t}")
    off = scene.offset.get(role, 0.0)
    if off:
        a = a + np.float32(off)
    return R.warp_array(a, g, grid)


def decide_offset(scene, notes):
    """Apply the Sentinel-2 -1000 BOA offset only when the data show it.

    Since processing baseline 04.00 (25 Jan 2022) L2A digital numbers are
    reflectance x 10000 + 1000. Exports that harmonise the values (EO /
    Copernicus Browser, most cloud archives) or rescale them (Browser uint16
    'Raw' = reflectance x 65535) must NOT be shifted. The offset is applied
    when every water-index band has its 1st percentile >= 1000 and its
    99th percentile <= 12000 (the offset DN window) - otherwise not.
    """
    if not scene.offset_candidate:
        return
    stats = []
    for role in ("green", "nir", "swir1"):
        if role not in scene.sources:
            continue
        p, b = scene.sources[role]
        crop = getattr(scene, "crop", None)
        a, _, _ = R.read_band(p, b, bounds=crop[0] if crop else None, bounds_wkt=crop[1] if crop else None)
        v = a[np.isfinite(a) & (a > 0)]
        if v.size == 0:
            return
        stats.append((float(np.percentile(v, 1)), float(np.percentile(v, 99))))
    if stats and all(lo >= 1000.0 and hi <= 12000.0 for lo, hi in stats):
        for role in scene.sources:
            if role not in S.MASK_ROLES:
                scene.offset[role] = -1000.0
        notes.append("Sentinel-2 L2A digital numbers carry the +1000 BOA offset (baseline 04.00+; every band's "
                     "values lie in the offset DN range); it is removed before computing indices.")
    else:
        notes.append("Sentinel-2 L2A after Jan 2022 in integer form, but the values are not in the offset DN "
                     "range (harmonised or rescaled export): no BOA offset applied.")


def choose_index(scene, index="auto"):
    index = (index or "auto").lower()
    if index == "auto":
        if scene.kind == "sar":
            return "sar"
        if scene.rendered_sar and not scene.has("green"):
            raise ValueError(_cannot_classify(scene))
        if scene.has("green", "nir", "swir1"):
            return "consensus"
        if scene.has("green", "nir"):
            return "ndwi"
        if scene.has("green", "swir1"):
            return "mndwi"
        raise ValueError(_cannot_classify(scene))
    need = {"ndwi": ("green", "nir"), "mndwi": ("green", "swir1"), "consensus": ("green", "nir", "swir1"),
            "sar": ()}[index]
    if index == "sar" and scene.mixed:
        scene.kind, scene.family = "sar", "s1"     # the user chose the radar files of a mixed selection
    if index == "sar" and scene.kind != "sar":
        raise ValueError("SAR thresholding needs a Sentinel-1 product (VV band or a Sentinel-1 rendered image).")
    if need and not scene.has(*need):
        raise ValueError(f"{index.upper()} needs the {' and '.join(need)} bands; found: {scene.describe()}. "
                         + _cannot_classify(scene))
    return index


def _cannot_classify(scene):
    msg = ("Could not find the bands for an automatic water index. Found: " + scene.describe() + ". ")
    if scene.rendered_sar:
        msg += (f"{scene.rendered_sar} is a rendered Sentinel-1 visualisation: its colours are a display "
                "choice, not backscatter, so water cannot be thresholded reliably. Download the VV band as "
                "linear gamma0/sigma0 or dB (e.g. Copernicus Browser 'VV - decibel gamma0', or Sentinel-1 RTC). ")
    if scene.kind == "rgb":
        msg += ("This is a true-colour (RGB) image: water indices need NIR or SWIR. Use the Raw bands "
                "(B03 + B08 or B11), the 'False color' product, or supervised mode with training polygons. ")
    msg += ("If the bands are in one multiband file without names, set the band numbers "
            "(green, NIR, SWIR1) in the advanced parameters.")
    for n in scene.notes:
        msg += " " + n
    return msg


def compute_index(scene, index, grid=None, notes=None, speckle=2):
    """(index array, grid, water_above, notes)."""
    notes = [] if notes is None else notes
    if index == "sar":
        role = "vv" if "vv" in scene.sources else "vh"
        grid = grid or _ref_grid(scene, [role])
        a = read_role(scene, role, grid, notes)
        finite = a[np.isfinite(a)]
        p99 = float(np.nanpercentile(finite, 99)) if finite.size else 0.0
        dt = scene.dtype.get(role)
        if dt in ("UInt16", "UInt32") and finite.size and np.nanmin(finite) >= 0 and p99 > 5.0:
            # Copernicus Browser 'Raw' SAR in UINT16: linear backscatter x 65535.
            # Read as dB, every pixel looked bright and no water was found.
            lin = np.where(np.isfinite(a), np.maximum(a, 0.5) / 65535.0, np.nan)
            linear = True
            notes.append("SAR stored as unsigned integers (Copernicus Browser UINT16 export): read as linear "
                         "backscatter x 65535.")
        else:
            linear = finite.size and p99 < 5.0 and np.nanmin(finite) >= 0
            lin = a if linear else np.where(np.isfinite(a), 10.0 ** (a / 10.0), np.nan)
        if speckle and speckle > 0:
            from .surface import focal_mean
            m = np.isfinite(lin)
            lin = np.where(m, focal_mean(np.nan_to_num(lin), m, int(speckle)), np.nan)
            notes.append(f"SAR speckle reduced with a {2 * int(speckle) + 1} x {2 * int(speckle) + 1} boxcar mean "
                         "(linear power) before thresholding.")
        a = C.to_db(lin)
        if linear:
            notes.append("SAR values look linear; converted to dB.")
        return a, grid, False, notes
    pair = {"ndwi": ("green", "nir"), "mndwi": ("green", "swir1"), "consensus": ("green", "nir")}[index]
    grid = grid or _ref_grid(scene, pair)
    a = read_role(scene, pair[0], grid, notes)
    b = read_role(scene, pair[1], grid, notes)
    return C.normalized_difference(a, b), grid, True, notes


def water_ndwi_only(idx, t):
    with np.errstate(invalid="ignore"):
        return np.isfinite(idx) & (idx > t)


def plausible_range(iname, scene, sar_band=None):
    """Range in which an automatic threshold is accepted (None = no check).

    NDWI / MNDWI from reflectance: open water separates from land between
    about -0.3 and 0.6 (McFeeters 1996; Xu 2006; Ji et al. 2009). An Otsu
    threshold outside that range means the histogram was split inside the
    land (or water) population. SAR (dB): water VV about -26 to -10 dB,
    VH -32 to -16 dB. Rendered composites are not reflectance: no check.
    """
    if iname in ("ndwi", "mndwi") and scene.kind == "bands":
        return (-0.3, 0.6)
    if iname == "sar":
        return (-26.0, -10.0) if sar_band == "vv" else (-32.0, -16.0)
    return None


def scene_p99(scene, first=None):
    """The largest 99th percentile over the optical bands of a scene.

    The storage scale (x 10000 or x 65535) is a property of the export, not of
    a band: a dark band (blue over dry soil) can sit below 12000 in a x 65535
    export, which read alone would be scaled as x 10000 - 6.5 times too
    bright, and clear land then passes the bright-cloud test."""
    vals = [first] if first is not None else []
    for r in ("blue", "green", "red", "nir", "swir1"):
        if r in scene.sources:
            pth, b = scene.sources[r]
            a = R.sample_band(pth, b)
            if a is not None and a.size:
                vals.append(float(np.percentile(a, 99)))
    return max(vals) if vals else None


def bright_cloud(scene, grid, threshold, notes):
    """Cells whose blue reflectance exceeds `threshold` (approximate)."""
    if not threshold or threshold <= 0 or "blue" not in scene.sources:
        return None
    blue = read_role(scene, "blue", grid, notes)
    fin = blue[np.isfinite(blue)]
    if fin.size == 0:
        return None
    scale = S.reflectance_scale(scene.dtype.get("blue"), scene_p99(scene, float(np.percentile(fin, 99))))
    with np.errstate(invalid="ignore"):
        return np.isfinite(blue) & (blue * scale > threshold)


BLOOM_GROW = True      # grow water into connected dark-SWIR, MNDWI > 0 cells (algal blooms; see dark_swir_water)
BLOOM_SWIR_MAX = 0.04  # SWIR1 reflectance of bloom water (bloom water about 0.03, land about 0.18). Sen1Floods11
#                        pooled CSI 0.7586 with the rule, 0.7587 without (0.05: 0.7578)
SWIR_WATER_MAX = 0.15   # SWIR1 reflectance above which a pixel is not open water (calibrated, see below)
USE_SWIR_GUARD = True
SHADOW_REACH_M = 1500.0   # cloud shadows fall within this distance of their cloud (cloud tops up to ~2 km, sun > 45 deg)
USE_SHADOW_RULE = True
SHADOW_MAX_ETA = 0.65     # the rule applies when the threshold is uncertain (eta below this)


def near_cloud(cloud, grid, reach_m=SHADOW_REACH_M):
    """Cells within `reach_m` of cloud, outside it: where its shadow can fall."""
    if cloud is None or not cloud.any() or not USE_SHADOW_RULE:
        return None
    from . import surface as SF
    cell = grid.cell_x * (R.metres_per_degree(0.0) if R.is_geographic(grid.wkt) else 1.0)
    n = max(1.0, reach_m / max(cell, 1e-9))
    return (SF.proximity_cells(cloud) <= n) & ~cloud


def bright_not_water(scene, grid, notes):
    """Cells too bright in SWIR1 to be water (bool array), or None.

    Open water absorbs SWIR1 (B11): clear water reflects < 0.05 and even
    sediment-laden flood water stays below about 0.12. Thin cloud, cloud
    edges, haze, bright soil and roofs reflect 0.2-0.5 yet can sit just
    below an NDWI threshold of 0 - an edge-based Otsu then follows them and
    maps them as water (Mai Mahiu, 12 May 2024: NDWI threshold -0.20 on cloud
    edges). These cells are left out of the threshold and of the water.
    """
    if not USE_SWIR_GUARD or scene.kind != "bands" or "swir1" not in scene.sources:
        return None
    sw = read_role(scene, "swir1", grid, notes)
    fin = sw[np.isfinite(sw)]
    if fin.size == 0:
        return None
    scale = S.reflectance_scale(scene.dtype.get("swir1"), scene_p99(scene, float(np.percentile(fin, 99))))
    with np.errstate(invalid="ignore"):
        return np.isfinite(sw) & (sw * scale > SWIR_WATER_MAX)


def dark_swir_water(scene, grid, notes, md, water, valid, exclude=None):
    """Cells added to the water by growing it into connected dark-SWIR cells.

    Algal blooms (soda lakes, eutrophic reservoirs) and floating
    scum raise NIR above green, so NDWI calls the water land, while SWIR1 stays
    as dark as water (reflectance < BLOOM_SWIR_MAX; vegetation and soil > 0.1).
    Cells with MNDWI > 0 and that dark SWIR1 join the water only where they
    connect to water already mapped, so dark terrain or cloud shadow away from
    water is not taken in."""
    if not BLOOM_GROW or scene.kind != "bands" or "swir1" not in scene.sources or not water.any():
        return None
    sw = read_role(scene, "swir1", grid, notes)
    fin = sw[np.isfinite(sw)]
    if fin.size == 0:
        return None
    scale = S.reflectance_scale(scene.dtype.get("swir1"), scene_p99(scene, float(np.percentile(fin, 99))))
    with np.errstate(invalid="ignore"):
        cand = valid & (md > 0) & (sw * scale < BLOOM_SWIR_MAX) & ~water
    if exclude is not None:
        cand &= ~exclude
    if not cand.any():
        return None
    grown, _, _ = C.keep_connected(cand | water, water)
    return grown & cand


def cloud_from_masks(scene, grid, notes):
    """Cloud and cloud shadow from a Sentinel-2 Scene Classification (SCL:
    3 shadow, 8-9 cloud, 10 cirrus), an s2cloudless cloud mask (CLM: 1) or
    cloud probability (CLP > 50 %) given with the bands. None if none given."""
    out = None
    for role in S.MASK_ROLES:
        if role not in scene.sources:
            continue
        p, b = scene.sources[role]
        a, g, _ = R.read_band(p, b, bounds=grid.bounds, bounds_wkt=grid.wkt)
        a = R.warp_array(a, g, grid, "near")
        with np.errstate(invalid="ignore"):
            if role == "scl":
                m = np.isin(np.nan_to_num(a, nan=0).astype("int16"), (3, 8, 9, 10))
                what = "Scene Classification (cloud, cirrus and cloud shadow)"
            elif role == "clm":
                m = np.nan_to_num(a, nan=0) == 1
                what = "cloud mask (CLM)"
            else:
                top = 255.0 if np.nanmax(a) > 100 else (100.0 if np.nanmax(a) > 1 else 1.0)
                m = np.nan_to_num(a, nan=0) > 0.5 * top
                what = "cloud probability (CLP > 50 %)"
        notes.append(f"Cloud masked with the {what} in {os.path.basename(p)}: {100 * float(m.mean()):.1f} %.")
        out = m if out is None else (out | m)
    return out


def ndvi(scene, grid, notes):
    if not scene.has("red", "nir"):
        raise ValueError("Flood-trace mode needs red and NIR bands (e.g. B04 and B08) in both images; "
                         f"found: {scene.describe()}.")
    return C.normalized_difference(read_role(scene, "nir", grid, notes), read_role(scene, "red", grid, notes))


def classify_image(paths, overrides=None, index="auto", threshold=None, method="edge",
                   min_water_cells=0, max_hole_cells=0, cloud_threshold=0.25,
                   pre_paths=None, pre_overrides=None, mode="water", cloud_buffer=2, progress=None,
                   crop=None):
    """Classify water (or flood trace) from image files.

    Returns dict: water, valid, grid, permanent (or None), cloud (or None),
    index (array), info (dict with every decision).
    """
    def step(f, m):
        if progress:
            progress(f, m)

    notes = []
    info = {"mode": mode}
    step(0.02, "Identifying bands")
    scene = scene_from_paths(paths, overrides)
    if crop:
        set_crop(scene, *crop)
    info.update({"scene_kind": scene.kind, "sensor": scene.family or "unknown", "date": scene.date,
                 "bands": scene.describe(), "files": [os.path.basename(p) for p in paths]})
    notes.extend(scene.notes)
    decide_offset(scene, notes)

    pre = None
    if pre_paths:
        pre = scene_from_paths(pre_paths, pre_overrides)
        if crop:
            set_crop(pre, *crop)
        info["pre_bands"] = pre.describe()
        info["pre_date"] = pre.date
        notes.extend("pre-event: " + n for n in pre.notes)
        decide_offset(pre, notes)

    if mode == "trace":
        if pre is None:
            raise ValueError("Flood-trace mode compares two dates: give the pre-event image files as well.")
        step(0.1, "NDVI before and after")
        grid = _ref_grid(scene, ["red", "nir"])
        idx = ndvi(scene, grid, notes) - ndvi(pre, grid, notes)
        water_above = False
        iname = "dndvi"
    else:
        iname = choose_index(scene, index)
        step(0.1, f"Computing {iname.upper()}")
        idx, grid, water_above, notes = compute_index(scene, iname, None, notes)
    info["index"] = INDEX_NAMES[iname]
    info["index_key"] = iname
    info["grid"] = f"{grid.cols} x {grid.rows} cells of {grid.cell_x:.6g} x {grid.cell_y:.6g} map units"

    cloud = None
    if scene.kind != "sar":
        cloud = bright_cloud(scene, grid, cloud_threshold, notes)
        given = cloud_from_masks(scene, grid, notes)
        if given is not None:
            cloud = given if cloud is None else (cloud | given)
        if pre is not None and mode == "trace":
            pc = bright_cloud(pre, grid, cloud_threshold, notes)
            if pc is not None:
                cloud = pc if cloud is None else (cloud | pc)
        if cloud is not None:
            if cloud_buffer:
                cloud = C.dilate(cloud, int(cloud_buffer))
            info["cloud_share"] = float(cloud.mean())
            idx = np.where(cloud, np.nan, idx)
        elif scene.kind != "sar":
            notes.append("No blue band: bright cloud was not masked. Check the image for cloud.")

    valid = np.isfinite(idx)
    info["valid_share"] = float(valid.mean())
    if valid.sum() < 100:
        raise ValueError("Fewer than 100 valid pixels in the image (all NoData or cloud?).")
    guard = bright_not_water(scene, grid, notes) if mode == "water" else None
    idx_t = idx
    if guard is not None:
        guard &= valid
        info["swir_bright_share"] = float(guard.sum() / max(1, valid.sum()))
        if guard.any():
            idx_t = np.where(guard, np.nan, idx)

    step(0.35, "Choosing the threshold")
    if threshold is not None:
        t = {"threshold": float(threshold), "eta": None, "method": "user threshold", "tiles_used": 0}
    else:
        try:
            if method == "global":
                vt = np.isfinite(idx_t)
                th, eta = C.otsu(idx_t[vt])
                t = {"threshold": th, "eta": eta, "method": "global Otsu", "tiles_used": 0,
                     "band": C.otsu_band(idx_t[vt])}
            elif method == "edge" and iname != "dndvi":
                key = {"sar": "sar_vv" if "vv" in scene.sources else "sar_vh", "consensus": "ndwi"}.get(iname, iname)
                t = C.edge_threshold(idx_t, water_above, C.PHYSICAL_THRESHOLD[key])
            else:
                t = C.tile_threshold(idx_t, water_above)
        except C.ThresholdError as exc:
            raise ValueError(f"Automatic threshold failed: {exc}. Set a manual threshold "
                             "(e.g. 0 for NDWI/MNDWI) or use supervised mode.")
    info["threshold"] = t
    if t.get("eta") is not None:
        info["confidence"] = C.confidence_label(t["eta"])
        if t["eta"] < 0.65:
            notes.append(f"Low separability (eta = {t['eta']:.2f}; a single Gaussian population gives 0.64): the "
                         "histogram is not clearly two-class. Inspect the mask; consider a manual threshold or a "
                         "smaller area of interest.")
    info["sar_band"] = ("vv" if "vv" in scene.sources else "vh") if iname == "sar" else None
    lim = plausible_range("ndwi" if iname == "consensus" else iname, scene, info["sar_band"])
    if threshold is None and lim and not (lim[0] <= t["threshold"] <= lim[1]):
        raise ValueError(
            f"The automatic {iname.upper()} threshold ({t['threshold']:.3f}) is outside the range where open "
            f"water is normally separated ({lim[0]:g} to {lim[1]:g}). The image probably contains little or "
            "no water at that date (for a flash flood the water may have drained before the overpass - use "
            "flood-trace mode with a pre-event image), or it is dominated by cloud or shadow. If you are "
            "sure, set the threshold manually.")

    water, valid = C.classify(idx, t["threshold"], water_above)
    confident = None
    if iname == "consensus":
        # MNDWI catches turbid / shallow flood water that NDWI misses; only its
        # confident part is added (MNDWI alone over-maps wet soil: area bias 1.5)
        md = C.normalized_difference(read_role(scene, "green", grid, notes), read_role(scene, "swir1", grid, notes))
        if cloud is not None:
            md = np.where(cloud, np.nan, md)
        md_t = np.where(guard, np.nan, md) if guard is not None else md
        if threshold is None:
            tm = (C.edge_threshold(md_t, True, 0.0)["threshold"] if method == "edge"
                  else C.tile_threshold(md_t, True)["threshold"])
        else:
            tm = float(threshold)
        tm = max(tm, CONFIDENT_MNDWI)
        valid = valid & np.isfinite(md)
        with np.errstate(invalid="ignore"):
            confident = valid & (md > tm)
        water = (water & valid) | confident
        bloom = dark_swir_water(scene, grid, notes, md, water, valid,
                                exclude=near_cloud(cloud, grid) if cloud is not None else None)
        if bloom is not None and bloom.any():
            water |= bloom
            confident = confident | bloom
            info["bloom_added_share"] = float(bloom.sum() / max(1, valid.sum()))
            if info["bloom_added_share"] > 0.002:
                notes.append(f"{100 * info['bloom_added_share']:.2f} % of the image was added as water that NDWI "
                             "calls land but MNDWI and a dark SWIR1 show as water, connected to mapped water "
                             "(algal bloom or floating scum).")
        info["mndwi_threshold"] = float(tm)
        info["mndwi_added_share"] = float((confident & ~water_ndwi_only(idx, t["threshold"])).sum() / max(1, valid.sum()))
    shadow = None
    eta = t.get("eta")
    near = near_cloud(cloud, grid) if (mode == "water" and water_above and iname in ("ndwi", "mndwi", "consensus")
                                       and threshold is None and (eta is None or eta < SHADOW_MAX_ETA)) else None
    if near is not None:
        # cloud shadow is dark in every band, like water, and an adaptive threshold below the physical
        # one (0) takes it in. Near cloud only index values above 0 count as water (shadowed land keeps
        # NIR above green: NDWI < 0; shadowed water stays above 0)
        t0 = C.PHYSICAL_THRESHOLD["ndwi" if iname == "consensus" else iname]
        with np.errstate(invalid="ignore"):
            shadow = near & water & ~(idx > max(t0, t["threshold"]))
        if confident is not None:
            shadow &= ~confident
        if shadow.any():
            water = water & ~shadow
            info["shadow_removed_share"] = float(shadow.sum() / max(1, valid.sum()))
            notes.append(f"Cloud shadow: within {SHADOW_REACH_M / 1000:g} km of cloud only "
                         f"{iname.upper() if iname != 'consensus' else 'NDWI'} > {t0:g} counts as water; "
                         f"{100 * info['shadow_removed_share']:.2f} % of the image was dropped there. A Scene "
                         "Classification (SCL) or cloud mask file with the bands masks shadow directly.")
    if guard is not None:
        if guard.any():
            notes.append(f"{100 * info['swir_bright_share']:.0f} % of the image is brighter in SWIR1 than open "
                         f"water ever is (B11 reflectance > {SWIR_WATER_MAX:g}: dry soil, bare ground, roofs, haze "
                         "or thin cloud). It was left out of the threshold and cannot be mapped as water.")
        water = water & ~guard
        if confident is not None:
            confident = confident & ~guard
    raw_share = float(water.sum() / max(1, valid.sum()))
    if mode == "water" and threshold is None and raw_share < 0.0005:
        raise ValueError(
            f"No water was found: {100 * raw_share:.3f} % of the valid image is below the {iname.upper()} water "
            "threshold. The image probably shows no flood water at that date (for a flash flood the water may "
            "have drained before the overpass - use flood-trace mode with a pre-event image). If you expect water, "
            "check the bands or set a threshold manually.")
    info["water_share_raw"] = raw_share

    permanent = None
    if pre is not None and mode == "water":
        step(0.55, "Pre-event water (permanent water)")
        try:
            try:
                pname = choose_index(pre, iname if iname != "sar" else "auto")
            except ValueError:
                # the pre-event image only has to show where water already was: any
                # water index will do (a Browser 'False color' export has no SWIR1)
                pname = choose_index(pre, "auto")
                notes.append(f"pre-event: {pname.upper()} used for permanent water (the bands for "
                             f"{iname.upper()} are not in the pre-event files).")
            pidx, pgrid, pabove, _ = compute_index(pre, pname, None, notes)
            pv = np.isfinite(pidx)
            if threshold is not None:
                pt = {"threshold": float(threshold)}
            elif method == "edge":
                pk = pname if pname != "sar" else ("sar_vv" if "vv" in pre.sources else "sar_vh")
                pt = C.edge_threshold(pidx, pabove, C.PHYSICAL_THRESHOLD[pk])
            else:
                pt = C.tile_threshold(pidx, pabove)
            pw, pv = C.classify(pidx, pt["threshold"], pabove)
            permanent, _ = R.mask_to_grid(pw, pv, pgrid, grid, 0.5)
            if "false_color" in str(pre.kind) or "composite" in str(pre.kind):
                notes.append("Pre-event image is a rendered colour composite (8-bit, stretched): permanent "
                             "water was taken from it, but the Raw bands (B03, B08, B11) of the same date "
                             "give a cleaner mask, especially at shallow lake and river margins.")
            info["permanent_threshold"] = pt["threshold"]
            info["permanent_share"] = float(permanent.sum() / max(1, valid.sum()))
        except ValueError as exc:
            notes.append(f"Pre-event image not used: {exc}")
            info["pre_bands"] = "not used (the water-index bands were not found)"
            permanent = None

    step(0.7, "Cleaning the mask")
    cleaned, cstats = C.clean_mask(water, valid, min_water_cells, max_hole_cells)
    info["cleanup"] = cstats
    info["cleanup"].update({"min_water_cells": int(min_water_cells), "max_hole_cells": int(max_hole_cells)})
    info["water_share"] = float(cleaned.sum() / max(1, valid.sum()))
    if info["water_share"] < 0.001:
        notes.append("Less than 0.1 % of the valid image is classified as water. If a flood is expected, the "
                     "image may postdate it (water already drained - consider flood-trace mode with a "
                     "pre-event image) or the threshold is too strict.")
    if info["water_share"] > 0.6:
        notes.append("More than 60 % of the image is classified as water: check the threshold and the bands.")
    # threshold uncertainty: the extents at both ends of the near-optimal band
    incl = excl = None
    band = t.get("band")
    if threshold is None and band and band[1] > band[0]:
        step(0.85, "Threshold uncertainty band")
        lo_t, hi_t = (band[0], band[1]) if water_above else (band[1], band[0])
        w1, _ = C.classify(idx, lo_t, water_above)
        w2, _ = C.classify(idx, hi_t, water_above)
        if confident is not None:
            w1, w2 = (w1 & valid) | confident, (w2 & valid) | confident
        if guard is not None:
            w1, w2 = w1 & ~guard, w2 & ~guard
        if shadow is not None:
            w1, w2 = w1 & ~shadow, w2 & ~shadow
        incl, _ = C.clean_mask(w1, valid, min_water_cells, max_hole_cells)
        excl, _ = C.clean_mask(w2, valid, min_water_cells, max_hole_cells)
        info["threshold_band"] = [float(band[0]), float(band[1])]
        info["water_share_band"] = [float(excl.sum() / max(1, valid.sum())), float(incl.sum() / max(1, valid.sum()))]

    # flood trace: bare soil / fresh sediment after the event (erosion- or
    # deposition-dominated) versus vegetation damaged but still present
    bare = None
    if mode == "trace" and scene.has("swir1", "red", "nir", "blue"):
        sw = read_role(scene, "swir1", grid, notes)
        rd = read_role(scene, "red", grid, notes)
        nr = read_role(scene, "nir", grid, notes)
        bl = read_role(scene, "blue", grid, notes)
        bsi = C.normalized_difference(sw + rd, nr + bl)   # Rikimaru et al. 2002
        with np.errstate(invalid="ignore"):
            bare = cleaned & np.isfinite(bsi) & (bsi > 0.0)
        info["trace_bare_share"] = float(bare.sum() / max(1, cleaned.sum()))
    info["notes"] = notes
    step(1.0, "")
    return {"water": cleaned, "water_raw": water, "valid": valid, "grid": grid, "permanent": permanent,
            "cloud": cloud, "index": idx, "info": info, "scene": scene,
            "water_incl": incl, "water_excl": excl, "bare": bare}


def backdrop(scene, grid):
    """A display backdrop on `grid` (normally coarse): (rgb float 0-1, label) or None.

    True colour when red, green and blue are present, else false colour
    (NIR, red, green), else grey SAR backscatter. Each channel is stretched
    between its 2nd and 98th percentile. Read with overview-aware warping, so
    it is cheap even for large scenes."""
    if scene is None:
        return None
    for roles, label in ((("red", "green", "blue"), "true colour"), (("nir", "red", "green"), "false colour"),
                         (("vv",), "SAR VV"), (("vh",), "SAR VH")):
        if not all(r in scene.sources for r in roles):
            continue
        chans = []
        for r in roles:
            pth, b = scene.sources[r]
            a = R.warp_file(pth, b, grid)
            if a is None:
                break
            if label.startswith("SAR"):
                with np.errstate(invalid="ignore", divide="ignore"):
                    lin = np.nanpercentile(a, 99) < 5.0 if np.isfinite(a).any() else False
                    a = 10.0 * np.log10(np.where(a > 0, a, np.nan)) if lin else a
            chans.append(a)
        if len(chans) != len(roles):
            continue
        out = []
        for a in chans:
            fin = a[np.isfinite(a)]
            if fin.size < 16:
                break
            lo, hi = np.percentile(fin, [2, 98])
            out.append(np.clip((a - lo) / max(hi - lo, 1e-9), 0, 1))
        if len(out) != len(chans):
            continue
        rgb = np.stack(out * 3 if len(out) == 1 else out, axis=-1)
        valid = np.all(np.isfinite(np.stack(chans, -1)), axis=-1)
        rgb[~valid] = np.nan
        return rgb.astype("float32"), label + (f", {scene.date}" if scene.date else "")
    return None


MASK_COLORS = {0: (235, 228, 210, 255), 1: (30, 110, 200, 255), 2: (120, 80, 160, 255), 255: (0, 0, 0, 0)}


def mask_raster_values(water, valid, permanent=None):
    """uint8: 1 flood water, 2 permanent water, 0 dry, 255 NoData."""
    out = np.full(water.shape, 255, dtype="uint8")
    out[valid] = 0
    out[water & valid] = 1
    if permanent is not None:
        out[permanent & valid] = 2
    return out
