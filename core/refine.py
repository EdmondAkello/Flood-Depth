# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Refined (smoothed) depth on a finer grid. No QGIS imports.

The analysis grid follows the DEM and the image (10-30 m), so the depth map
is blocky at the flood edge and in shallow water. Here the water surface -
a smooth field by construction - is interpolated bilinearly to a grid
`factor` times finer, the DEM is read on that grid (bilinear, or its own
detail where it is finer than the analysis cell), and depth = surface - DEM.
The flood outline is the 0.5 contour of the bilinearly interpolated mask, so
the staircase edge becomes a smooth one. Nothing new is invented: the depth
at each fine cell is still the modelled water surface minus the ground.
"""

import numpy as np

from . import raster as R
from . import surface as SF

FACTORS = (1, 2, 3, 4)


def fine_grid(grid, factor):
    f = int(factor)
    gt = grid.gt
    return R.Grid(grid.cols * f, grid.rows * f, (gt[0], gt[1] / f, 0.0, gt[3], 0.0, gt[5] / f), grid.wkt)


def safe_factor(grid, factor, max_cells=None):
    """The largest factor <= `factor` whose fine grid stays within the cell limit."""
    limit = (max_cells or R.MAX_CELLS) / 2
    f = int(factor)
    while f > 1 and grid.cols * grid.rows * f * f > limit:
        f -= 1
    return f


def halo(values, known, cells=2):
    """`values` extended `cells` cells beyond `known` (mean of the known
    neighbours), so bilinear interpolation at the flood edge has a value on
    both sides of the 0.5 contour."""
    v = np.where(known, values, np.nan).astype("float32")
    k = known & np.isfinite(v)
    for _ in range(int(cells)):
        m = SF.focal_mean(v, k, 1)
        add = ~k & np.isfinite(m)
        v = np.where(add, m, v)
        k = k | add
    return v


def refine_depth(surface, dem_path, grid, flood, factor=2, zero_nodata_auto=True):
    """(depth on the fine grid with NaN outside the flood, fine Grid, factor used).

    surface: water-surface elevation on `grid` (NaN outside the flood);
    dem_path: the DEM (any file GDAL opens, e.g. the tile mosaic);
    flood: bool flood extent on `grid`."""
    f = safe_factor(grid, factor)
    if f <= 1:
        return None, grid, 1
    fg = fine_grid(grid, f)
    flood = np.asarray(flood, bool)
    s = halo(surface, flood & np.isfinite(surface), 2)
    s_f = R.warp_array(s, grid, fg, "bilinear")
    m_f = R.warp_array(flood.astype("float32"), grid, fg, "bilinear")
    dem_f, _ = R.read_on_grid(dem_path, fg, 1, "bilinear", zero_nodata_auto=zero_nodata_auto)
    with np.errstate(invalid="ignore"):
        inside = (m_f >= 0.5) & np.isfinite(s_f) & np.isfinite(dem_f)
        d = np.where(inside, np.maximum(s_f - dem_f, 0.0), np.nan).astype("float32")
    return d, fg, f
