# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""The ensemble members of a run, kept on disk so that totals (buildings, road length, area) can be
computed per member and their spread reported as real percentiles. No QGIS imports.

ensemble_members.npz holds, for each member, where it flooded (bits) and its depth (centimetres,
0 where dry), on the ensemble window of the analysis grid (rows r0.., columns c0.., coarsened by f).
"""

import os

import numpy as np

NAME = "ensemble_members.npz"


def save(path, wet, depth, r0, c0, f, full_shape, seed):
    """wet, depth: lists of 2-D arrays (one per member) on the (coarsened) window."""
    shape = wet[0].shape
    bits = np.stack([np.packbits(w.ravel().astype(bool)) for w in wet])
    cm = np.stack([np.clip(np.round(np.nan_to_num(d) * 100.0), 0, 65535).astype("uint16") for d in depth])
    np.savez_compressed(path, wet=bits, depth_cm=cm, shape=np.array(shape), r0=r0, c0=c0, f=f,
                        full_shape=np.array(full_shape), seed=seed)
    return path


class Members:
    """Read a members file and sample it at cells of the analysis grid."""

    def __init__(self, path):
        z = np.load(path)
        self.shape = tuple(int(v) for v in z["shape"])
        self.r0, self.c0, self.f = int(z["r0"]), int(z["c0"]), int(z["f"])
        self.seed = int(z["seed"])
        n = self.shape[0] * self.shape[1]
        self._wet = z["wet"]
        self._depth = z["depth_cm"]
        self.count = self._wet.shape[0]
        self._n = n

    def at(self, rr, cc):
        """rr, cc: run-grid row / column arrays. Returns (wet [M, K] bool, depth [M, K] float m);
        cells outside the window are dry."""
        rr = np.asarray(rr, dtype="int64")
        cc = np.asarray(cc, dtype="int64")
        wr = (rr - self.r0) // self.f
        wc = (cc - self.c0) // self.f
        ok = (rr >= self.r0) & (cc >= self.c0) & (wr < self.shape[0]) & (wc < self.shape[1])
        idx = np.where(ok, wr * self.shape[1] + wc, 0)
        wet = np.zeros((self.count, rr.size), dtype=bool)
        dep = np.zeros((self.count, rr.size), dtype="float32")
        for m in range(self.count):
            w = np.unpackbits(self._wet[m], count=self._n).astype(bool)
            wet[m] = w[idx] & ok
            dep[m] = np.where(wet[m], self._depth[m].ravel()[idx] / 100.0, 0.0)
        return wet, dep


def find(depth_path):
    """The members file next to a run's depth raster, or None."""
    p = os.path.join(os.path.dirname(os.path.abspath(depth_path)), NAME)
    return p if os.path.exists(p) else None
