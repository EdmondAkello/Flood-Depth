# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Leave-one-event-out check of the Sentinel-2 settings tuned on Sen1Floods11 (not shipped).

Two settings of the automatic Sentinel-2 classifier were chosen on the
pooled 446 chips: the SWIR1 reflectance above which a pixel is not open
water (imagery.SWIR_WATER_MAX) and the threshold-certainty below which the
cloud-shadow rule applies (imagery.SHADOW_MAX_ETA). Choosing them on the
same chips they are scored on flatters the score. Here each of the 11
events is held out in turn: the setting with the best pooled CSI on the
other 10 events is picked, then scored on the held-out event. The held-out
confusion counts are pooled over the 11 events.

    python -m flooddepth.benchmarks.sen1floods11_holdout <chip_dir> [out.json]
"""

import glob
import itertools
import json
import os
import sys
from collections import defaultdict

import numpy as np

from ..core import imagery as IMG, raster as R, stats as ST
from .sen1floods11 import _scores

GUARDS = (0.10, 0.12, 0.15, 0.20, 0.25, 1e9)        # 1e9: no SWIR guard
SHADOW_ETA = (0.0, 0.65, 1.01)                       # never / when the threshold is uncertain / always
SHIPPED = (0.15, 0.65)


def label(g, e):
    return f"guard {'off' if g > 1 else f'{g:.2f}'}, shadow {'never' if e == 0 else 'always' if e > 1 else f'eta<{e:g}'}"


def counts(chip_dir):
    """{setting: {event: [tp, fp, fn, tn]}} for the automatic S2 configuration."""
    labels = sorted(glob.glob(os.path.join(chip_dir, "*_LabelHand.tif")))
    chips = []
    for lp in labels:
        stem = os.path.basename(lp).replace("_LabelHand.tif", "")
        lab, _, _ = R.read_band(lp)
        chips.append((stem, stem.split("_")[0], os.path.join(chip_dir, f"{stem}_S2Hand.tif"), lab))
    out = {}
    g0, e0 = IMG.SWIR_WATER_MAX, IMG.SHADOW_MAX_ETA
    try:
        for g, e in itertools.product(GUARDS, SHADOW_ETA):
            IMG.SWIR_WATER_MAX, IMG.SHADOW_MAX_ETA = g, e
            ev = defaultdict(lambda: np.zeros(4, dtype="int64"))
            for stem, event, ip, lab in chips:
                vl = np.isfinite(lab) & (lab >= 0)
                try:
                    res = IMG.classify_image([ip], {}, "auto", None, "edge", 10, 0, 0.25)
                    w, v = res["water"], res["valid"] & vl
                except ValueError:
                    w, v = np.zeros(lab.shape, bool), vl          # refusal = no water mapped
                s = ST.extent_agreement(w, lab == 1, v)
                ev[event] += [s["tp"], s["fp"], s["fn"], s["tn"]]
            out[(g, e)] = {k: v.tolist() for k, v in ev.items()}
            print(f"{label(g, e):34s} pooled CSI {_scores(sum(np.array(x) for x in ev.values()))['csi']:.3f}",
                  flush=True)
    finally:
        IMG.SWIR_WATER_MAX, IMG.SHADOW_MAX_ETA = g0, e0
    return out


def hold_out(c):
    events = sorted(next(iter(c.values())))
    pooled = {k: _scores(sum(np.array(v[e]) for e in events)) for k, v in c.items()}
    best_in = max(pooled, key=lambda k: pooled[k]["csi"])
    held, rows = np.zeros(4, dtype="int64"), []
    for e in events:
        rest = {k: _scores(sum(np.array(v[x]) for x in events if x != e)) for k, v in c.items()}
        pick = max(rest, key=lambda k: rest[k]["csi"])
        held += c[pick][e]
        rows.append({"event": e, "picked": label(*pick), "held_out_csi": _scores(c[pick][e])["csi"],
                     "shipped_csi": _scores(c[SHIPPED][e])["csi"], "best_possible_csi":
                     max(_scores(v[e])["csi"] for v in c.values())})
    return {"in_sample": {"best": label(*best_in), "best_scores": pooled[best_in],
                          "shipped": label(*SHIPPED), "shipped_scores": pooled[SHIPPED]},
            "leave_one_event_out": {"pooled": _scores(held), "by_event": rows},
            "all_settings": {label(*k): v for k, v in pooled.items()}}


if __name__ == "__main__":
    res = hold_out(counts(sys.argv[1]))
    print(json.dumps({k: res[k] for k in ("in_sample", "leave_one_event_out")}, indent=1))
    if len(sys.argv) > 2:
        with open(sys.argv[2], "w") as f:
            json.dump(res, f, indent=1)
