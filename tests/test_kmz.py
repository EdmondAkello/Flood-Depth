# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""KMZ export: depth classes, flood edge, places, depth image.

    python -m flooddepth.tests.test_kmz
"""

import os
import re
import tempfile
import zipfile
import xml.dom.minidom

import numpy as np

from .common import check, finish
from ..core import kmz as K
from ..core import raster as R
from . import synth as S
from .test_exposure import _write, cx, cy


def main():
    tmp = tempfile.mkdtemp()
    g, p = _write(tmp)

    print("\n1. Colours")
    c = K.class_colors((0.5, 1, 2))
    check("one colour per class, light to dark", len(c) == 4 and sum(c[0]) > sum(c[-1]))
    check("KML colour is aabbggrr", K._abgr((255, 0, 16), 128) == "8010" + "00ff")

    print("\n2. KMZ from a run's depth raster")
    from osgeo import osr
    ll = osr.SpatialReference()
    ll.ImportFromEPSG(4326)
    ll.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    t = osr.CoordinateTransformation(R.srs_from_wkt(S.utm_wkt()), ll)
    pts = []
    for col in (4, 8):
        lon, lat, _ = t.TransformPoint(cx(col), cy(5))
        pts.append(f"POINT({lon} {lat})")
    res = K.write_kmz(os.path.join(tmp, "flood"), p["depth"],
                      places={"wkts": pts + [None], "crs": ll.ExportToWkt(), "names": ["Clinic", "School <b>", "x"]})
    check("written with the .kmz extension", res["path"].endswith("flood.kmz") and os.path.exists(res["path"]))
    z = zipfile.ZipFile(res["path"])
    names = z.namelist()
    check("doc.kml first, depth image inside", names[0] == "doc.kml" and "files/depth.png" in names)
    kml = z.read("doc.kml").decode("utf-8")
    try:
        xml.dom.minidom.parseString(kml)
        ok = True
    except Exception as exc:     # noqa: BLE001 - report any parser error
        ok = False
        print(exc)
    check("doc.kml is well-formed XML", ok)
    want = ("0-0.5 m", "0.5-1 m", "1-2 m", "&gt; 2 m")
    check("four depth classes as placemarks", all(f"<name>{lab}</name>" in kml for lab in want), str(res["classes"]))
    check("flood edge drawn", res["edge_lines"] >= 1 and "<name>Flood edge</name>" in kml)
    check("two places, names escaped", res["places"] == 2 and "School &lt;b&gt;" in kml)
    check("wet place shows depth and P10-P90", "2.70 m" in kml and "1.35 - 3.70 m" in kml)
    check("dry place marked dry", "place_dry" in kml and ">dry<" in kml)
    m = re.search(r"<west>([-\d.]+)</west>", kml)
    lon0, _, _ = t.TransformPoint(500000.0, 9960000.0)
    check("ground overlay placed at the grid", m is not None and abs(float(m.group(1)) - lon0) < 1e-4)
    check("depth image hidden by default", "<GroundOverlay><name>Depth image</name><visibility>0" in kml)
    coords = re.findall(r"<coordinates>([^<]+)</coordinates>", kml)
    lons = [float(x.split(",")[0]) for c_ in coords for x in c_.split()]
    check("coordinates in lon / lat", all(30 < v < 45 for v in lons))

    print("\n3. Without uncertainty or places")
    for f in ("depth_p10.tif", "depth_p90.tif", "flood_probability.tif"):
        os.remove(os.path.join(tmp, f))
    res = K.write_kmz(os.path.join(tmp, "b.kmz"), p["depth"], breaks=(1.0,), image=False)
    kml = zipfile.ZipFile(res["path"]).read("doc.kml").decode("utf-8")
    check("two classes, no image", res["classes"] == {"0-1 m": 1, "> 1 m": 1} and "GroundOverlay" not in kml,
          str(res["classes"]))
    d = np.full((10, 10), np.nan)
    R.write_raster(os.path.join(tmp, "dry.tif"), d, g)
    res = K.write_kmz(os.path.join(tmp, "c.kmz"), os.path.join(tmp, "dry.tif"))
    check("a dry run still writes a valid (empty) KMZ", res["classes"] == {} or sum(res["classes"].values()) == 0)
    finish("test_kmz")


if __name__ == "__main__":
    main()
