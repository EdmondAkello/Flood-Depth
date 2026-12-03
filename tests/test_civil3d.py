# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Civil 3D exports: adaptive TIN, LandXML surfaces and feature lines, DXF.

    python -m flooddepth.tests.test_civil3d
"""

import os
import tempfile
import xml.dom.minidom

import numpy as np

from .common import check, finish
from ..core import civil3d as C3
from ..core import lake as LK
from ..core import raster as R
from . import synth as S
from .test_lake import two_bowls, grid_for, poly


def main():
    print("\n1. TIN")
    z = two_bowls()
    g = grid_for(z)
    pts, faces = C3.tin(z, g, tolerance=0.05)
    check("TIN within the grid, fewer vertices than cells", 0 < len(pts) < z.size and len(faces) > 0)
    cc = np.floor((pts[:, 0] - g.gt[0]) / g.gt[1]).astype(int)
    rr = np.floor((pts[:, 1] - g.gt[3]) / g.gt[5]).astype(int)
    check("vertices are grid nodes at their own level", np.allclose(pts[:, 2], z[rr, cc]))
    p2, f2 = C3.tin(np.full((20, 20), 7.0), grid_for(np.zeros((20, 20))), tolerance=0.01)
    check("a flat level needs far fewer triangles than the full grid (722)", 0 < len(f2) < 300, str(len(f2)))
    p3, f3 = C3.tin(z, g, 0.05, mask=np.zeros(z.shape, bool))
    check("an empty mask gives an empty TIN", len(p3) == 0 and len(f3) == 0)

    print("\n2. LandXML")
    txt = C3.landxml_text([("Ground", pts, faces, "test")], [("Edge", [(0, 0, 1), (10, 0, 1), (10, 10, 2)], "EDGE")],
                          epsg=32737)
    doc = xml.dom.minidom.parseString(txt)
    s = doc.getElementsByTagName("Surface")[0]
    check("one TIN surface, ids from 1", s.getAttribute("name") == "Ground"
          and doc.getElementsByTagName("P")[0].getAttribute("id") == "1"
          and len(doc.getElementsByTagName("F")) == len(faces))
    p0 = doc.getElementsByTagName("P")[0].firstChild.data.split()
    check("points written northing first", abs(float(p0[0]) - pts[0, 1]) < 1e-3 and abs(float(p0[1]) - pts[0, 0]) < 1e-3)
    check("feature line: two 3D segments and the Civil 3D FeatureLine code",
          len(doc.getElementsByTagName("Line")) == 2 and 'code="FeatureLine"' in txt)
    check("EPSG written", 'epsgCode="32737"' in txt)
    try:
        C3.landxml_text([("A", pts, faces, ""), ("A", pts, faces, "")], [])
        check("duplicate surface names refused", False)
    except ValueError:
        check("duplicate surface names refused", True)

    print("\n3. Lake run to LandXML and DXF")
    tmp = tempfile.mkdtemp()
    dem = os.path.join(tmp, "dem.tif")
    R.write_raster(dem, z.astype("float32"), g)
    LK.run_lake(LK.LakeOptions(dem, [poly(14, 14, 16, 16)], S.utm_wkt(), tmp, levels=[1.0, 3.0], max_level=4.0,
                               target_wkts=[poly(44, 14, 46, 16)], target_crs=S.utm_wkt()))
    res = C3.export_lake(tmp, tolerance=0.05, ground_pad_m=30)
    check("lake: ground and level surfaces, shores at both levels",
          set(res["surfaces"]) == {"FD Ground", "FD Level 3"} and res["feature_lines"] >= 2, str(res))
    xml.dom.minidom.parse(res["landxml"])
    check("lake LandXML parses", True)
    from osgeo import ogr
    ogr.UseExceptions()
    ds = ogr.Open(res["dxf"])
    lyr = ds.GetLayer(0)
    layers = {f.GetField("Layer") for f in lyr}
    check("DXF opens in GDAL with shore, TIN layers", {"FD-SHORE-1", "FD-SHORE-3", "FD-TIN-GROUND"} <= layers,
          str(sorted(layers)))
    lyr.ResetReading()
    zs = [f.GetGeometryRef().GetZ(0) for f in lyr if f.GetField("Layer") == "FD-SHORE-3"]
    check("shore polylines are 3D at their level", zs and all(abs(v - 3.0) < 1e-6 for v in zs))
    ds = None
    finish("test_civil3d")


if __name__ == "__main__":
    main()
