# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""The guide's "Rasters and polygons for other work" recipes, run with QGIS
Processing on a Nyando case, to check that each recipe works as written.
Not shipped.

    docker run --rm -v <cases>:/cases qgis/qgis:3.44.15-trixie python3 /cases/derive.py
    (or: FD_CASES=<cases> python tools/guide/derive.py in an OSGeo4W shell)
"""

import os

from qgis.core import QgsApplication, QgsVectorLayer

CASES = os.environ.get("FD_CASES", "/cases")
C = os.path.join(CASES, "nyando_fabdem")
DER = os.path.join(CASES, "derived")


def main():
    app = QgsApplication([], False)
    app.initQgis()
    from processing.core.Processing import Processing
    Processing.initialize()
    import processing
    os.makedirs(DER, exist_ok=True)
    r1 = processing.run("native:reclassifybytable", {
        "INPUT_RASTER": f"{C}/depth.tif", "RASTER_BAND": 1, "TABLE": [0, 0.5, 1, 0.5, 1, 2, 1, 2, 3, 2, 1000, 4],
        "RANGE_BOUNDARIES": 1, "NO_DATA": 0, "DATA_TYPE": 0, "OUTPUT": f"{DER}/depth_classes.tif"})
    r2 = processing.run("gdal:polygonize", {"INPUT": r1["OUTPUT"], "BAND": 1, "FIELD": "class",
                                            "OUTPUT": f"{DER}/depth_classes_raw.gpkg"})
    r3 = processing.run("native:dissolve", {"INPUT": r2["OUTPUT"], "FIELD": ["class"],
                                            "OUTPUT": f"{DER}/depth_classes.gpkg"})
    for f in QgsVectorLayer(r3["OUTPUT"], "c", "ogr").getFeatures():
        print("class", f["class"], round(f.geometry().area() / 1e6, 2), "km2")
    r4 = processing.run("native:zonalstatisticsfb", {
        "INPUT": f"{C}/flood_extent.gpkg|layername=flood_extent", "INPUT_RASTER": f"{C}/depth.tif", "RASTER_BAND": 1,
        "COLUMN_PREFIX": "d_", "STATISTICS": [2, 5, 6], "OUTPUT": f"{DER}/extent_with_depth.gpkg"})
    z = QgsVectorLayer(r4["OUTPUT"], "z", "ogr")
    rows = sorted(((f["area_m2"], f["d_mean"], f["d_max"]) for f in z.getFeatures()), reverse=True)[:5]
    for r in rows:
        print("polygon", round(r[0] / 1e6, 2), "km2 mean", round(r[1] or 0, 2), "max", round(r[2] or 0, 2))
    r5 = processing.run("gdal:contour", {"INPUT": f"{C}/wse.tif", "BAND": 1, "INTERVAL": 0.5, "FIELD_NAME": "level",
                                         "OUTPUT": f"{DER}/wse_contours.gpkg"})
    print("contours", QgsVectorLayer(r5["OUTPUT"], "w", "ogr").featureCount())
    r6 = processing.run("native:savefeatures", {"INPUT": f"{C}/flood_extent.gpkg|layername=flood_extent",
                                                "OUTPUT": f"{DER}/flood_extent.kml"})
    print("kml", os.path.getsize(r6["OUTPUT"]), "bytes")
    r7 = processing.run("native:rastercalc", {"LAYERS": [f"{C}/depth.tif"], "EXPRESSION": '"depth@1" >= 0.5',
                                              "OUTPUT": f"{DER}/deeper_than_0_5m.tif"})
    print("raster calculator", os.path.exists(r7["OUTPUT"]))
    app.exitQgis()


if __name__ == "__main__":
    main()
