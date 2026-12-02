# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""A4 map layouts of the guide cases (QGIS print layouts exported to PNG). Not shipped.

    docker run --rm -v <cases>:/cases -v <out>:/out qgis/qgis:3.44.15-trixie python3 /cases/layouts.py

Expects in FD_CASES (default /cases): nyando_fabdem/ and maimahiu/ (from cases.py), derived/ (from derive.py),
nyando_rgb.vrt and maimahiu_rgb.vrt (true-colour VRTs of the Sentinel-2 bands) and mm_gis/Main Reach.shp.
"""

import os

from qgis.core import (Qgis, QgsApplication, QgsCategorizedSymbolRenderer, QgsColorRampShader, QgsContrastEnhancement,
                       QgsFillSymbol, QgsLayoutExporter, QgsLayoutItemLabel, QgsLayoutItemLegend, QgsLayoutItemMap,
                       QgsLayoutItemPicture, QgsLayoutItemScaleBar, QgsLayoutPoint, QgsLayoutSize, QgsLineSymbol,
                       QgsMultiBandColorRenderer, QgsPalettedRasterRenderer, QgsPrintLayout, QgsProject, QgsRasterLayer,
                       QgsRasterShader, QgsRectangle, QgsRendererCategory, QgsSingleBandPseudoColorRenderer,
                       QgsUnitTypes, QgsVectorLayer)
from qgis.PyQt.QtGui import QColor, QFont

C = os.environ.get("FD_CASES", "/cases")
OUT = os.environ.get("FD_OUT", "/out")
MM = QgsUnitTypes.LayoutMillimeters


def rgb_layer(path, name, stretch):
    lyr = QgsRasterLayer(path, name)
    r = QgsMultiBandColorRenderer(lyr.dataProvider(), 1, 2, 3)
    for band, setter in ((1, r.setRedContrastEnhancement), (2, r.setGreenContrastEnhancement),
                         (3, r.setBlueContrastEnhancement)):
        ce = QgsContrastEnhancement(lyr.dataProvider().dataType(band))
        ce.setContrastEnhancementAlgorithm(QgsContrastEnhancement.ContrastEnhancementAlgorithm.StretchToMinimumMaximum)
        ce.setMinimumValue(stretch[0])
        ce.setMaximumValue(stretch[1])
        setter(ce)
    lyr.setRenderer(r)
    lyr.setOpacity(0.85)
    return lyr


def depth_layer(path, name, vmax=3.0):
    lyr = QgsRasterLayer(path, name)
    stops = [(0, "#c6dbef", "0"), (0.5, "#6baed6", "0.5"), (1, "#3182bd", "1"), (2, "#08519c", "2"),
             (vmax, "#08306b", f"{vmax:g}+")]
    sh = QgsColorRampShader(0, vmax)
    sh.setColorRampType(Qgis.ShaderInterpolationMethod.Linear)
    sh.setColorRampItemList([QgsColorRampShader.ColorRampItem(v, QColor(c), lab) for v, c, lab in stops])
    rs = QgsRasterShader()
    rs.setRasterShaderFunction(sh)
    lyr.setRenderer(QgsSingleBandPseudoColorRenderer(lyr.dataProvider(), 1, rs))
    return lyr


def outline_layer(uri, name, color, width=0.35, fill=None):
    lyr = QgsVectorLayer(uri, name, "ogr")
    if lyr.geometryType() == Qgis.GeometryType.Line:
        lyr.renderer().setSymbol(QgsLineSymbol.createSimple({"color": color, "width": str(width)}))
    else:
        lyr.renderer().setSymbol(QgsFillSymbol.createSimple({"color": fill or "0,0,0,0", "outline_color": color,
                                                             "outline_width": str(width)}))
    return lyr


def classes_layer(uri, name, field, cats):
    lyr = QgsVectorLayer(uri, name, "ogr")
    lyr.setRenderer(QgsCategorizedSymbolRenderer(field, [QgsRendererCategory(
        v, QgsFillSymbol.createSimple({"color": c, "outline_style": "no"}), lab) for v, c, lab in cats]))
    return lyr


def evidence_layer(path, name, labels):
    lyr = QgsRasterLayer(path, name)
    classes = [QgsPalettedRasterRenderer.Class(v, QColor(c), lab) for v, c, lab in labels]
    lyr.setRenderer(QgsPalettedRasterRenderer(lyr.dataProvider(), 1, classes))
    return lyr


def _label(lay, text, size, color, y, h, bold=False):
    t = QgsLayoutItemLabel(lay)
    t.setText(text)
    f = QFont("DejaVu Sans", size)
    f.setBold(bold)
    t.setFont(f)
    t.setFontColor(QColor(color))
    t.attemptMove(QgsLayoutPoint(8, y, MM))
    t.attemptResize(QgsLayoutSize(280, h, MM))
    lay.addLayoutItem(t)


def layout(prj, fname, title, subtitle, layers, legend_layers, extent, crs_path, seg_km=1.0):
    from qgis.core import QgsMapLayerLegendUtils
    prj.clear()
    for lyr in reversed(layers):
        prj.addMapLayer(lyr)
    lay = QgsPrintLayout(prj)
    lay.initializeDefaults()
    lay.setName(fname)
    pg = lay.pageCollection().page(0)
    pg.setPageSize("A4", pg.Orientation.Landscape)
    m = QgsLayoutItemMap(lay)
    m.attemptMove(QgsLayoutPoint(8, 22, MM))
    m.attemptResize(QgsLayoutSize(205, 180, MM))
    m.setLayers(layers)
    m.setCrs(QgsRasterLayer(crs_path, "c").crs())
    prj.setCrs(m.crs())
    m.setExtent(extent)
    m.setFrameEnabled(True)
    lay.addLayoutItem(m)
    _label(lay, title, 17, "#2b2766", 6, 9, bold=True)
    _label(lay, subtitle, 9, "#5d6377", 14.5, 6)
    lg = QgsLayoutItemLegend(lay)
    lg.setTitle("Legend")
    lg.setLinkedMap(m)
    lg.setAutoUpdateModel(False)
    root = lg.model().rootGroup()
    root.clear()
    for lyr in legend_layers:
        node = root.addLayer(lyr)
        if isinstance(lyr, QgsRasterLayer) and not isinstance(lyr.renderer(), QgsMultiBandColorRenderer):
            n = len(lg.model().layerLegendNodes(node))
            if n > 1:
                QgsMapLayerLegendUtils.setLegendNodeOrder(node, list(range(1, n)))
                lg.model().refreshLayerLegend(node)
    lg.setWrapString("|")
    lg.attemptMove(QgsLayoutPoint(218, 22, MM))
    lay.addLayoutItem(lg)
    sb = QgsLayoutItemScaleBar(lay)
    sb.setStyle("Single Box")
    sb.setLinkedMap(m)
    sb.setUnits(QgsUnitTypes.DistanceKilometers)
    sb.setUnitLabel("km")
    sb.setNumberOfSegments(3)
    sb.setNumberOfSegmentsLeft(0)
    sb.setSegmentSizeMode(Qgis.ScaleBarSegmentSizeMode.Fixed)
    sb.setUnitsPerSegment(seg_km)
    sb.setHeight(2.5)
    sb.attemptMove(QgsLayoutPoint(12, 188, MM))
    lay.addLayoutItem(sb)
    na = QgsLayoutItemPicture(lay)
    na.setPicturePath(":/images/north_arrows/layout_default_north_arrow.svg")
    na.attemptMove(QgsLayoutPoint(196, 26, MM))
    na.attemptResize(QgsLayoutSize(12, 16, MM))
    lay.addLayoutItem(na)
    st = QgsLayoutExporter.ImageExportSettings()
    st.dpi = 110
    print(fname, QgsLayoutExporter(lay).exportToImage(os.path.join(OUT, fname), st))


def frame(path, pad=0.15, aspect=205 / 180.0):
    """The data extent of a raster, padded and widened to the map frame's aspect."""
    from osgeo import gdal
    import numpy as np
    ds = gdal.Open(path)
    a = ds.GetRasterBand(1).ReadAsArray()
    nd = ds.GetRasterBand(1).GetNoDataValue()
    rr, cc = np.nonzero(a != nd)
    gt = ds.GetGeoTransform()
    x0, x1 = gt[0] + cc.min() * gt[1], gt[0] + (cc.max() + 1) * gt[1]
    y1, y0 = gt[3] + rr.min() * gt[5], gt[3] + (rr.max() + 1) * gt[5]
    w, h = x1 - x0, y1 - y0
    if w / h < aspect:
        cx = (x0 + x1) / 2
        w = h * aspect
        x0, x1 = cx - w / 2, cx + w / 2
    else:
        cy = (y0 + y1) / 2
        h = w / aspect
        y0, y1 = cy - h / 2, cy + h / 2
    return QgsRectangle(x0 - pad * w, y0 - pad * h, x1 + pad * w, y1 + pad * h)


def main():
    app = QgsApplication([], False)
    app.initQgis()
    prj = QgsProject.instance()
    ny = f"{C}/nyando_fabdem/depth.tif"
    img = rgb_layer(f"{C}/nyando_rgb.vrt", "Sentinel-2, 5 May 2024 (true colour)", (8, 75))
    dep = depth_layer(ny, "Flood depth (m)")
    ext = outline_layer(f"{C}/nyando_fabdem/flood_extent.gpkg|layername=flood_extent", "Flood extent", "#08254e", 0.25)
    layout(prj, "case_nyando_depth.png", "Nyando, Kano plains - flood depth, 5 May 2024",
           "Quick flood depth: Sentinel-2 Raw bands, FABDEM 30 m, WorldCover permanent water - layers as loaded in QGIS",
           [ext, dep, img], [dep, ext], frame(ny, 0.05), ny, 5.0)
    cl = classes_layer(f"{C}/derived/depth_classes.gpkg", "Depth classes", "class",
                       [(1, "#c6dbef", "0 - 0.5 m"), (2, "#6baed6", "0.5 - 1 m"), (3, "#2171b5", "1 - 2 m"),
                        (4, "#08306b", "> 2 m")])
    img2 = rgb_layer(f"{C}/nyando_rgb.vrt", "Sentinel-2, 5 May 2024", (8, 75))
    layout(prj, "case_nyando_classes.png", "Nyando - depth classes as polygons",
           "depth.tif > Reclassify by table > Polygonize > Dissolve by class: a vector layer ready for GIS, CAD or a "
           "report table", [cl, img2], [cl], frame(ny, 0.05), ny, 5.0)
    mm = f"{C}/maimahiu/depth.tif"
    imgm = rgb_layer(f"{C}/maimahiu_rgb.vrt", "Sentinel-2, 12 May 2024 (true colour)", (0.0, 0.25))
    ev = evidence_layer(f"{C}/maimahiu/evidence.tif", "Flood evidence",
                        [(2, "#74c476", "Trace: inundation"), (3, "#8c6239", "Mud, debris, scour"),
                         (4, "#cb181d", "Steep flow path"), (5, "#e78ac3", "Doubtful")])
    reach = outline_layer(f"{C}/mm_gis/Main Reach.shp", "Main reach", "#c2185b", 0.25)
    layout(prj, "case_maimahiu_evidence.png", "Mai Mahiu flash flood, 29 April 2024 - flood trace evidence",
           "Flood-trace mode: Sentinel-2 7 Apr / 12 May 2024, TanDEM-X 30 m, kept connected to the main reach",
           [ev, reach, imgm], [ev, reach], frame(mm, 0.04), mm, 0.5)
    depm = depth_layer(mm, "Flood depth (m)", 5.0)
    imgm2 = rgb_layer(f"{C}/maimahiu_rgb.vrt", "Sentinel-2, 12 May 2024", (0.0, 0.25))
    layout(prj, "case_maimahiu_depth.png", "Mai Mahiu - estimated flood depth along the debris path",
           "depth.tif in QGIS; in the gorge the trace edge is the gully rim, so depths there are upper bounds",
           [depm, imgm2], [depm], frame(mm, 0.04), mm, 0.5)
    app.exitQgis()


if __name__ == "__main__":
    main()
