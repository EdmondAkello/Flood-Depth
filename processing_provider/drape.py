# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""3D scene extras that need QGIS: a basemap drape rendered from any map
layer (Esri World Imagery, Google, a drone orthophoto, a WMS) and places
(towns, schools, hospitals) from a point layer.

The basemap is rendered the way QGIS's own "Convert map to raster" does it:
the layer is cloned in prepareAlgorithm (main thread) and drawn with a
synchronous custom-painter job in processAlgorithm, straight into the CRS of
the analysis grid. The texture is written as a GeoTIFF next to the scene.
"""

import os

import numpy as np
from qgis.core import (
    Qgis,
    QgsCoordinateReferenceSystem,
    QgsMapRendererCustomPainterJob,
    QgsMapSettings,
    QgsProcessingParameterColor,
    QgsProcessingParameterFeatureSource,
    QgsProcessingParameterField,
    QgsProcessingParameterMapLayer,
    QgsProcessingParameterNumber,
    QgsProcessingParameterString,
    QgsRectangle,
)
from qgis.PyQt.QtCore import QSize
from qgis.PyQt.QtGui import QColor, QImage, QPainter

# attribution the providers ask for, matched on the layer source
CREDITS = (
    ("arcgisonline.com", "Esri, Maxar, Earthstar Geographics, and the GIS User Community"),
    ("arcgis.com", "Esri and its data providers"),
    ("google.", "Imagery © Google"),
    ("openstreetmap", "© OpenStreetMap contributors"),
    ("sentinel-2", "Contains modified Copernicus Sentinel-2 data"),
    ("s2cloudless", "Sentinel-2 cloudless by EOX IT Services GmbH (contains modified Copernicus Sentinel data)"),
    ("bing.", "© Microsoft"),
)
MAX_PX = 4096


def add_parameters(alg, advanced=False):
    """Drape and places parameters (shared by Quick flood depth and Export 3D scene)."""
    def adv(p):
        return alg.advanced(p) if advanced else p
    alg.addParameter(adv(QgsProcessingParameterMapLayer(
        "DRAPE", "3D scene: basemap to drape on the terrain (any map layer, e.g. Esri World Imagery; "
        "empty = the satellite image)", optional=True)))
    alg.addParameter(alg.advanced(QgsProcessingParameterString(
        "DRAPE_CREDIT", "3D scene: basemap attribution (empty = from the layer)", optional=True)))
    p = QgsProcessingParameterNumber("DRAPE_PX", "3D scene: basemap texture size (pixels, long side)",
                                     type=Qgis.ProcessingNumberParameterType.Integer, defaultValue=MAX_PX,
                                     minValue=512, maxValue=8192)
    alg.addParameter(alg.advanced(p))
    alg.addParameter(adv(QgsProcessingParameterFeatureSource(
        "POIS", "3D scene: places to label (point layer: towns, schools, hospitals)",
        [Qgis.ProcessingSourceType.VectorPoint], optional=True)))
    alg.addParameter(adv(QgsProcessingParameterField(
        "POI_FIELD", "3D scene: place name field (empty = first text field)", parentLayerParameterName="POIS",
        optional=True)))
    alg.addParameter(alg.advanced(QgsProcessingParameterColor(
        "POI_COLOR", "3D scene: place pin colour", defaultValue=QColor("#c0392b"), opacityEnabled=False)))


def credit_for(layer):
    """The attribution of a map layer: its metadata rights / attribution, or the provider's
    customary line matched on the source."""
    if layer is None:
        return ""
    try:
        rights = [r for r in layer.metadata().rights() if r.strip()]
    except AttributeError:
        rights = []
    if rights:
        return "; ".join(rights)
    try:
        att = layer.serverProperties().attribution()
    except AttributeError:
        att = ""
    if att:
        return att
    src = (layer.source() or "").lower()
    for key, text in CREDITS:
        if key in src:
            return text
    return layer.name()


def stretch_for(layer):
    """True for an image file (satellite bands: stretched 2-98 % together, so 8-bit Raw bands that QGIS
    draws without a stretch are not dark); 'auto' for web maps, WMS and paletted rasters (kept as drawn
    unless they come back dark)."""
    try:
        if layer.providerType() != "gdal":
            return "auto"
        from qgis.core import QgsPalettedRasterRenderer
        return "auto" if isinstance(layer.renderer(), QgsPalettedRasterRenderer) else True
    except Exception:  # noqa: BLE001 - cosmetic
        return "auto"


def prepare(alg, parameters, context):
    """Clone the drape layer in the main thread (call from prepareAlgorithm)."""
    alg._drape = None
    alg._drape_credit = ""
    layer = alg.parameterAsLayer(parameters, "DRAPE", context)
    if layer is None:
        return True
    alg._drape = layer.clone()
    alg._drape_credit = (alg.parameterAsString(parameters, "DRAPE_CREDIT", context) or "").strip() or credit_for(layer)
    return True


def render(layer, crs_wkt, bounds, path, max_px=MAX_PX, feedback=None):
    """Render `layer` over `bounds` (xmin, ymin, xmax, ymax in `crs_wkt`) to a
    GeoTIFF at `path`. Returns the path, or None when nothing was drawn."""
    from osgeo import gdal
    w, h = bounds[2] - bounds[0], bounds[3] - bounds[1]
    if w <= 0 or h <= 0:
        return None
    scale = float(max_px) / max(w, h)
    nx, ny = max(16, int(round(w * scale))), max(16, int(round(h * scale)))
    crs = QgsCoordinateReferenceSystem.fromWkt(crs_wkt)
    ms = QgsMapSettings()
    ms.setLayers([layer])
    ms.setDestinationCrs(crs)
    ms.setExtent(QgsRectangle(bounds[0], bounds[1], bounds[2], bounds[3]))
    ms.setOutputSize(QSize(nx, ny))
    ms.setOutputDpi(96)
    ms.setBackgroundColor(QColor(255, 255, 255))
    ms.setFlag(Qgis.MapSettingsFlag.Antialiasing, True)
    img = QImage(nx, ny, QImage.Format.Format_ARGB32)
    img.fill(QColor(255, 255, 255))
    painter = QPainter(img)
    job = QgsMapRendererCustomPainterJob(ms, painter)
    job.renderSynchronously()
    painter.end()
    errors = job.errors()
    if errors and feedback is not None:
        for e in errors[:3]:
            feedback.pushWarning(f"Basemap: {e.message}")
    ptr = img.constBits()
    ptr.setsize(img.sizeInBytes())
    a = np.frombuffer(ptr, np.uint8).reshape(ny, img.bytesPerLine())[:, :nx * 4].reshape(ny, nx, 4)
    if float(a[..., :3].std(axis=(0, 1)).max()) < 2.0:
        return None    # one flat colour: no tiles came back (offline, rate-limited) or the layer misses the area
    opts = ["COMPRESS=JPEG", "PHOTOMETRIC=YCBCR", "TILED=YES"]
    ds = gdal.GetDriverByName("GTiff").Create(path, nx, ny, 3, gdal.GDT_Byte, opts)
    ds.SetGeoTransform((bounds[0], w / nx, 0.0, bounds[3], 0.0, -h / ny))
    ds.SetProjection(crs_wkt)
    for i, ch in enumerate((2, 1, 0)):      # QImage ARGB32 is BGRA in memory
        ds.GetRasterBand(i + 1).WriteArray(a[:, :, ch])
    ds = None
    return path


def read_points(alg, parameters, context):
    """[(wkts, crs_wkt, labels, '#rrggbb')] from the places layer, or None."""
    from .base import _crs_wkt
    source = alg.parameterAsSource(parameters, "POIS", context)
    if source is None:
        return None
    field = alg.parameterAsString(parameters, "POI_FIELD", context) or ""
    if not field:
        for f in source.fields():
            if f.type() in (10,) or f.typeName().lower() in ("string", "text", "varchar"):
                field = f.name()
                break
    wkts, labels = [], []
    for feat in source.getFeatures():
        g = feat.geometry()
        if g is None or g.isEmpty():
            continue
        wkts.append(g.asWkt())
        labels.append(feat[field] if field else "")
    col = alg.parameterAsColor(parameters, "POI_COLOR", context)
    color = col.name() if col is not None and col.isValid() else "#c0392b"
    return [(wkts, _crs_wkt(source.sourceCrs()), labels, color)] if wkts else None


def scene_extras(alg, parameters, context, feedback, run_dir):
    """kwargs for scene_from_folder: drape_path, drape_credit, points (empty dict if none)."""
    from ..core.scene3d import scene_bounds
    out = {}
    pts = read_points(alg, parameters, context)
    if pts:
        out["points"] = pts
        feedback.pushInfo(f"3D scene: {len(pts[0][0])} places from the point layer.")
    layer = getattr(alg, "_drape", None)
    if layer is not None:
        feedback.setProgressText("Rendering the basemap for the 3D scene")
        wkt, b = scene_bounds(run_dir)
        path = os.path.join(run_dir, "scene3d_basemap.tif")
        try:
            px = alg.parameterAsInt(parameters, "DRAPE_PX", context) or MAX_PX
            done = render(layer, wkt, b, path, px, feedback)
            if not done:      # tiles that did not arrive in time: one more try
                done = render(layer, wkt, b, path, px, feedback)
        except Exception as exc:  # noqa: BLE001 - the scene falls back to the satellite image
            done = None
            feedback.pushWarning(f"The basemap could not be rendered ({exc}); the satellite image is draped instead.")
        if done:
            out["drape_path"] = done
            out["drape_credit"] = alg._drape_credit
            out["drape_stretch"] = stretch_for(layer)
            feedback.pushInfo(f"3D scene: basemap '{layer.name()}' draped ({alg._drape_credit}).")
        else:
            feedback.pushWarning("The basemap came back as one flat colour (no tiles: offline, rate-limited, or the "
                                 "layer does not cover the area): the satellite image is draped instead. Pan the map "
                                 "over the area once so the tiles load, then run Export 3D scene.")
    return out
