# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Shared base for FloodDepth Processing algorithms.

This is the ONLY place where QGIS and `flooddepth.core` meet. The core
never imports QGIS; the algorithms never implement the method. Layers are
handed to the core as file paths (rasters) or WKT + CRS WKT (vectors).
"""

import os

from qgis.core import (
    Qgis,
    QgsProcessingAlgorithm,
    QgsProcessingException,
    QgsProcessingParameterNumber,
)


GUIDE_SECTIONS = {"quickflooddepth": "quick", "flooddepthseries": "series", "preparedem": "prepare",
                  "classify_inundation": "steps", "supervisedwater": "steps", "estimate_stage_dem_boundary": "steps",
                  "compute_flood_depth": "steps", "compute_constant_stage_depth": "steps",
                  "compareextents": "compare", "scene3d": "scene3d",
                  "exposure": "exposure", "kmz": "kmz",
                  "lakelevels": "lake", "lakeseries": "lakeseries",
                  "civil3d": "civil3d", "checkmarks": "marks"}


def _number_type(kind):
    """Integer / Double parameter type (QGIS 3.36+ enum names)."""
    t = Qgis.ProcessingNumberParameterType
    return t.Integer if kind == "int" else t.Double


def _crs_wkt(crs):
    return crs.toWkt(Qgis.CrsWktVariant.PreferredGdal)


SIDECARS = (".ovr", ".aux.xml", ".aux", ".msk", ".xml", ".tfw", ".tifw", ".wld", ".prj", ".jgw", ".pgw", ".rrd",
            ".qml", ".sld", ".json", ".txt", ".zip")


def is_sidecar(path):
    """Overviews, statistics, world files and styles that sit next to an image: never an input band."""
    p = str(path).lower()
    return p.endswith(SIDECARS)


def _not_a_file(layer, path):
    src = (layer.source() or "").lower()
    if "type=xyz" in src or "url=" in src or layer.providerType() not in ("gdal",):
        return (f"'{layer.name()}' is a web map layer (XYZ / WMS / {layer.providerType()}), not a raster file. "
                "Inputs here must be files on disk (a DEM: FABDEM, GEM 15 m, LiDAR ...). To show a web basemap "
                "on the terrain, pick it under '3D scene: basemap to drape'.")
    return f"Layer '{layer.name()}' is not a file GDAL can open directly ({path}). Save it to GeoTIFF first."


class FloodDepthAlgorithm(QgsProcessingAlgorithm):
    """Common metadata and helpers."""

    def group(self):
        return "Flood depth"

    def groupId(self):
        return "flooddepth"

    def createInstance(self):
        return type(self)()

    def helpUrl(self):
        """The section of the user guide installed with the plugin (offline); GitHub when it is missing."""
        anchor = GUIDE_SECTIONS.get(self.name(), "")
        guide = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "help", "user-guide.html")
        if os.path.exists(guide):
            from qgis.PyQt.QtCore import QUrl
            url = QUrl.fromLocalFile(guide)
            if anchor:
                url.setFragment(anchor)
            return url.toString()
        return "https://github.com/EdmondAkello/Flood-Depth/blob/main/DOCUMENTATION.md"

    # -- parameters ---------------------------------------------------

    def advanced(self, param):
        """Mark a parameter as advanced."""
        param.setFlags(param.flags() | Qgis.ProcessingParameterFlag.Advanced)
        return param

    def number(self, key, label, kind="double", default=0.0, minimum=None, maximum=None,
               optional=False, adv=False):
        p = QgsProcessingParameterNumber(key, label, type=_number_type(kind), defaultValue=default,
                                         optional=optional)
        if minimum is not None:
            p.setMinimum(minimum)
        if maximum is not None:
            p.setMaximum(maximum)
        self.addParameter(self.advanced(p) if adv else p)
        return p

    # -- inputs ---------------------------------------------------------

    def raster_path(self, parameters, name, context, required=True):
        """A raster parameter as a file path GDAL can open (None if absent)."""
        layer = self.parameterAsRasterLayer(parameters, name, context)
        if layer is None:
            if required:
                raise QgsProcessingException(f"Could not resolve raster parameter '{name}'.")
            return None
        path = layer.source().split("|")[0]
        if not os.path.exists(path):
            raise QgsProcessingException(_not_a_file(layer, path))
        return path

    def raster_paths(self, parameters, name, context):
        """A multiple-layer parameter as a list of file paths."""
        out, skipped = [], []
        for layer in self.parameterAsLayerList(parameters, name, context) or []:
            path = layer.source().split("|")[0]
            if is_sidecar(path):
                skipped.append(os.path.basename(path))
                continue
            if not os.path.exists(path):
                raise QgsProcessingException(_not_a_file(layer, path))
            if path not in out:
                out.append(path)
        if skipped:
            self._skipped = getattr(self, "_skipped", []) + skipped
        return out

    def report_skipped(self, feedback):
        """Say which helper files (overviews, .aux.xml ...) picked with the inputs were ignored."""
        sk = getattr(self, "_skipped", [])
        if sk:
            feedback.pushInfo(f"Ignored {len(sk)} helper file(s) picked with the inputs (pyramids / metadata, not "
                              f"images): {', '.join(sorted(set(sk))[:6])}{' ...' if len(set(sk)) > 6 else ''}")
            self._skipped = []

    def vector_wkts(self, parameters, name, context, feedback=None):
        """(list of WKT, CRS WKT) of a vector parameter; ([], '') if absent."""
        source = self.parameterAsSource(parameters, name, context)
        if source is None:
            return [], ""
        wkts = []
        for f in source.getFeatures():
            g = f.geometry()
            if g is None or g.isEmpty():
                continue
            wkts.append(g.asWkt())
        if not wkts and feedback is not None:
            feedback.pushWarning(f"Layer '{name}' has no geometry; ignored.")
        return wkts, _crs_wkt(source.sourceCrs())

    def progress(self, feedback):
        """Adapt core's progress(fraction, message) to QGIS feedback."""
        last = [None]

        def _p(fraction, message=""):
            if feedback.isCanceled():
                raise QgsProcessingException("Cancelled by user.")
            feedback.setProgress(int(max(0.0, min(1.0, fraction)) * 100))
            if message and message != last[0]:
                # QGIS logs every progress text: send each step once, not once per tick
                last[0] = message
                feedback.setProgressText(message)
        return _p

    def log(self, feedback):
        return lambda msg: feedback.pushInfo(msg)

    # -- outputs ------------------------------------------------------

    def _details(self, context, name, group):
        from qgis.core import QgsProcessingContext
        details = QgsProcessingContext.LayerDetails(name, context.project(), name)
        if group:
            details.groupName = group      # one layer group per run (QGIS 3.32+)
            self._sort = getattr(self, "_sort", 0) + 1
            details.layerSortKey = self._sort
        return details

    def load_raster(self, context, path, name, style=None, group=None):
        """Add a raster to the project when the algorithm finishes, styled."""
        details = self._details(context, name, group)
        if style is not None:
            details.setPostProcessor(style.instance)
        context.addLayerToLoadOnCompletion(path, details)

    def load_vector(self, context, uri, name, group=None):
        context.addLayerToLoadOnCompletion(uri, self._details(context, name, group))


class RasterStyle(object):
    """Post-processor that styles a raster on load: depth ramp, probability
    ramp or a palette (classes). Cosmetic: failures never fail a run."""

    DEPTH = [(0.0, "#c6dbef", "0"), (0.5, "#6baed6", "0.5"), (1.0, "#3182bd", "1"),
             (2.0, "#08519c", "2"), (3.0, "#08306b", "3+")]
    PROB = [(0.0, "#fff5eb", "0"), (0.5, "#fd8d3c", "0.5"), (1.0, "#7f2704", "1")]

    _keep = []   # post-processors must outlive the algorithm call

    def __init__(self, kind, stops=None):
        """stops: [(value, (r, g, b) or '#hex'), ...] to override the default ramp."""
        from qgis.core import QgsProcessingLayerPostProcessorInterface
        if stops:
            stops = [(v, c if isinstance(c, str) else "#{:02x}{:02x}{:02x}".format(*c), f"{round(v, 2):g}")
                     for v, c in stops]
            stops[-1] = (stops[-1][0], stops[-1][1], stops[-1][2] + "+")
        else:
            stops = {"depth": self.DEPTH, "prob": self.PROB}.get(kind)
        self.kind = kind

        smooth = kind != "palette"

        class _P(QgsProcessingLayerPostProcessorInterface):
            def postProcessLayer(self, layer, context, feedback):
                try:
                    if smooth:
                        RasterStyle.bilinear(layer)
                    if stops is None:
                        return  # palette rasters carry their own colour table; "plain" keeps the default
                    from qgis.core import (QgsColorRampShader, QgsRasterShader,
                                           QgsSingleBandPseudoColorRenderer)
                    from qgis.PyQt.QtGui import QColor
                    shader = QgsColorRampShader(stops[0][0], stops[-1][0])
                    shader.setColorRampType(Qgis.ShaderInterpolationMethod.Linear)
                    shader.setColorRampItemList([QgsColorRampShader.ColorRampItem(v, QColor(c), lab)
                                                 for v, c, lab in stops])
                    rs = QgsRasterShader()
                    rs.setRasterShaderFunction(shader)
                    r = QgsSingleBandPseudoColorRenderer(layer.dataProvider(), 1, rs)
                    r.setClassificationMin(stops[0][0])
                    r.setClassificationMax(stops[-1][0])
                    layer.setRenderer(r)
                    layer.triggerRepaint()
                except Exception as exc:   # cosmetic only
                    feedback.pushInfo(f"(style not applied: {exc})")
        self.instance = _P()
        RasterStyle._keep.append(self)

    @staticmethod
    def bilinear(layer):
        """Display continuous rasters (depth, levels, probability) with bilinear
        resampling of the values, so 30 m cells do not show as blocks when zoomed in."""
        from qgis.core import QgsRasterDataProvider
        dp = layer.dataProvider()
        m = QgsRasterDataProvider.ResamplingMethod.Bilinear
        if dp.enableProviderResampling(True):
            dp.setZoomedInResamplingMethod(m)
            dp.setZoomedOutResamplingMethod(m)
            layer.setResamplingStage(Qgis.RasterResamplingStage.Provider)
