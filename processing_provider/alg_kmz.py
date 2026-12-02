# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Export a run to Google Earth (KMZ)."""

import os

from qgis.core import (
    Qgis,
    QgsProcessingException,
    QgsProcessingParameterBoolean,
    QgsProcessingParameterFeatureSource,
    QgsProcessingParameterField,
    QgsProcessingParameterFileDestination,
    QgsProcessingParameterRasterLayer,
    QgsProcessingParameterString,
)

from .alg_exposure import NAME_GUESSES
from .base import FloodDepthAlgorithm, _crs_wkt


class KmzAlgorithm(FloodDepthAlgorithm):

    def name(self):
        return "kmz"

    def displayName(self):
        return "Export to Google Earth (KMZ)"

    def shortHelpString(self):
        return ("Writes a KMZ of a FloodDepth run for Google Earth (desktop, web or mobile) and other KML viewers.\n\n"
                "<b>Folders</b>: depth classes as coloured polygons (the run's depth colours), the flood edge, "
                "places as pins (red when flooded, with depth, P10-P90 and flood probability in the pop-up) and the "
                "depth raster as an image overlay (off by default).\n\n"
                "Pick the run's depth.tif (or depth_refined.tif); flood_extent.gpkg, the uncertainty rasters and "
                "the map colours are read from the same folder.")

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer("DEPTH", "Flood depth raster (a run's depth.tif)"))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "PLACES", "Places (points, optional)", [Qgis.ProcessingSourceType.VectorPoint], optional=True))
        self.addParameter(QgsProcessingParameterField(
            "PLACE_NAME", "Place name field", parentLayerParameterName="PLACES", optional=True))
        self.addParameter(QgsProcessingParameterString(
            "BREAKS", "Depth class limits (m, comma-separated)", defaultValue="0.5, 1, 2"))
        self.addParameter(self.advanced(QgsProcessingParameterBoolean(
            "IMAGE", "Include the depth raster as an image overlay", defaultValue=True)))
        self.addParameter(QgsProcessingParameterFileDestination(
            "OUTPUT", "KMZ file", "KMZ files (*.kmz)", optional=True))

    def processAlgorithm(self, parameters, context, feedback):
        from ..core import exposure as E
        from ..core import raster as R
        from ..core.kmz import write_kmz
        depth = self.raster_path(parameters, "DEPTH", context)
        try:
            breaks = E.parse_breaks(self.parameterAsString(parameters, "BREAKS", context))
        except ValueError as exc:
            raise QgsProcessingException(str(exc))
        places = None
        src = self.parameterAsSource(parameters, "PLACES", context)
        if src is not None:
            nf = self.parameterAsString(parameters, "PLACE_NAME", context)
            if not nf:
                have = [f.name() for f in src.fields()]
                nf = next((n for n in NAME_GUESSES if n in have), None)
            wkts, names = [], []
            for f in src.getFeatures():
                g = f.geometry()
                wkts.append(None if g is None or g.isEmpty() else g.asWkt())
                names.append(("" if f[nf] is None else str(f[nf])) if nf else "")
            places = {"wkts": wkts, "crs": _crs_wkt(src.sourceCrs()), "names": names}
        out = self.parameterAsFileOutput(parameters, "OUTPUT", context) or os.path.join(
            os.path.dirname(os.path.abspath(depth)), "flood.kmz")
        try:
            res = write_kmz(out, depth, breaks, places, image=self.parameterAsBoolean(parameters, "IMAGE", context))
        except (ValueError, OSError, R.RasterError) as exc:
            raise QgsProcessingException(f"The KMZ could not be written: {exc}")
        feedback.pushInfo(f"KMZ: {res['path']} ({res['size_kb']:,} kB); depth classes "
                          + ", ".join(f"{k} {v} polygon(s)" for k, v in res["classes"].items())
                          + (f"; {res['places']} place(s)" if res["places"] else ""))
        return {"OUTPUT": res["path"]}
