# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Check a run against observed marks (high-water marks, surveyed levels, reported depths)."""

import os

from qgis.core import (
    Qgis,
    QgsCoordinateTransform,
    QgsCoordinateReferenceSystem,
    QgsProcessingException,
    QgsProcessingOutputNumber,
    QgsProcessingParameterFeatureSource,
    QgsProcessingParameterField,
    QgsProcessingParameterFile,
    QgsProcessingParameterFileDestination,
    QgsProcessingParameterNumber,
    QgsProject,
)

from .alg_exposure import NAME_GUESSES
from .base import FloodDepthAlgorithm


class MarksAlgorithm(FloodDepthAlgorithm):

    def name(self):
        return "checkmarks"

    def displayName(self):
        return "Check depths against observed marks"

    def shortHelpString(self):
        return ("Compares a Quick flood depth run with observations at points: high-water marks, surveyed flood "
                "levels, gauge readings or reported depths. Give a level field (m, on the DEM's datum) and/or a "
                "depth field (m).\n\nEach mark is matched to the nearest flooded cell within the search radius (a "
                "mark on a wall or tree at the edge often sits on dry DEM ground). Output: bias, MAE, RMSE and the "
                "share of marks whose observed depth lies inside the run's P10-P90 (about 80 % is expected when the "
                "uncertainty band is right), and an HTML table.")

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterFile(
            "RUN", "Run folder (Quick flood depth output)", behavior=QgsProcessingParameterFile.Behavior.Folder))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "MARKS", "Observed marks (points)", [Qgis.ProcessingSourceType.VectorPoint]))
        self.addParameter(QgsProcessingParameterField(
            "LEVEL_FIELD", "Observed water level field (m)", parentLayerParameterName="MARKS", optional=True,
            type=QgsProcessingParameterField.DataType.Numeric))
        self.addParameter(QgsProcessingParameterField(
            "DEPTH_FIELD", "Observed depth field (m)", parentLayerParameterName="MARKS", optional=True,
            type=QgsProcessingParameterField.DataType.Numeric))
        self.addParameter(QgsProcessingParameterNumber(
            "SEARCH", "Search radius for a flooded cell (m)", QgsProcessingParameterNumber.Type.Double, 60.0,
            minValue=0.0))
        self.addParameter(QgsProcessingParameterFileDestination(
            "REPORT", "Report (HTML)", "HTML files (*.html)", optional=True, createByDefault=True))
        for k, lab in (("BIAS", "Bias (m)"), ("RMSE", "RMSE (m)"), ("IN_BAND", "Share inside P10-P90")):
            self.addOutput(QgsProcessingOutputNumber(k, lab))

    def processAlgorithm(self, parameters, context, feedback):
        from ..core import marks as MK
        from ..core import raster as R
        run = self.parameterAsFile(parameters, "RUN", context)
        if not os.path.exists(os.path.join(run, "depth.tif")):
            raise QgsProcessingException("The folder has no depth.tif (pick a Quick flood depth output folder).")
        lf = self.parameterAsString(parameters, "LEVEL_FIELD", context)
        df = self.parameterAsString(parameters, "DEPTH_FIELD", context)
        if not lf and not df:
            raise QgsProcessingException("Pick the observed level field, the observed depth field, or both.")
        src = self.parameterAsSource(parameters, "MARKS", context)
        grid = R.grid_of(os.path.join(run, "depth.tif"))
        dest = QgsCoordinateReferenceSystem.fromWkt(grid.wkt)
        ct = QgsCoordinateTransform(src.sourceCrs(), dest, QgsProject.instance().transformContext())
        have = [f.name() for f in src.fields()]
        nf = next((n for n in NAME_GUESSES if n in have), None)
        marks = []
        for i, f in enumerate(src.getFeatures()):
            g = f.geometry()
            if g is None or g.isEmpty():
                continue
            p = ct.transform(g.asPoint())
            m = {"x": p.x(), "y": p.y(), "name": str(f[nf]) if nf and f[nf] is not None else f"Mark {i + 1}"}
            for key, fld in (("level", lf), ("depth", df)):
                if fld and f[fld] is not None:
                    try:
                        m[key] = float(f[fld])
                    except (TypeError, ValueError):
                        pass
            marks.append(m)
        res = MK.check_marks(run, marks, self.parameterAsDouble(parameters, "SEARCH", context))
        s = res["scores"]
        feedback.pushInfo(f"{s['n_scored']} of {s['n_marks']} marks scored: bias {s['bias_m']:+.2f} m, "
                          f"MAE {s['mae_m']:.2f} m, RMSE {s['rmse_m']:.2f} m")
        if s["in_band_share"] is not None:
            feedback.pushInfo(f"Inside P10-P90: {100 * s['in_band_share']:.0f} % of {s['n_band']}")
        rep = self.parameterAsFileOutput(parameters, "REPORT", context)
        if rep:
            MK.write_report(rep, res, os.path.basename(os.path.normpath(run)))
            feedback.pushInfo(f"Report: {rep}")
        return {"BIAS": s["bias_m"], "RMSE": s["rmse_m"], "IN_BAND": s["in_band_share"] if s["in_band_share"] is not None
                else float("nan"), "REPORT": rep}
