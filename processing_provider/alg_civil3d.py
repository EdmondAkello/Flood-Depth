# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Export a run to Civil 3D: LandXML TIN surfaces and feature lines, and a DXF."""

import os

from qgis.core import (
    QgsProcessingException,
    QgsProcessingOutputFile,
    QgsProcessingParameterBoolean,
    QgsProcessingParameterFile,
    QgsProcessingParameterNumber,
)

from .base import FloodDepthAlgorithm


class Civil3dAlgorithm(FloodDepthAlgorithm):

    def name(self):
        return "civil3d"

    def displayName(self):
        return "Export to Civil 3D (LandXML, DXF)"

    def shortHelpString(self):
        return ("Writes a run for Civil 3D and other CAD: a LandXML with TIN surfaces and feature lines, and a DXF.\n\n"
                "<b>Quick flood depth run</b> (folder with run.json): the ground TIN under and around the flood, the "
                "water-surface TIN, the flood edge as 3D feature lines; the DXF adds water-surface contours.\n\n"
                "<b>Lake and reservoir levels run</b> (folder with lake.json): the ground TIN around the water, a flat "
                "TIN at the highest level, the shore at every level as 3D feature lines and the spill points.\n\n"
                "TINs are adaptive (from the LandXML Road & Terrain tools): every vertex is a grid node and the TIN "
                "fits the grid within the tolerance. In Civil 3D: Insert > LandXML (surfaces and feature lines), or "
                "open the DXF (3D polylines and 3DFACEs on FD-* layers).")

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterFile(
            "RUN", "Run folder (Quick flood depth or Lake and reservoir levels output)",
            behavior=QgsProcessingParameterFile.Behavior.Folder))
        self.addParameter(QgsProcessingParameterNumber(
            "TOLERANCE", "TIN tolerance (m)", QgsProcessingParameterNumber.Type.Double, 0.1, minValue=0.0))
        self.addParameter(QgsProcessingParameterNumber(
            "MAX_TRIANGLES", "Most triangles per surface", QgsProcessingParameterNumber.Type.Integer, 300000,
            minValue=1000))
        self.addParameter(QgsProcessingParameterNumber(
            "PAD", "Ground around the water (m)", QgsProcessingParameterNumber.Type.Double, 200.0, minValue=0.0))
        self.addParameter(QgsProcessingParameterNumber(
            "CONTOUR", "Water-surface contour interval (m; 0 = none)", QgsProcessingParameterNumber.Type.Double, 0.5,
            minValue=0.0))
        self.addParameter(QgsProcessingParameterBoolean("DXF_TIN", "Put the TINs in the DXF (3DFACE)", True))
        self.addOutput(QgsProcessingOutputFile("LANDXML", "LandXML"))
        self.addOutput(QgsProcessingOutputFile("DXF", "DXF"))

    def processAlgorithm(self, parameters, context, feedback):
        from ..core import civil3d as C3
        run = self.parameterAsFile(parameters, "RUN", context)
        kw = dict(tolerance=self.parameterAsDouble(parameters, "TOLERANCE", context),
                  max_triangles=self.parameterAsInt(parameters, "MAX_TRIANGLES", context),
                  ground_pad_m=self.parameterAsDouble(parameters, "PAD", context),
                  dxf_tin=self.parameterAsBoolean(parameters, "DXF_TIN", context))
        try:
            if os.path.exists(os.path.join(run, "lake.json")):
                res = C3.export_lake(run, **kw)
            elif os.path.exists(os.path.join(run, "run.json")):
                res = C3.export_run(run, contour_interval=self.parameterAsDouble(parameters, "CONTOUR", context), **kw)
            else:
                raise QgsProcessingException("The folder has neither run.json (Quick flood depth) nor lake.json "
                                             "(Lake and reservoir levels).")
        except (OSError, ValueError, KeyError) as exc:
            raise QgsProcessingException(f"Export failed: {exc}")
        for k, v in res["surfaces"].items():
            feedback.pushInfo(f"Surface {k}: {v:,} triangles")
        feedback.pushInfo(f"Feature lines: {res['feature_lines']:,}")
        feedback.pushInfo(f"LandXML: {res.get('landxml')}")
        feedback.pushInfo(f"DXF: {res.get('dxf')}")
        return {"LANDXML": res.get("landxml"), "DXF": res.get("dxf")}
