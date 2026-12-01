# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""User guide: opens the guide installed with the plugin, from the Processing Toolbox."""

import os

from qgis.core import Qgis, QgsProcessingOutputString

from .base import FloodDepthAlgorithm

GUIDE = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "help", "user-guide.html")
GUIDE_URL = "https://github.com/EdmondAkello/Flood-Depth/blob/main/docs/user-guide/FloodDepth_User_Guide.pdf"


class UserGuideAlgorithm(FloodDepthAlgorithm):

    def name(self):
        return "userguide"

    def displayName(self):
        return "User guide (open)"

    def group(self):
        return "Help"

    def groupId(self):
        return "help"

    def shortHelpString(self):
        return ("Opens the FloodDepth user guide in your browser: installed with the plugin, works offline. "
                "Click <b>Run</b>. The guide covers preparing the inputs, every tool, the outputs, the 3D scene, "
                "the Nyando and Mai Mahiu worked examples, the method, validation and troubleshooting.\n\n"
                "Every tool's <b>Help</b> button opens the guide at that tool's section; it is also under "
                "<i>Raster › FloodDepth › User Guide</i> and on the Raster toolbar.")

    def flags(self):
        return (super().flags() | Qgis.ProcessingAlgorithmFlag.NoThreading
                | Qgis.ProcessingAlgorithmFlag.HideFromModeler)

    def initAlgorithm(self, config=None):
        self.addOutput(QgsProcessingOutputString("GUIDE", "User guide"))

    def processAlgorithm(self, parameters, context, feedback):
        from qgis.PyQt.QtCore import QUrl
        from qgis.PyQt.QtGui import QDesktopServices
        local = os.path.exists(GUIDE)
        url = QUrl.fromLocalFile(GUIDE) if local else QUrl(GUIDE_URL)
        if os.environ.get("FLOODDEPTH_NO_BROWSER") != "1":
            QDesktopServices.openUrl(url)
        feedback.pushInfo(f"User guide: {url.toString()}")
        return {"GUIDE": url.toString()}
