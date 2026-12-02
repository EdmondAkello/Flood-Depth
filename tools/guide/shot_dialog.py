# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Screenshots of the tool dialogs for the user guide (offscreen QGIS). Not shipped.

    docker run --rm -v <repo parent>:/w -v <out>:/out -e QT_QPA_PLATFORM=offscreen \\
        qgis/qgis:3.44.15-trixie python3 /w/flooddepth/tools/guide/shot_dialog.py

The repository must be mounted as a folder named flooddepth under /w.
"""

import os
import sys

DIALOGS = (("quickflooddepth", "dialog_quick", (1100, 860)), ("preparedem", "dialog_prepare", (1000, 620)),
           ("scene3d", "dialog_scene3d", (1000, 560)), ("exposure", "dialog_exposure", (1000, 640)),
           ("kmz", "dialog_kmz", (1000, 520)))


def main(out=os.environ.get("FD_OUT", "/out")):
    from qgis.core import QgsApplication
    app = QgsApplication([], True)
    app.initQgis()
    sys.path.append("/usr/share/qgis/python/plugins")
    from processing.core.Processing import Processing
    Processing.initialize()
    sys.path.insert(0, os.environ.get("FD_PARENT", "/w"))
    from flooddepth.processing_provider.provider import FloodDepthProvider
    prov = FloodDepthProvider()
    QgsApplication.processingRegistry().addProvider(prov)
    import qgis.utils
    from qgis.testing.mocked import get_iface
    qgis.utils.iface = get_iface()
    import processing.gui.AlgorithmDialog as AD
    AD.iface = qgis.utils.iface
    from qgis.PyQt.QtWidgets import QApplication
    for alg_id, name, size in DIALOGS:
        d = AD.AlgorithmDialog(prov.algorithm(alg_id).create(), parent=qgis.utils.iface.mainWindow())
        d.resize(*size)
        d.show()
        for _ in range(20):
            QApplication.processEvents()
        d.grab().save(os.path.join(out, f"{name}.png"))
        d.close()
        print(name)
    app.exitQgis()


if __name__ == "__main__":
    main()
