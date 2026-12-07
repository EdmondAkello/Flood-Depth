# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Lake level, area and volume change from water extents mapped on several dates."""

import os

from qgis.core import (
    Qgis,
    QgsProcessingException,
    QgsProcessingOutputFile,
    QgsProcessingParameterBoolean,
    QgsProcessingParameterFeatureSource,
    QgsProcessingParameterField,
    QgsProcessingParameterFile,
    QgsProcessingParameterFolderDestination,
    QgsProcessingParameterMultipleLayers,
    QgsProcessingParameterNumber,
    QgsProcessingParameterRasterLayer,
)

from .base import FloodDepthAlgorithm, _crs_wkt


def _iso(v):
    """A date field value (QDate, QDateTime, text) as YYYY-MM-DD, or None."""
    if v is None:
        return None
    for attr in ("date",):
        if hasattr(v, attr) and callable(getattr(v, attr)) and hasattr(v, "time"):
            v = v.date()
    if hasattr(v, "toString") and hasattr(v, "year"):
        return v.toString("yyyy-MM-dd") if v.isValid() else None
    from ..core.lake_series import _parse_date
    d = _parse_date(str(v))
    return d.isoformat() if d else None


class LakeSeriesAlgorithm(FloodDepthAlgorithm):

    def name(self):
        return "lakeseries"

    def displayName(self):
        return "Lake level from mapped extents (dates)"

    def group(self):
        return "Water levels"

    def groupId(self):
        return "waterlevels"

    def shortHelpString(self):
        return ("How a lake's level, area and volume changed, from its water extent on several dates and a DEM.\n\n"
                "<b>Extents</b>: a polygon layer with a date field (one or more features per date), and/or water "
                "masks with the date in the file name (e.g. FloodDepth water_mask.tif renamed with its date, or any "
                "0/1 water raster).\n\n"
                "For each date: the <b>shoreline level</b> (median ground along the waterline, with P10-P90) and the "
                "<b>area-matched level</b> (the level at which the DEM's connected fill has the mapped area). They "
                "agree when DEM and mapping agree. Volume changes between dates come from the DEM's stage-volume "
                "curve.\n\n"
                "<b>Altimetry</b> (optional): a CSV of date and level (DAHITI, Hydroweb) or a Copernicus C3S lake water "
                "level netCDF, to compare; the median "
                "difference is the datum offset between the altimetry and the DEM.")

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer("DEM", "DEM (terrain elevation)"))
        self.addParameter(QgsProcessingParameterMultipleLayers(
            "DEM_TILES", "More DEM tiles (optional)", Qgis.ProcessingSourceType.Raster, optional=True))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "EXTENTS", "Water extents (polygons with a date field)", [Qgis.ProcessingSourceType.VectorPolygon],
            optional=True))
        self.addParameter(QgsProcessingParameterField(
            "DATE_FIELD", "Date field", parentLayerParameterName="EXTENTS", optional=True))
        self.addParameter(QgsProcessingParameterMultipleLayers(
            "MASKS", "Water masks with the date in the file name (optional)", Qgis.ProcessingSourceType.Raster,
            optional=True))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "AOI", "Area of interest (optional; larger than the largest extent)",
            [Qgis.ProcessingSourceType.VectorPolygon], optional=True))
        self.addParameter(QgsProcessingParameterFile(
            "ALTIMETRY", "Altimetry levels (CSV of date and level, or C3S lake level netCDF; optional)",
            fileFilter="Lake levels (*.csv *.txt *.nc);;All files (*.*)", optional=True))
        self.addParameter(self.advanced(QgsProcessingParameterNumber(
            "MAX_LEVEL", "Highest level for the curve (m; empty = 5 m above the highest shoreline)",
            QgsProcessingParameterNumber.Type.Double, optional=True)))
        self.number("CELL", "Analysis cell size (m; 0 = DEM resolution)", "double", 0.0, 0.0, adv=True)
        self.number("MEMBERS", "Level ensemble members for DEM error (0 = off)", "int", 50, 0, 500, adv=True)
        self.number("SIGMA_DEM", "DEM error (m; 0 = preset from the DEM name)", "double", 0.0, 0.0, adv=True)
        self.number("CORR_M", "DEM error correlation length (m)", "double", 150.0, 0.0, adv=True)
        self.number("RNG_SEED", "Random seed", "int", 42, 0, adv=True)
        self.addParameter(self.advanced(QgsProcessingParameterBoolean(
            "SCENE3D", "3D scene (HTML) with the dates on the level slider", defaultValue=True)))
        self.addParameter(QgsProcessingParameterFolderDestination("OUT_DIR", "Output folder"))
        self.addOutput(QgsProcessingOutputFile("REPORT", "Report (HTML)"))
        self.addOutput(QgsProcessingOutputFile("CSV", "Table (CSV)"))

    def processAlgorithm(self, parameters, context, feedback):
        from ..core import lake as LK
        from ..core import lake_series as LS
        from ..core import raster as R
        from ..core import sensors as SN
        extents = {}
        src = self.parameterAsSource(parameters, "EXTENTS", context)
        if src is not None:
            df = self.parameterAsString(parameters, "DATE_FIELD", context)
            if not df:
                raise QgsProcessingException("Pick the date field of the water extents.")
            crs = _crs_wkt(src.sourceCrs())
            for f in src.getFeatures():
                g = f.geometry()
                d = _iso(f[df])
                if g is None or g.isEmpty() or not d:
                    continue
                extents.setdefault(d, {"wkts": [], "crs": crs})["wkts"].append(g.asWkt())
        out = [(d, e) for d, e in extents.items()]
        for p in self.raster_paths(parameters, "MASKS", context):
            d = SN.acquisition_date(p)
            if not d:
                raise QgsProcessingException(f"No date in the file name of {os.path.basename(p)} (use YYYY-MM-DD).")
            out.append((d, {"mask": p}))
        if not out:
            raise QgsProcessingException("Give water extents with dates (polygons with a date field, or dated masks).")
        aoi, aoi_crs = self.vector_wkts(parameters, "AOI", context, feedback)
        mx = parameters.get("MAX_LEVEL")
        try:
            info = LS.run_lake_series(
                [self.raster_path(parameters, "DEM", context)] + self.raster_paths(parameters, "DEM_TILES", context),
                out, self.parameterAsString(parameters, "OUT_DIR", context), aoi_wkts=aoi or None, aoi_crs=aoi_crs,
                max_level=None if mx in (None, "") else self.parameterAsDouble(parameters, "MAX_LEVEL", context),
                altimetry=self.parameterAsFile(parameters, "ALTIMETRY", context) or None,
                cell=self.parameterAsDouble(parameters, "CELL", context), progress=self.progress(feedback),
                members=self.parameterAsInt(parameters, "MEMBERS", context),
                sigma_dem=self.parameterAsDouble(parameters, "SIGMA_DEM", context) or None,
                corr_m=self.parameterAsDouble(parameters, "CORR_M", context),
                seed=self.parameterAsInt(parameters, "RNG_SEED", context))
        except (LK.LakeError, R.RasterError, ValueError) as exc:
            raise QgsProcessingException(str(exc))
        for r in info["rows"]:
            feedback.pushInfo(f"{r['date']}: {r['area_km2']:.3f} km², shoreline {r['shore_level']:.2f} m "
                              f"(P10-P90 {r['shore_p10']:.2f}-{r['shore_p90']:.2f}), area-matched {r['area_level']:.2f} m, "
                              f"volume change {r['d_volume_mcm']:+.2f} million m³"
                              + (f"; DEM error P10-P90 {r['level_p10']:.2f}-{r['level_p90']:.2f} m" if "level_p10" in r
                                 else ""))
        if "altimetry_offset_m" in info:
            feedback.pushInfo(f"Altimetry minus DEM level: {info['altimetry_offset_m']:+.2f} m "
                              f"({info['altimetry_pairs']} date(s))")
        for w in info["warnings"]:
            feedback.pushWarning(w)
        outs = info["outputs"]
        if self.parameterAsBool(parameters, "SCENE3D", context):
            try:
                from ..core.scene3d import scene_from_series
                sc = scene_from_series(os.path.dirname(outs["csv"]))
                feedback.pushInfo(f"3D scene: {sc['path']}")
            except Exception as exc:   # noqa: BLE001 - the scene is a convenience
                feedback.pushWarning(f"3D scene not written: {exc}")
        self.load_vector(context, outs["gpkg"] + "|layername=extents", "Lake extents by date",
                         f"Lake series - {os.path.basename(os.path.normpath(os.path.dirname(outs['csv'])))}")
        return {"REPORT": outs["html"], "CSV": outs["csv"]}
