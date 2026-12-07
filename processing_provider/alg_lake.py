# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Lake and reservoir levels: extents, stage-area-volume, spill levels and first-flood levels."""

import os

from qgis.core import (
    Qgis,
    QgsProcessingException,
    QgsProcessingOutputFile,
    QgsProcessingOutputNumber,
    QgsProcessingOutputRasterLayer,
    QgsProcessingParameterBoolean,
    QgsProcessingParameterEnum,
    QgsProcessingParameterFeatureSource,
    QgsProcessingParameterField,
    QgsProcessingParameterFolderDestination,
    QgsProcessingParameterMultipleLayers,
    QgsProcessingParameterNumber,
    QgsProcessingParameterRasterLayer,
    QgsProcessingParameterString,
    QgsWkbTypes,
)

from .alg_exposure import NAME_GUESSES
from .base import FloodDepthAlgorithm, RasterStyle, _crs_wkt

BED_MODES = ["elevation", "depth"]


class LakeLevelsAlgorithm(FloodDepthAlgorithm):

    def name(self):
        return "lakelevels"

    def displayName(self):
        return "Lake and reservoir levels"

    def group(self):
        return "Water levels"

    def groupId(self):
        return "waterlevels"

    def shortHelpString(self):
        return ("What a lake or reservoir covers at chosen water levels, from a DEM, with no hydraulic parameters: "
                "a still-water (level-pool) estimate.\n\n"
                "<b>Water body</b>: a polygon, line or point inside the lake, reservoir pool or river. Only ground "
                "connected to it at each level is flooded; hollows behind higher ground stay dry until the water "
                "reaches them.\n\n"
                "<b>Levels</b>: a list (990, 992.5) or a range start:stop:step (990:1000:0.5). Outputs: the extents "
                "per level, depth at the highest level, the fill level of every cell (the level at which it first "
                "goes under), a stage-area-volume table and an HTML report.\n\n"
                "<b>Barriers</b>: dam crests, dykes, embankments as lines or polygons, raised to a crest level "
                "(a field, or one level for all; none = a wall). Model a reservoir behind a dam, or a dyke between "
                "two lakes. Terrain edited elsewhere (e.g. a modelled excavation) comes in as the DEM.\n\n"
                "<b>Spill targets</b>: another lake, a valley, a settlement: the level at which the water first "
                "reaches it, where it crosses (the sill) and the volume needed from the start level.\n\n"
                "<b>Roads, buildings, places</b>: the level at which each one first floods.\n\n"
                "<b>Lake bed</b>: a DEM shows a lake's surface on the day it was made. Volumes are above that "
                "surface unless a bathymetry raster is given (bed levels, or depths below a reference level such as "
                "GLOBathy). Changes in volume between levels above the DEM's water surface need no bathymetry.")

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer("DEM", "DEM (terrain elevation)"))
        self.addParameter(QgsProcessingParameterMultipleLayers(
            "DEM_TILES", "More DEM tiles, mosaicked with the DEM (optional)", Qgis.ProcessingSourceType.Raster,
            optional=True))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "SEED", "Water body (polygon, line or point in the water)",
            [Qgis.ProcessingSourceType.VectorAnyGeometry]))
        self.addParameter(QgsProcessingParameterString(
            "LEVELS", "Water levels (m): a list, or start:stop:step", defaultValue=""))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "AOI", "Area of interest (keep it larger than the highest extent)",
            [Qgis.ProcessingSourceType.VectorPolygon], optional=True))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "BARRIERS", "Barriers: dam, dykes, embankments (lines or polygons)",
            [Qgis.ProcessingSourceType.VectorLine, Qgis.ProcessingSourceType.VectorPolygon], optional=True))
        self.addParameter(QgsProcessingParameterField(
            "CREST_FIELD", "Barrier crest level field (m)", parentLayerParameterName="BARRIERS", optional=True,
            type=QgsProcessingParameterField.DataType.Numeric))
        self.addParameter(QgsProcessingParameterNumber(
            "CREST", "Crest level for barriers without one (m; empty = a wall)",
            QgsProcessingParameterNumber.Type.Double, optional=True))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "TARGETS", "Spill targets: other lakes, valleys, places (optional)",
            [Qgis.ProcessingSourceType.VectorAnyGeometry], optional=True))
        self.addParameter(QgsProcessingParameterField(
            "TARGET_NAME", "Target name field", parentLayerParameterName="TARGETS", optional=True))
        self.addParameter(QgsProcessingParameterBoolean(
            "EDGE_SPILL", "Also find where the water spills out of the area (lowest overflow)", defaultValue=False))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "BUILDINGS", "Buildings (optional)", [Qgis.ProcessingSourceType.VectorPolygon,
                                                  Qgis.ProcessingSourceType.VectorPoint], optional=True))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "ROADS", "Roads (optional)", [Qgis.ProcessingSourceType.VectorLine], optional=True))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "PLACES", "Places (optional)", [Qgis.ProcessingSourceType.VectorPoint], optional=True))
        self.addParameter(self.advanced(QgsProcessingParameterNumber(
            "START", "Start (present) level (m; empty = the water body's ground)",
            QgsProcessingParameterNumber.Type.Double, optional=True)))
        self.addParameter(self.advanced(QgsProcessingParameterNumber(
            "MAX_LEVEL", "Highest level for the curve and spill search (m; empty = the highest level)",
            QgsProcessingParameterNumber.Type.Double, optional=True)))
        self.addParameter(self.advanced(QgsProcessingParameterNumber(
            "STEP", "Curve step (m; 0 = about 200 steps)", QgsProcessingParameterNumber.Type.Double, 0.0, minValue=0.0)))
        self.addParameter(self.advanced(QgsProcessingParameterRasterLayer(
            "BED", "Lake bed (bathymetry) raster", optional=True)))
        self.addParameter(self.advanced(QgsProcessingParameterEnum(
            "BED_MODE", "The bathymetry holds", ["bed levels (m)", "depths below a reference level (m)"],
            defaultValue=0)))
        self.addParameter(self.advanced(QgsProcessingParameterNumber(
            "BED_REF", "Reference level of the depths (m)", QgsProcessingParameterNumber.Type.Double, optional=True)))
        self.addParameter(self.advanced(QgsProcessingParameterNumber(
            "ADD_VOLUME", "Level after adding this volume (million m³; optional)",
            QgsProcessingParameterNumber.Type.Double, optional=True)))
        self.addParameter(self.advanced(QgsProcessingParameterNumber(
            "AREA", "Level at this water area (km²; optional)", QgsProcessingParameterNumber.Type.Double,
            optional=True)))
        self.addParameter(self.advanced(QgsProcessingParameterBoolean(
            "ALL_DEPTHS", "Write a depth raster for every level", defaultValue=False)))
        self.number("CELL", "Analysis cell size (m; 0 = DEM resolution)", "double", 0.0, 0.0, adv=True)
        self.number("SPILL_MEMBERS", "Spill levels under DEM error: members (0 = off)", "int", 20, 0, 500, adv=True)
        self.number("SIGMA_DEM", "DEM error (m; 0 = preset from the DEM name)", "double", 0.0, 0.0, adv=True)
        self.number("CORR_M", "DEM error correlation length (m)", "double", 150.0, 0.0, adv=True)
        self.number("RNG_SEED", "Random seed", "int", 42, 0, adv=True)
        self.addParameter(self.advanced(QgsProcessingParameterBoolean(
            "SCENE3D", "3D scene (HTML) with the level slider", defaultValue=True)))
        self.addParameter(QgsProcessingParameterFolderDestination("OUT_DIR", "Output folder"))
        self.addOutput(QgsProcessingOutputRasterLayer("FILL_LEVEL", "Fill level"))
        self.addOutput(QgsProcessingOutputFile("REPORT", "Report (HTML)"))
        self.addOutput(QgsProcessingOutputNumber("SPILL_LEVEL", "First spill level (m)"))

    def _layer(self, parameters, key, context, names=False):
        src = self.parameterAsSource(parameters, key, context)
        if src is None:
            return None
        wkts, nm = [], []
        nf = None
        if names:
            have = [f.name() for f in src.fields()]
            nf = next((n for n in NAME_GUESSES if n in have), None)
        for f in src.getFeatures():
            g = f.geometry()
            wkts.append(None if g is None or g.isEmpty() else g.asWkt())
            nm.append("" if not nf or f[nf] is None else str(f[nf]))
        gt = QgsWkbTypes.geometryType(src.wkbType())
        geom = {QgsWkbTypes.GeometryType.PolygonGeometry: "polygon",
                QgsWkbTypes.GeometryType.LineGeometry: "line"}.get(gt, "point")
        out = {"wkts": wkts, "crs": _crs_wkt(src.sourceCrs()), "geom": geom}
        if names:
            out["names"] = nm
        return out

    def _opt_num(self, parameters, key, context):
        v = parameters.get(key)
        return None if v in (None, "") else self.parameterAsDouble(parameters, key, context)

    def processAlgorithm(self, parameters, context, feedback):
        from ..core import lake as LK
        from ..core import raster as R
        try:
            levels = LK.parse_levels(self.parameterAsString(parameters, "LEVELS", context))
        except ValueError as exc:
            raise QgsProcessingException(str(exc))
        seed, seed_crs = self.vector_wkts(parameters, "SEED", context, feedback)
        aoi, aoi_crs = self.vector_wkts(parameters, "AOI", context, feedback)
        bars = self.parameterAsSource(parameters, "BARRIERS", context)
        bw, bc, crests = [], "", None
        if bars is not None:
            cf = self.parameterAsString(parameters, "CREST_FIELD", context)
            crests = []
            for f in bars.getFeatures():
                g = f.geometry()
                if g is None or g.isEmpty():
                    continue
                bw.append(g.asWkt())
                v = f[cf] if cf else None
                try:
                    crests.append(None if v is None else float(v))
                except (TypeError, ValueError):
                    crests.append(None)
            bc = _crs_wkt(bars.sourceCrs())
        tg = self.parameterAsSource(parameters, "TARGETS", context)
        tw, tn, tc = [], [], ""
        if tg is not None:
            nf = self.parameterAsString(parameters, "TARGET_NAME", context)
            if not nf:
                have = [f.name() for f in tg.fields()]
                nf = next((n for n in NAME_GUESSES if n in have), None)
            for f in tg.getFeatures():
                g = f.geometry()
                if g is None or g.isEmpty():
                    continue
                tw.append(g.asWkt())
                tn.append(str(f[nf]) if nf and f[nf] is not None else "")
            tc = _crs_wkt(tg.sourceCrs())
        layers = {}
        for kind, key in (("buildings", "BUILDINGS"), ("roads", "ROADS"), ("places", "PLACES")):
            lay = self._layer(parameters, key, context, names=True)
            if lay is not None:
                layers[kind] = lay
        out_dir = self.parameterAsString(parameters, "OUT_DIR", context)
        bed = self.raster_path(parameters, "BED", context, required=False)
        opt = LK.LakeOptions(
            [self.raster_path(parameters, "DEM", context)] + self.raster_paths(parameters, "DEM_TILES", context),
            seed, seed_crs, out_dir, levels=levels, max_level=self._opt_num(parameters, "MAX_LEVEL", context),
            start_level=self._opt_num(parameters, "START", context),
            curve_step=self.parameterAsDouble(parameters, "STEP", context) or None, aoi_wkts=aoi or None,
            aoi_crs=aoi_crs, barrier_wkts=bw, barrier_crs=bc, barrier_crests=crests,
            barrier_default_crest=self._opt_num(parameters, "CREST", context), bed_path=bed or None,
            bed_mode=BED_MODES[self.parameterAsEnum(parameters, "BED_MODE", context)],
            bed_ref_level=self._opt_num(parameters, "BED_REF", context), target_wkts=tw, target_crs=tc,
            target_names=tn, edge_spill=self.parameterAsBoolean(parameters, "EDGE_SPILL", context), layers=layers,
            depth_rasters="all" if self.parameterAsBoolean(parameters, "ALL_DEPTHS", context) else "top",
            cell=self.parameterAsDouble(parameters, "CELL", context),
            target_volume=self._opt_num(parameters, "ADD_VOLUME", context),
            target_area=self._opt_num(parameters, "AREA", context),
            spill_members=self.parameterAsInt(parameters, "SPILL_MEMBERS", context),
            sigma_dem=self.parameterAsDouble(parameters, "SIGMA_DEM", context) or None,
            corr_m=self.parameterAsDouble(parameters, "CORR_M", context),
            rng_seed=self.parameterAsInt(parameters, "RNG_SEED", context))
        if not levels and opt.max_level is None:
            raise QgsProcessingException("Give the water levels (e.g. 990:1000:0.5) or a highest level.")
        try:
            info = LK.run_lake(opt, progress=self.progress(feedback), log=self.log(feedback))
        except (LK.LakeError, R.RasterError, ValueError) as exc:
            raise QgsProcessingException(str(exc))
        for n in info["notes"]:
            feedback.pushInfo(n)
        feedback.pushInfo(f"Start level {info['start_level']:.2f} m: {info['start_area_km2']:.3f} km²")
        for r in info["levels"]:
            feedback.pushInfo(f"{r['level']:g} m: {r['area_km2']:.3f} km², +{r['d_volume_mcm']:.3f} million m³, "
                              f"max depth {r['max_depth_m']:.2f} m")
        for s in info["spill"]:
            if s["reached"]:
                band = (f"; DEM error P10-P90 {s['level_p10']:.2f}-{s['level_p90']:.2f} m" if "level_p10" in s else "")
                feedback.pushInfo(f"Spill to {s['target']}: {s['level']:.2f} m (+{s['rise_m']:.2f} m, "
                                  f"{s['volume_from_start_mcm']:.3f} million m³{band})")
            else:
                feedback.pushInfo(f"Spill to {s['target']}: not reached below {info['max_level']:.2f} m")
        for wmsg in info["warnings"]:
            feedback.pushWarning(wmsg)
        outs = info["outputs"]
        group = f"Lake levels - {os.path.basename(os.path.normpath(out_dir))}"
        if "depth_top" in outs:
            self.load_raster(context, outs["depth_top"], f"Depth at {max(levels):g} m", RasterStyle("depth"), group)
        self.load_raster(context, outs["fill_level"], "Fill level (m)", RasterStyle("plain"), group)
        self.load_vector(context, outs["levels_gpkg"] + "|layername=extents", "Extents by level", group)
        if any(s.get("x") is not None for s in info["spill"]):
            self.load_vector(context, outs["levels_gpkg"] + "|layername=spill_points", "Spill points", group)
        if self.parameterAsBoolean(parameters, "SCENE3D", context):
            try:
                from ..core.scene3d import scene_from_lake
                sc = scene_from_lake(out_dir)
                outs["scene3d"] = sc["path"]
                feedback.pushInfo(f"3D scene: {sc['path']}")
            except Exception as exc:   # noqa: BLE001 - the scene is a convenience
                feedback.pushWarning(f"3D scene not written: {exc}")
        feedback.pushInfo(f"Report: {outs['report']}")
        first = next((s["level"] for s in info["spill"] if s["reached"]), float("nan"))
        return {"FILL_LEVEL": outs["fill_level"], "REPORT": outs["report"], "SPILL_LEVEL": first}
