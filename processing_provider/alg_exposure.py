# -*- coding: utf-8 -*-
# FloodDepth - Licensed under the GNU General Public License v3 or later.
"""Impact: buildings, roads and places by flood depth class."""

import os

from qgis.core import (
    Qgis,
    QgsFeature,
    QgsFeatureSink,
    QgsField,
    QgsFields,
    QgsProcessingException,
    QgsProcessingOutputNumber,
    QgsProcessingParameterFeatureSink,
    QgsProcessingParameterFeatureSource,
    QgsProcessingParameterField,
    QgsProcessingParameterFileDestination,
    QgsProcessingParameterRasterLayer,
    QgsProcessingParameterString,
    QgsWkbTypes,
)
from qgis.PyQt.QtCore import QMetaType

from .base import FloodDepthAlgorithm, _crs_wkt

NAME_GUESSES = ("name", "NAME", "Name", "name_en", "place_name", "PLACE_NAME", "settlement", "village", "town")

POINT_FIELDS = [("fd_depth", "d", "depth_max"), ("fd_mean", "d", "depth_mean"), ("fd_p10", "d", "p10_max"),
                ("fd_p90", "d", "p90_max"), ("fd_prob", "d", "prob_max"), ("fd_class", "s", "depth_class"),
                ("fd_flooded", "i", "flooded"), ("fd_p_exp", "d", "prob_exposed"), ("fd_wetshr", "d", "wet_share")]
LINE_FIELDS = [("fd_len_m", "d", "length_m"), ("fd_fl_m", "d", "flooded_m"), ("fd_fl_p10", "d", "flooded_p10_m"),
               ("fd_fl_p90", "d", "flooded_p90_m"), ("fd_exp_m", "d", "expected_m"), ("fd_depth", "d", "depth_max"),
               ("fd_p90", "d", "p90_max"), ("fd_prob", "d", "prob_max"), ("fd_class", "s", "depth_class"),
               ("fd_flooded", "i", "flooded")]
_TYPES = {"d": QMetaType.Type.Double, "i": QMetaType.Type.Int, "s": QMetaType.Type.QString}


class ExposureAlgorithm(FloodDepthAlgorithm):

    def name(self):
        return "exposure"

    def displayName(self):
        return "Exposure: buildings, roads and places by depth"

    def group(self):
        return "Impact"

    def groupId(self):
        return "impact"

    def shortHelpString(self):
        return ("Counts the buildings and places and measures the road length in each flood-depth class, from a "
                "FloodDepth run (its depth.tif). When the run has an uncertainty ensemble, the depth_p10, depth_p90 "
                "and flood_probability rasters next to depth.tif are used automatically: counts are repeated with "
                "the low- and high-case depths, and the expected count is the sum of flood probabilities.\n\n"
                "Buildings: polygons (e.g. Google Open Buildings, OSM) or points; every cell a footprint touches is "
                "sampled and the deepest one is kept. Roads: lines cut into half-cell pieces. Places: points; give "
                "a name field to list the deepest named places in the report.\n\n"
                "When the run kept its ensemble members (ensemble_members.npz next to depth.tif), each feature is "
                "also tested in every member: fd_p_exp is the share of members in which it is flooded, and the "
                "report gives the ensemble P10 / P50 / P90 of each count and the expected count (sum of fd_p_exp). "
                "A building can be required to have a minimum share of its footprint flooded (fd_wetshr).\n\n"
                "Outputs: each layer with its attributes plus fd_depth (m), fd_p10 / fd_p90, fd_prob, fd_class, "
                "fd_flooded, fd_p_exp and fd_wetshr (roads: fd_len_m, fd_fl_m flooded length, P10 / P90 and "
                "expected flooded length), and an HTML summary in the FloodDepth report style.")

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterRasterLayer("DEPTH", "Flood depth raster (a run's depth.tif)"))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "BUILDINGS", "Buildings (polygons or points)",
            [Qgis.ProcessingSourceType.VectorPolygon, Qgis.ProcessingSourceType.VectorPoint], optional=True))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "ROADS", "Roads (lines)", [Qgis.ProcessingSourceType.VectorLine], optional=True))
        self.addParameter(QgsProcessingParameterFeatureSource(
            "PLACES", "Places (points: towns, schools, clinics ...)", [Qgis.ProcessingSourceType.VectorPoint],
            optional=True))
        self.addParameter(QgsProcessingParameterField(
            "PLACE_NAME", "Place name field", parentLayerParameterName="PLACES", optional=True))
        self.addParameter(QgsProcessingParameterString(
            "BREAKS", "Depth class limits (m, comma-separated)", defaultValue="0.5, 1, 2"))
        self.number("MIN_DEPTH", "Count as flooded when depth is above (m)", "double", 0.0, 0.0, adv=True)
        self.number("MIN_SHARE", "Building flooded when at least this share of its footprint is flooded (%; 0 = any "
                    "cell)", "double", 0.0, 0.0, adv=True)
        for key, label in (("P10", "Low-case depth raster (default: depth_p10.tif next to depth.tif)"),
                           ("P90", "High-case depth raster (default: depth_p90.tif next to depth.tif)"),
                           ("PROB", "Flood probability raster (default: flood_probability.tif next to depth.tif)")):
            self.addParameter(self.advanced(QgsProcessingParameterRasterLayer(key, label, optional=True)))
        for key, label in (("BUILDINGS_OUT", "Buildings with depth"), ("ROADS_OUT", "Roads with depth"),
                           ("PLACES_OUT", "Places with depth")):
            self.addParameter(QgsProcessingParameterFeatureSink(key, label, optional=True, createByDefault=True))
        self.addParameter(QgsProcessingParameterFileDestination(
            "REPORT", "Exposure summary (HTML)", "HTML files (*.html)", optional=True, createByDefault=True))
        for k, lab in (("BUILDINGS_FLOODED", "Buildings flooded"), ("PLACES_FLOODED", "Places flooded"),
                       ("ROADS_FLOODED_KM", "Road length flooded (km)")):
            self.addOutput(QgsProcessingOutputNumber(k, lab))

    @staticmethod
    def _collect(source):
        feats, wkts = [], []
        for f in source.getFeatures():
            g = f.geometry()
            feats.append(f)
            wkts.append(None if g is None or g.isEmpty() else g.asWkt())
        return feats, wkts

    def _name_field(self, parameters, context, source):
        f = self.parameterAsString(parameters, "PLACE_NAME", context)
        if f:
            return f
        names = [fl.name() for fl in source.fields()]
        for n in NAME_GUESSES:
            if n in names:
                return n
        return None

    def processAlgorithm(self, parameters, context, feedback):
        from ..core import exposure as E
        from ..core import raster as R
        depth = self.raster_path(parameters, "DEPTH", context)
        comp = E.companions(depth)
        p10 = self.raster_path(parameters, "P10", context, required=False) or comp["p10"]
        p90 = self.raster_path(parameters, "P90", context, required=False) or comp["p90"]
        prob = self.raster_path(parameters, "PROB", context, required=False) or comp["prob"]
        try:
            breaks = E.parse_breaks(self.parameterAsString(parameters, "BREAKS", context))
        except ValueError as exc:
            raise QgsProcessingException(str(exc))
        min_depth = self.parameterAsDouble(parameters, "MIN_DEPTH", context)
        min_share = min(max(self.parameterAsDouble(parameters, "MIN_SHARE", context), 0.0), 100.0) / 100.0

        layers, keep = {}, {}
        for kind, key in (("buildings", "BUILDINGS"), ("roads", "ROADS"), ("places", "PLACES")):
            src = self.parameterAsSource(parameters, key, context)
            if src is None:
                continue
            feats, wkts = self._collect(src)
            gt = QgsWkbTypes.geometryType(src.wkbType())
            geom = {QgsWkbTypes.GeometryType.PolygonGeometry: "polygon",
                    QgsWkbTypes.GeometryType.LineGeometry: "line"}.get(gt, "point")
            entry = {"wkts": wkts, "crs": _crs_wkt(src.sourceCrs()), "geom": geom}
            if kind == "places":
                nf = self._name_field(parameters, context, src)
                if nf:
                    entry["names"] = [f[nf] if f[nf] is not None else "" for f in feats]
            layers[kind] = entry
            keep[kind] = (src, feats)
            feedback.pushInfo(f"{kind.title()}: {len(feats):,} features ({geom}s)")
        if not layers:
            raise QgsProcessingException("Give at least one of buildings, roads or places.")
        if p10 or p90 or prob:
            feedback.pushInfo("Uncertainty rasters: " + ", ".join(
                os.path.basename(x) for x in (p10, p90, prob) if x))
        else:
            feedback.pushInfo("No uncertainty rasters next to the depth raster: counts from depth.tif only.")
        try:
            res = E.assess(depth, layers, breaks, min_depth, p10, p90, prob, progress=self.progress(feedback),
                           members_path=comp.get("members"), min_share=min_share)
        except (ValueError, R.RasterError) as exc:
            raise QgsProcessingException(str(exc))

        out = {}
        for kind, key in (("buildings", "BUILDINGS_OUT"), ("roads", "ROADS_OUT"), ("places", "PLACES_OUT")):
            if kind not in res:
                continue
            src, feats = keep[kind]
            spec = LINE_FIELDS if res[kind]["geom"] == "line" else POINT_FIELDS
            fields = QgsFields(src.fields())
            for name, t, _ in spec:
                if fields.indexOf(name) < 0:
                    fields.append(QgsField(name, _TYPES[t]))
            sink, dest = self.parameterAsSink(parameters, key, context, fields, src.wkbType(), src.sourceCrs())
            if sink is None:
                continue
            n0 = len(src.fields())
            for f, it in zip(feats, res[kind]["items"]):
                nf = QgsFeature(fields)
                nf.setGeometry(f.geometry())
                attrs = list(f.attributes())[:n0] + [None] * (len(fields) - n0)
                for name, t, k in spec:
                    v = it.get(k)
                    if isinstance(v, float) and v != v:
                        v = None
                    attrs[fields.indexOf(name)] = v
                nf.setAttributes(attrs)
                sink.addFeature(nf, QgsFeatureSink.Flag.FastInsert)
            out[key] = dest

        s = {k: res[k]["summary"] for k in res if k in E.KINDS}
        for kind in ("buildings", "places"):
            if kind in s:
                m = s[kind]
                rng = (f" (P10-P90 depth: {m['flooded_low']:,} - {m['flooded_high']:,})"
                       if m.get("flooded_low") is not None else "")
                exp = f"; expected {m['expected']:.1f}" if m.get("expected") is not None else ""
                feedback.pushInfo(f"{kind.title()} flooded: {m['flooded']:,} of {m['inside']:,}{rng}{exp}")
                feedback.pushInfo("  by class: " + ", ".join(f"{lab} {v:,}" for lab, v in zip(m["labels"], m["best"])))
        if "roads" in s:
            m = s["roads"]
            feedback.pushInfo(f"Roads flooded: {m['flooded_km']:.2f} km of {m['length_km']:.2f} km")
        rep = self.parameterAsFileOutput(parameters, "REPORT", context)
        if rep:
            facts = [("Depth raster", os.path.basename(depth)),
                     ("Run folder", os.path.basename(os.path.dirname(os.path.abspath(depth))))]
            E.write_report(rep, res, facts=facts)
            out["REPORT"] = rep
            feedback.pushInfo(f"Summary: {rep}")
        out["BUILDINGS_FLOODED"] = s.get("buildings", {}).get("flooded", 0)
        out["PLACES_FLOODED"] = s.get("places", {}).get("flooded", 0)
        out["ROADS_FLOODED_KM"] = s.get("roads", {}).get("flooded_km") or 0.0
        return out
