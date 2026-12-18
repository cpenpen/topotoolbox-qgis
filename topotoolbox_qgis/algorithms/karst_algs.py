# -*- coding: utf-8 -*-
"""Karst: detection and morphometry of dolines (closed depressions)."""

import math
from collections import OrderedDict

import numpy as np

from qgis.core import (
    Qgis,
    QgsCoordinateTransform,
    QgsFeature,
    QgsField,
    QgsFields,
    QgsGeometry,
    QgsPointXY,
    QgsProcessingException,
    QgsProcessingParameterExtent,
    QgsProcessingParameterField,
    QgsRectangle,
)
from qgis.PyQt.QtCore import QMetaType

from .base import (TopoToolboxAlgorithm, SRC_POLYGON, plugin_footer,
                   PLUGIN_URL)
from .plotting import save_figure, write_csv
from .. import flow_utils, karst
from ..io_utils import (make_fields, py_value, line_feature, point_feature,
                        pixel_window, _iter_geometries)

SRC_VECTOR_LINE = Qgis.ProcessingSourceType.VectorLine
SRC_VECTOR_POINT = Qgis.ProcessingSourceType.VectorPoint

SECTOR_WIDTHS = [10.0, 15.0, 20.0, 22.5, 30.0, 45.0, 60.0, 90.0]
DEFAULT_SECTOR = 4  # 30 degrees
SIGMA_MODES = ["standard error of the sector means: σ_D = √(s₁²/n₁ + "
               "s₂²/n₂) (default)",
               "standard deviation of the slopes: σ_D = √(s₁² + s₂²) "
               "(more conservative)"]

MORPH_FIELDS = [
    ("area", "double"), ("perimeter", "double"), ("circ", "double"),
    ("dia_eq", "double"),
    ("fer_len", "double"), ("fer_az", "double"), ("fer_wid", "double"),
    ("fer_waz", "double"), ("elong", "double"),
    ("ell_maj", "double"), ("ell_min", "double"), ("ell_az", "double"),
    ("ell_ratio", "double"),
    ("z_rim", "double"), ("z_rim_max", "double"), ("z_rim_mean", "double"),
    ("z_nadir", "double"), ("depth", "double"), ("volume", "double"),
    ("mean_depth", "double"), ("n_cells", "int"),
    ("cent_x", "double"), ("cent_y", "double"),
    ("nadir_x", "double"), ("nadir_y", "double"),
    ("off_dist", "double"), ("off_az", "double"), ("off_rel", "double"),
    ("off_major", "double"), ("off_minor", "double"),
    ("slp_mean", "double"),
    ("slp_n", "double"), ("slp_s", "double"), ("sd_n", "double"),
    ("sd_s", "double"), ("cells_n", "int"), ("cells_s", "int"),
    ("d_ns", "double"), ("rel_ns_pct", "double"), ("z_ns", "double"),
    ("ns_valid", "int"), ("ns_steeper", "string"), ("ns_sig", "int"),
    ("n_pairs", "int"), ("n_sig", "int"), ("asym_az", "double"),
    ("steep_slp", "double"), ("gentle_slp", "double"), ("d_slp", "double"),
    ("rel_d_pct", "double"), ("z_score", "double"), ("asym_sig", "int"),
    ("vec_az", "double"), ("vec_r", "double"),
]

AXIS_FIELDS = [("doline", "int"), ("method", "string"), ("axis", "string"),
               ("length", "double"), ("azimuth", "double")]
NADIR_FIELDS = [("doline", "int"), ("z", "double"), ("depth", "double"),
                ("off_dist", "double"), ("off_az", "double"),
                ("off_rel", "double")]
OFFSET_FIELDS = [("doline", "int"), ("off_dist", "double"),
                 ("off_az", "double"), ("off_rel", "double"),
                 ("off_major", "double"), ("off_minor", "double")]
SECTOR_FIELDS = [("doline", "int"), ("azimuth", "double"),
                 ("n_cells", "int"), ("slope", "double"),
                 ("slope_sd", "double"), ("opp_az", "double"),
                 ("opp_slope", "double"), ("d_slope", "double"),
                 ("rel_pct", "double"), ("sigma_d", "double"),
                 ("z_score", "double"), ("valid", "int"), ("sig", "int"),
                 ("steeper", "int"), ("ray_len", "double")]
COMPOUND_FIELDS = [("compound", "int"), ("n_nested", "int"),
                   ("z_rim", "double"), ("z_min", "double"),
                   ("depth", "double"), ("area", "double")]

FIELD_HELP = (
    "<p><b>Attributes of the dolines</b> (lengths in map units, angles in "
    "degrees, azimuths clockwise from north): "
    "<i>area, perimeter</i>; <i>circ</i> = 4πA/P² (1 = circle); "
    "<i>dia_eq</i> = diameter of the circle of equal area. "
    "<b>Axes</b> – <i>fer_len, fer_az</i>: major axis = longest diameter "
    "(maximum Feret diameter) and its azimuth (0–180); <i>fer_wid, "
    "fer_waz</i>: minor axis = longest chord inside the doline "
    "perpendicular to the major axis; <i>elong</i> = fer_len / fer_wid; "
    "<i>ell_maj, ell_min, ell_az, ell_ratio</i>: axes of the ellipse with "
    "the same area moments. "
    "<b>Depth</b> – <i>z_rim</i>: rim (spill) level used; <i>z_rim_max, "
    "z_rim_mean</i>: elevation sampled along the outline; <i>z_nadir, "
    "depth, volume, mean_depth</i> (volume / area). "
    "<b>Nadir</b> – lowest point (<i>nadir_x/y</i>) versus geometric centre "
    "(centroid, <i>cent_x/y</i>): <i>off_dist</i> distance, <i>off_az</i> "
    "direction of the displacement (centre → nadir), <i>off_rel</i> = "
    "off_dist / (dia_eq/2), <i>off_major / off_minor</i>: components "
    "along the major axis (towards fer_az) and the minor axis (towards "
    "fer_az + 90). "
    "<b>Walls</b> – radial slope (inclination along the diameter, from the "
    "nadir outwards) averaged in azimuth sectors around the nadir: "
    "<i>slp_n / slp_s</i> (and sd, cells) for the north and south sectors, "
    "<i>d_ns</i> = slp_n − slp_s, <i>rel_ns_pct, z_ns</i>, <i>ns_valid</i> "
    "(both walls measured), <i>ns_steeper</i> (N / S), <i>ns_sig</i>; over "
    "all opposite pairs: <i>n_pairs, n_sig</i> and the most asymmetric "
    "pair (<i>asym_az</i> = direction of its steeper wall, <i>steep_slp, "
    "gentle_slp, d_slp, rel_d_pct, z_score, asym_sig</i>); <i>vec_az, "
    "vec_r</i>: direction and strength (0–1) of the resultant of the "
    "sector slopes (where the walls are steeper overall).</p>")

TEST_HELP = (
    "<p><b>Opposite walls test.</b> Around the nadir the doline is divided "
    "into sectors of the chosen width (centred on 0°, i.e. north, then "
    "every width). In each sector the mean radial slope S and its standard "
    "deviation s over n cells are computed (cells closer to the nadir than "
    "the minimum radius are ignored). Each sector is compared with the "
    "diametrically opposite one (azimuth + 180°): D = S₁ − S₂, relative "
    "difference = |D| / mean(S₁, S₂) × 100 and σ_D (standard error or "
    "standard deviation). The difference is <b>significant</b> when the "
    "relative difference ≥ the threshold (default 10 %) <b>and</b> |D| ≥ "
    "k·σ_D (default k = 2, i.e. 2σ). A wall needs at least the minimum "
    "number of cells to be valid.</p>")

REFS = (
    "<p><b>References</b></p>"
    "<p><i>Detection</i> – depressions as the difference between the "
    "sink-filled DEM and the DEM, outlined from the rim, as in: "
    "Pardo-Igúzquiza, E., Durán, J. J. and Dowd, P. A. (2013): Automatic "
    "detection and delineation of karst terrain depressions and its "
    "application in geomorphological mapping and morphometric analysis. "
    "<i>Acta Carsologica</i> 42(1), 17–24, doi:10.3986/ac.v42i1.637. "
    "Sink filling by TopoToolbox (Schwanghart, W. and Scherler, D., 2014, "
    "<i>Earth Surf. Dynam.</i> 2, 1–7, doi:10.5194/esurf-2-1-2014).</p>"
    "<p><i>Nested depressions</i> – h-minima transform and "
    "marker-controlled watershed: Soille, P. (2003): <i>Morphological Image "
    "Analysis: Principles and Applications</i>, 2nd ed., Springer, Berlin, "
    "doi:10.1007/978-3-662-05088-0.</p>"
    "<p><i>Slopes</i> – Horn, B. K. P. (1981): Hill shading and the "
    "reflectance map. <i>Proc. IEEE</i> 69(1), 14–47, "
    "doi:10.1109/PROC.1981.11918.</p>"
    "<p><i>Doline shape parameters</i> (area, circularity, elongation, "
    "axes), see e.g.: Telbisz, T., Dragušica, H. and Nagy, B. (2009): "
    "Doline morphometric analysis and karst morphology of Biokovo Mt "
    "(Croatia) based on field observations and digital terrain analysis. "
    "<i>Hrvatski geografski glasnik</i> 71(2), 5–22, "
    "doi:10.21861/hgg.2009.71.02.01; Šegina, E., Benac, Č., Rubinić, J. "
    "and Knez, M. (2018): Morphometric analysis of dolines – the problem "
    "of delineation and calculation of basic parameters. <i>Acta "
    "Carsologica</i> 47(1), 23–33, doi:10.3986/ac.v47i1.4941 (their "
    "'asymmetry' is the distance between the centroid and the centre of "
    "the largest inscribed circle, not the nadir displacement used "
    "here).</p>"
    "<p><b>Note:</b> the nadir displacement and the opposite-walls test "
    "(radial slopes in sectors around the nadir, relative difference and "
    "k·σ criteria) are defined by this plugin, not taken from a published "
    "method: describe them in the methods of your study.</p>")


def _mp_from_shape(shape):
    polys = [[[QgsPointXY(float(x), float(y)) for x, y in ring]
              for ring in poly] for poly in shape]
    geom = QgsGeometry.fromMultiPolygonXY(polys)
    if not geom.isGeosValid():
        fixed = geom.makeValid()
        if fixed is not None and not fixed.isEmpty():
            geom = fixed
    geom.convertToMultiType()
    return geom


def _shape_from_geom(geom):
    """List of polygons (rings as N x 2 arrays) from a polygon geometry."""
    geom = QgsGeometry(geom)
    if geom.constGet() is not None and \
            geom.constGet().hasCurvedSegments():
        geom.convertToStraightSegment()
    polys = geom.asMultiPolygon() if geom.isMultipart() \
        else [geom.asPolygon()]
    shape = []
    for poly in polys:
        rings = [np.array([(p.x(), p.y()) for p in ring], float)
                 for ring in poly if len(ring) >= 4]
        if rings:
            shape.append(rings)
    return shape


def _crop_window(grid, r0, r1, c0, c1, margin=2):
    rows, cols = grid.z.shape
    r0, c0 = max(r0 - margin, 0), max(c0 - margin, 0)
    r1, c1 = min(r1 + margin, rows), min(c1 + margin, cols)
    t = grid.transform
    x0 = t.c + (c0 + 0.5) * t.a
    y0 = t.f + (r0 + 0.5) * t.e
    return r0, r1, c0, c1, x0, y0


def _line(fields, p, q, values):
    return line_feature(fields, [p[0], q[0]], [p[1], q[1]], values)


def _values(spec, data):
    return [py_value(data.get(name), kind) for name, kind in spec]


def rose(ax, az, axial, title, color):
    """Rose diagram (10 degree bins) on a polar matplotlib axis."""
    az = np.asarray([a for a in az if a is not None and np.isfinite(a)])
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_title("{} (n = {})".format(title, az.size), fontsize=10, pad=14)
    if az.size == 0:
        return
    if axial:
        az = np.concatenate([az % 180.0, az % 180.0 + 180.0])
    counts, edges = np.histogram(az % 360.0, bins=36, range=(0, 360))
    ax.bar(np.radians(edges[:-1] + 5.0), counts, width=np.radians(10.0),
           color=color, edgecolor="0.2", linewidth=0.4)
    ax.set_yticklabels([])


class DolineBase(TopoToolboxAlgorithm):
    """Shared parameters and outputs of the doline algorithms."""

    GROUP_ID = "karst"
    ICON = "doline.svg"
    FOOTER = plugin_footer()
    HELP_URL = PLUGIN_URL

    def add_morph_params(self):
        self.add_enum("SECTOR_WIDTH", "Width of the azimuth sectors around "
                      "the nadir (degrees)",
                      ["{:g}".format(w) for w in SECTOR_WIDTHS],
                      DEFAULT_SECTOR)
        self.add_number("REL_THRESHOLD", "Opposite walls: minimum relative "
                        "slope difference (%)", 10.0, 0.0)
        self.add_number("K_SIGMA", "Opposite walls: minimum difference in "
                        "units of σ (k·σ)", 2.0, 0.0)
        self.add_enum("SIGMA_MODE", "Opposite walls: σ of the difference",
                      SIGMA_MODES, 0, advanced=True)
        self.add_number("MIN_SECTOR_CELLS", "Minimum number of cells for a "
                        "wall (sector) to be valid", 5, 2, integer=True,
                        advanced=True)
        self.add_number("MIN_RADIUS", "Ignore cells closer to the nadir than "
                        "(map units, 0 = one cell)", 0.0, 0.0, advanced=True)
        self.add_number("NADIR_TOLERANCE", "Nadir: cells up to this much "
                        "above the lowest cell also form the nadir (z units)",
                        0.0, 0.0, advanced=True)

    def add_doline_outputs(self):
        self.add_sink("AXES", "Doline axes (major / minor)", SRC_VECTOR_LINE,
                      optional=True, default_on=True)
        self.add_sink("NADIRS", "Doline nadirs (lowest points)",
                      SRC_VECTOR_POINT, optional=True, default_on=True)
        self.add_sink("OFFSETS", "Nadir displacement (centre → nadir)",
                      SRC_VECTOR_LINE, optional=True, default_on=True)
        self.add_sink("SECTORS", "Wall slopes by azimuth sector",
                      SRC_VECTOR_LINE, optional=True, default_on=False)
        self.add_file_out("PLOT", "Rose diagrams (PNG)", "PNG files (*.png)")
        self.add_file_out("SECTOR_CSV", "Sector slopes table (CSV)",
                          "CSV files (*.csv)")

    def morph_params(self, parameters, context, cs):
        width = SECTOR_WIDTHS[self.parameterAsEnum(parameters, "SECTOR_WIDTH",
                                                   context)]
        min_r = self.parameterAsDouble(parameters, "MIN_RADIUS", context)
        return {
            "sector_width": width,
            "rel_threshold": self.parameterAsDouble(parameters,
                                                    "REL_THRESHOLD", context),
            "k_sigma": self.parameterAsDouble(parameters, "K_SIGMA", context),
            "use_se": self.parameterAsEnum(parameters, "SIGMA_MODE",
                                           context) == 0,
            "min_cells": self.parameterAsInt(parameters, "MIN_SECTOR_CELLS",
                                             context),
            "min_radius": min_r if min_r > 0 else cs,
            "nadir_tolerance": self.parameterAsDouble(
                parameters, "NADIR_TOLERANCE", context),
        }

    @staticmethod
    def require_projected(crs):
        if crs is not None and crs.isValid() and crs.isGeographic():
            raise QgsProcessingException(
                "Doline morphometry needs a DEM in a projected CRS (lengths "
                "and slopes in metres). Reproject the DEM first.")

    def open_outputs(self, parameters, context, crs, poly_fields):
        out = {}
        out["poly"] = self.sink(parameters, "OUTPUT", context, poly_fields,
                                Qgis.WkbType.MultiPolygon, crs)
        for name, spec, wkb in (
                ("AXES", AXIS_FIELDS, Qgis.WkbType.LineString),
                ("NADIRS", NADIR_FIELDS, Qgis.WkbType.Point),
                ("OFFSETS", OFFSET_FIELDS, Qgis.WkbType.LineString),
                ("SECTORS", SECTOR_FIELDS, Qgis.WkbType.LineString)):
            fields = make_fields(spec)
            out[name] = self.sink(parameters, name, context, fields, wkb,
                                  crs) + (fields,)
        self._collect = {"fer_az": [], "off_az": [], "asym_az": [],
                         "ns": []}
        self._csv = OrderedDict((k, []) for k in (
            "doline", "azimuth", "n_cells", "slope", "slope_sd", "opp_az",
            "opp_slope", "d_slope", "rel_pct", "sigma_d", "z_score", "valid",
            "sig"))
        return out

    def emit(self, out, did, head_values, poly_fields, geom, att, geo):
        """Write one doline to every requested output."""
        sink, _ = out["poly"]
        f = QgsFeature(poly_fields)
        f.setGeometry(geom)
        f.setAttributes(head_values + _values(MORPH_FIELDS, att))
        sink.addFeature(f)

        asink, _, afields = out["AXES"]
        if asink is not None:
            for method, key, axis, length, azv in (
                    ("feret", "feret_major", "major", att["fer_len"],
                     att["fer_az"]),
                    ("feret", "feret_minor", "minor", att["fer_wid"],
                     att["fer_waz"]),
                    ("ellipse", "ellipse_major", "major", att["ell_maj"],
                     att["ell_az"]),
                    ("ellipse", "ellipse_minor", "minor", att["ell_min"],
                     (att["ell_az"] + 90.0) % 180.0)):
                seg = geo.get(key)
                if seg is None:
                    continue
                asink.addFeature(_line(afields, seg[0], seg[1], [
                    did, method, axis, py_value(length, "double"),
                    py_value(azv, "double")]))
        nsink, _, nfields = out["NADIRS"]
        if nsink is not None:
            nsink.addFeature(point_feature(
                nfields, att["nadir_x"], att["nadir_y"],
                [did] + _values(NADIR_FIELDS[1:], {
                    "z": att["z_nadir"], "depth": att["depth"],
                    "off_dist": att["off_dist"], "off_az": att["off_az"],
                    "off_rel": att["off_rel"]})))
        osink, _, ofields = out["OFFSETS"]
        if osink is not None and att["off_dist"] > 0:
            osink.addFeature(_line(
                ofields, (att["cent_x"], att["cent_y"]),
                (att["nadir_x"], att["nadir_y"]),
                [did] + _values(OFFSET_FIELDS[1:], att)))
        sec = geo["sectors"]
        ssink, _, sfields = out["SECTORS"]
        for k in range(len(sec["az"])):
            mean_k = sec["mean"][k]
            steeper = bool(sec["sig"][k]) and mean_k > sec["opp_mean"][k]
            vals = [did, float(sec["az"][k]), int(sec["n"][k]), mean_k,
                    sec["std"][k], float(sec["opp_az"][k]),
                    sec["opp_mean"][k], sec["diff"][k], sec["rel"][k],
                    sec["sigma"][k], sec["z"][k], int(sec["valid"][k]),
                    int(sec["sig"][k])]
            for key, v in zip(self._csv.keys(), vals):
                self._csv[key].append(v)
            ray = sec["ray"][k]
            if ssink is None or not np.isfinite(ray) or sec["n"][k] == 0:
                continue
            a = math.radians(sec["az"][k])
            x, y = att["nadir_x"], att["nadir_y"]
            ssink.addFeature(_line(
                sfields, (x, y), (x + ray * math.sin(a), y + ray * math.cos(a)),
                [py_value(v, kind) for v, (_, kind) in zip(
                    vals + [int(steeper), ray], SECTOR_FIELDS)]))
        self._collect["fer_az"].append(att["fer_az"])
        self._collect["off_az"].append(att["off_az"] if att["off_rel"] >= 0.1
                                       else None)
        self._collect["asym_az"].append(att["vec_az"] if att["n_sig"] > 0
                                        else None)
        self._collect["ns"].append(att["ns_steeper"] if att["ns_valid"]
                                   else "")

    def finish(self, parameters, context, out, results):
        results["OUTPUT"] = out["poly"][1]
        for name in ("AXES", "NADIRS", "OFFSETS", "SECTORS"):
            if out[name][0] is not None:
                results[name] = out[name][1]
        csv_path = self.file_path(parameters, "SECTOR_CSV", context)
        if csv_path:
            write_csv(csv_path, self._csv)
            results["SECTOR_CSV"] = csv_path
        plot = self.file_path(parameters, "PLOT", context)
        if plot:
            from matplotlib.figure import Figure
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            fig = Figure(figsize=(13.0, 4.8), dpi=120)
            FigureCanvasAgg(fig)
            c = self._collect
            rose(fig.add_subplot(1, 3, 1, projection="polar"), c["fer_az"],
                 True, "Major axis azimuth", "tab:blue")
            rose(fig.add_subplot(1, 3, 2, projection="polar"), c["off_az"],
                 False, "Nadir displacement\n(off_rel ≥ 0.1)", "tab:orange")
            rose(fig.add_subplot(1, 3, 3, projection="polar"), c["asym_az"],
                 False, "Steeper walls (vec_az, dolines with\n"
                 "≥ 1 significant opposite pair)", "tab:red")
            n_n = sum(1 for v in c["ns"] if v == "N")
            n_s = sum(1 for v in c["ns"] if v == "S")
            fig.suptitle("{} dolines – N wall steeper: {}, S wall steeper: "
                         "{} (valid N/S pairs: {})".format(
                             len(c["fer_az"]), n_n, n_s,
                             sum(1 for v in c["ns"] if v)), fontsize=11)
            save_figure(fig, plot)
            results["PLOT"] = plot
        return results


class DetectDolines(DolineBase):
    NAME = "dolines"
    FOOTER = plugin_footer("sink filling")
    DISPLAY = "Detect dolines and measure their morphometry"
    TAGS = ("karst,doline,dolines,sinkhole,depression,closed depression,"
            "uvala,nadir,asymmetry,morphometry,axes,feret")
    HELP = (
        "<p>Finds dolines (closed depressions) in a DEM and measures, for "
        "each one: (1) its outline, area and depth; (2) the major and minor "
        "axes and their azimuths (shape asymmetry); (3) the nadir (lowest "
        "point) and its displacement from the geometric centre (distance "
        "and direction); (4) the slopes of opposite walls along every "
        "diameter (sectors around the nadir) and whether they differ "
        "significantly, including north versus south walls.</p>"
        "<p><b>Detection.</b> The DEM is sink-filled; a doline is a "
        "connected area lying below the level at which it would overflow "
        "(spill level). Its outline is the closed contour at the spill level "
        "minus the <i>rim tolerance</i> (interpolated, sub-cell accuracy). "
        "The rim tolerance keeps DEM noise on flat ground around the rim "
        "from joining the doline: use about 2–3 × the vertical noise of the "
        "DEM (0.1 m suits LiDAR DEMs). Depressions shallower than the "
        "minimum depth or smaller than the minimum area are ignored, and by "
        "default those touching the DEM edge or NoData (incomplete).</p>"
        "<p><b>Nested dolines.</b> With <i>Split compound depressions</i>, "
        "a large depression containing several minima deeper than the "
        "minimum depth (an uvala) is divided into its nested dolines "
        "(h-minima + watershed); each nested doline is the closed "
        "depression below its own pour point. The compound depressions can "
        "be written to a separate layer.</p>" + TEST_HELP + FIELD_HELP +
        "<p><b>Study area (optional).</b> Limit the analysis to part of "
        "the DEM with an <i>extent</i> (type it, draw a rectangle on the "
        "map, use the map view, or take the extent of any layer) and/or "
        "<i>polygons</i> (any polygon layer, e.g. one you draw in a "
        "temporary scratch layer; tick <i>Selected features only</i> to use "
        "some of its polygons). With both, their intersection is used. Only "
        "the part of the DEM around the area is read, plus a margin so that "
        "dolines crossing the edge of the area keep their full outline "
        "(increase the margin for very large dolines). <i>Dolines on the "
        "edge of the study area</i> decides which are kept: centre inside "
        "(default: no doline is counted twice in adjacent areas), "
        "completely inside, or any part inside.</p>"
        "<p>Other outputs: axes as lines (Feret and equivalent ellipse), "
        "nadirs, centre → nadir displacement lines, one line per sector "
        "(from the nadir to the rim, with its slope statistics), a depth "
        "raster, rose diagrams and a CSV table of all sectors.</p>" + REFS)

    AREA_RULES = ["Keep if its centre is inside",
                  "Keep only if it is completely inside",
                  "Keep if any part of it is inside"]

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.addParameter(QgsProcessingParameterExtent(
            "EXTENT", "Study area: extent", None, True))
        self.add_source("AREA", "Study area: polygons",
                        [SRC_POLYGON])
        self.add_enum("AREA_RULE", "Dolines on the edge of the study area",
                      self.AREA_RULES, 0)
        self.add_number("AREA_MARGIN", "Study area: margin of DEM read around "
                        "it (map units)", 500.0, 0.0, advanced=True)
        self.add_number("MIN_DEPTH", "Minimum depth (z units)", 1.0, 0.0)
        self.add_number("MIN_AREA", "Minimum area (map units², 0 = 10 "
                        "cells)", 0.0, 0.0)
        self.add_number("MAX_AREA", "Maximum area (map units², 0 = no "
                        "limit)", 0.0, 0.0)
        self.add_number("RIM_TOLERANCE", "Rim tolerance: outline this much "
                        "below the spill level (z units)", 0.1, 0.0)
        self.add_bool("SPLIT", "Split compound depressions into nested "
                      "dolines", False)
        self.add_bool("EXCLUDE_EDGE", "Ignore depressions touching the DEM "
                      "edge or NoData", True, advanced=True)
        self.add_number("SMOOTH", "Smooth the DEM first: Gaussian σ (cells, "
                        "0 = no smoothing)", 0.0, 0.0, advanced=True)
        self.add_morph_params()
        self.add_sink("OUTPUT", "Dolines", SRC_POLYGON)
        self.add_doline_outputs()
        self.add_sink("COMPOUNDS", "Compound depressions (when splitting)",
                      SRC_POLYGON, optional=True, default_on=False)
        self.add_raster_out("DEPTH", "Doline depth raster", optional=True,
                            default_on=False)

    def study_area(self, parameters, context, feedback):
        """Study area (geometry in the DEM CRS) and DEM window, or Nones."""
        info = self._rasters.get("DEM")
        if info is None:
            raise QgsProcessingException("No DEM given.")
        crs = info.crs
        area = None
        rect = self.parameterAsExtent(parameters, "EXTENT", context, crs)
        if rect is not None and not rect.isNull() and not rect.isEmpty():
            area = QgsGeometry.fromRect(rect)
        source = self.parameterAsSource(parameters, "AREA", context)
        if source is not None:
            parts = [QgsGeometry(g) for _, g in
                     _iter_geometries(source, crs, context, feedback)
                     if g.type() == Qgis.GeometryType.Polygon]
            parts = [g if g.isGeosValid() else g.makeValid() for g in parts]
            if not parts:
                raise QgsProcessingException(
                    "The study area layer has no polygons{}.".format(
                        " (no features selected?)" if
                        source.featureCount() == 0 else ""))
            poly = QgsGeometry.unaryUnion(parts)
            area = poly if area is None else area.intersection(poly)
        if area is None:
            return None, None
        if area.isNull() or area.isEmpty() or area.area() <= 0:
            raise QgsProcessingException(
                "The study area is empty (do the extent and the polygons "
                "overlap?).")
        if not area.intersects(QgsGeometry.fromRect(info.extent)):
            raise QgsProcessingException(
                "The study area does not overlap the DEM (check the CRS of "
                "the extent / polygons).")
        box = area.boundingBox()
        box.grow(self.parameterAsDouble(parameters, "AREA_MARGIN", context))
        window = pixel_window(info, box)
        if window is None:
            raise QgsProcessingException(
                "The study area does not overlap the DEM.")
        feedback.pushInfo("Study area: {:.4g} km² ({}); DEM read on {} x {} "
                          "of {} x {} cells.".format(
                              area.area() / 1e6, "extent and polygons" if
                              rect is not None and not rect.isNull() and
                              source is not None else
                              ("polygons" if source is not None else
                               "extent"),
                              window[1], window[2], info.width, info.height))
        return area, window

    def _execute(self, parameters, context, feedback):
        area, window = self.study_area(parameters, context, feedback)
        grid, crs = self.dem(parameters, context, feedback, window=window)
        self.require_projected(crs)
        cs = float(grid.cellsize)
        keep = None
        if area is not None:
            engine = QgsGeometry.createGeometryEngine(area.constGet())
            engine.prepareGeometry()
            abox = area.boundingBox()
            rule = self.parameterAsEnum(parameters, "AREA_RULE", context)

            def _keep(geom):
                if not abox.intersects(geom.boundingBox()):
                    return False
                if rule == 1:
                    return engine.contains(geom.constGet())
                if rule == 2:
                    return engine.intersects(geom.constGet())
                c = geom.centroid()
                return not c.isNull() and engine.intersects(c.constGet())
            keep = _keep
        n_outside = 0
        min_depth = self.parameterAsDouble(parameters, "MIN_DEPTH", context)
        min_area = self.parameterAsDouble(parameters, "MIN_AREA", context)
        max_area = self.parameterAsDouble(parameters, "MAX_AREA", context)
        tol = self.parameterAsDouble(parameters, "RIM_TOLERANCE", context)
        split = self.parameterAsBool(parameters, "SPLIT", context)
        sigma = self.parameterAsDouble(parameters, "SMOOTH", context)
        params = self.morph_params(parameters, context, cs)
        min_cells = int(math.ceil(min_area / cs ** 2)) if min_area > 0 \
            else 10
        max_cells = int(math.floor(max_area / cs ** 2)) if max_area > 0 \
            else 0

        z = np.asarray(grid.z, np.float64)
        work = grid
        if sigma > 0:
            self.check(feedback, 2, "Smoothing the DEM (σ = {:g} cells)..."
                       .format(sigma))
            z = karst.smooth_dem(z, sigma)
            work = grid.duplicate_with_new_data(z.astype(np.float32))
            z = np.asarray(work.z, np.float64)
        self.check(feedback, 5, "Filling sinks...")
        filled = np.asarray(flow_utils.fillsinks(work, None, True).z,
                            np.float64)
        self.check(feedback, 15, "Finding closed depressions...")
        lab, recs = karst.find_depressions(
            z, filled, min_depth, min_cells, max_cells,
            self.parameterAsBool(parameters, "EXCLUDE_EDGE", context), tol)
        feedback.pushInfo("{} closed depression(s) deeper than {:g} and "
                          "larger than {} cells.".format(len(recs), min_depth,
                                                         min_cells))
        head = [("id", "int"), ("compound", "int"), ("n_nested", "int")]
        poly_fields = make_fields(head + MORPH_FIELDS)
        out = self.open_outputs(parameters, context, crs, poly_fields)
        csink, cdest = self.sink(parameters, "COMPOUNDS", context,
                                 make_fields(COMPOUND_FIELDS),
                                 Qgis.WkbType.MultiPolygon, crs)
        cfields = make_fields(COMPOUND_FIELDS)
        want_depth = self.out_path(parameters, "DEPTH", context) is not None
        depth_raster = np.full(z.shape, np.nan, np.float32) \
            if want_depth else None

        from scipy import ndimage
        slices = ndimage.find_objects(lab)
        n_out = 0
        n_compound = 0
        for k, rec in enumerate(recs):
            self.check(feedback, 20 + 75 * k / max(len(recs), 1))
            sl = slices[rec["label"] - 1]
            if keep is not None:
                t = grid.transform
                rb = QgsRectangle(t.c + sl[1].start * cs,
                                  t.f - sl[0].stop * cs,
                                  t.c + sl[1].stop * cs,
                                  t.f - sl[0].start * cs)
                if not abox.intersects(rb):
                    n_outside += 1
                    continue
            r0, r1, c0, c1, x0, y0 = _crop_window(
                grid, sl[0].start, sl[0].stop, sl[1].start, sl[1].stop)
            zc = z[r0:r1, c0:c1]
            member = lab[r0:r1, c0:c1] == rec["label"]
            items = None
            if split:
                parts = karst.split_compound(zc, member, rec["spill"],
                                             max(min_depth, karst.DEPTH_EPS))
                if parts:
                    items = []
                    for m, pour in parts:
                        m = karst.trim_member(zc, m, pour, tol)
                        if m.sum() < min_cells:
                            continue
                        if pour - float(np.nanmin(np.where(m, zc, np.nan))) \
                                < min_depth:
                            continue
                        items.append((m, pour))
                    if len(items) >= 2:
                        n_compound += 1
                        write_compound = csink is not None
                        if write_compound:
                            shp = karst.contour_outline(
                                karst.doline_field(zc, member,
                                                   rec["spill"] - tol),
                                x0 - cs, y0 + cs, cs, 1e-7) or \
                                karst.pixel_outline(member, x0, y0, cs)
                            mom = karst.shape_moments(shp) if shp else None
                            cgeom = _mp_from_shape(shp)
                        if write_compound and (keep is None or
                                               keep(cgeom)):
                            f = QgsFeature(cfields)
                            f.setGeometry(cgeom)
                            f.setAttributes(_values(COMPOUND_FIELDS, {
                                "compound": n_compound,
                                "n_nested": len(items),
                                "z_rim": rec["spill"], "z_min": rec["zmin"],
                                "depth": rec["depth"],
                                "area": mom["area"] if mom else None}))
                            csink.addFeature(f)
                    else:
                        items = None
            if items is None:
                items = [(karst.trim_member(zc, member, rec["spill"], tol),
                          rec["spill"])]
                comp_id, n_nested = None, 0
            else:
                comp_id, n_nested = n_compound, len(items)
            for m, level in items:
                if not m.any():
                    continue
                shp = karst.contour_outline(
                    karst.doline_field(zc, m, level - tol),
                    x0 - cs, y0 + cs, cs, 1e-7)
                if not shp or karst.shape_moments(shp) is None:
                    shp = karst.pixel_outline(m, x0, y0, cs)
                geom = _mp_from_shape(shp)
                if keep is not None and not keep(geom):
                    n_outside += 1
                    continue
                att, geo = karst.morphometry(shp, zc, m, x0, y0, cs, level,
                                             params)
                if att is None:
                    continue
                rim = karst.sample_bilinear(
                    zc, x0, y0, cs, *karst.boundary_points(shp, cs / 2.0).T)
                att["z_rim_max"] = float(np.nanmax(rim)) if \
                    np.isfinite(rim).any() else None
                att["z_rim_mean"] = float(np.nanmean(rim)) if \
                    np.isfinite(rim).any() else None
                n_out += 1
                self.emit(out, n_out, [n_out, comp_id, n_nested],
                          poly_fields, geom, att, geo)
                if depth_raster is not None:
                    sub = depth_raster[r0:r1, c0:c1]
                    sub[m] = (level - zc[m]).astype(np.float32)
        feedback.pushInfo("{} doline(s) measured{}.".format(
            n_out, "" if not split else
            " ({} compound depression(s) split)".format(n_compound)))
        if keep is not None:
            feedback.pushInfo("{} depression(s) outside the study area "
                              "skipped ({}).".format(
                                  n_outside, self.AREA_RULES[rule].lower()))
        results = {}
        if csink is not None:
            results["COMPOUNDS"] = cdest
        if depth_raster is not None:
            self.write(results, parameters, context, "DEPTH", depth_raster,
                       grid, crs, feedback=feedback)
        return self.finish(parameters, context, out, results)


class DolineMorphometry(DolineBase):
    NAME = "dolinemorphometry"
    DISPLAY = "Doline morphometry (from outlines)"
    TAGS = ("karst,doline,dolines,sinkhole,depression,nadir,asymmetry,"
            "morphometry,axes,feret,mapped")
    HELP = (
        "<p>Measures dolines whose outlines you already have (e.g. mapped in "
        "the field or digitised on a hillshade): axes and their azimuths, "
        "the nadir and its displacement from the geometric centre, and the "
        "slopes of opposite walls. The attributes are the same as those of "
        "<i>Detect dolines</i>; the original attributes are kept.</p>"
        "<p>The rim level (<i>z_rim</i>, used for depth and volume) is the "
        "lowest DEM elevation along the outline; <i>z_rim_max</i> and "
        "<i>z_rim_mean</i> are the highest and mean elevations along it. "
        "Cells whose centre is inside the outline belong to the doline.</p>"
        + TEST_HELP + FIELD_HELP + REFS)

    def initAlgorithm(self, config=None):
        self.add_source("POLYGONS", "Doline outlines (polygons)",
                        [SRC_POLYGON], optional=False)
        self.add_dem()
        self.add_morph_params()
        self.add_sink("OUTPUT", "Dolines with morphometry", SRC_POLYGON)
        self.add_doline_outputs()

    def _execute(self, parameters, context, feedback):
        source = self.parameterAsSource(parameters, "POLYGONS", context)
        if source is None:
            raise QgsProcessingException("Invalid polygon layer.")
        grid, crs = self.dem(parameters, context, feedback)
        self.require_projected(crs)
        cs = float(grid.cellsize)
        params = self.morph_params(parameters, context, cs)
        z = np.asarray(grid.z, np.float64)
        names = {n for n, _ in MORPH_FIELDS} | {"doline_id"}
        src_fields = source.fields()
        keep_idx = [i for i in range(src_fields.count())
                    if src_fields.at(i).name().lower() not in names]
        poly_fields = QgsFields()
        poly_fields.append(QgsField("doline_id", QMetaType.Type.Int))
        for i in keep_idx:
            poly_fields.append(src_fields.at(i))
        for f in make_fields(MORPH_FIELDS):
            poly_fields.append(f)
        out = self.open_outputs(parameters, context, crs, poly_fields)
        xform = None
        if source.sourceCrs().isValid() and crs.isValid() and \
                source.sourceCrs() != crs:
            xform = QgsCoordinateTransform(source.sourceCrs(), crs,
                                           context.transformContext())
        t = grid.transform
        total = max(source.featureCount(), 1)
        n_out = 0
        skipped = 0
        for k, feat in enumerate(source.getFeatures()):
            self.check(feedback, 5 + 90 * k / total)
            geom = feat.geometry()
            if geom is None or geom.isEmpty():
                skipped += 1
                continue
            geom = QgsGeometry(geom)
            if xform is not None:
                geom.transform(xform)
            shape = _shape_from_geom(geom)
            if not shape or karst.shape_moments(shape) is None:
                skipped += 1
                continue
            allpts = np.vstack([p[0] for p in shape])
            c0 = int(math.floor((allpts[:, 0].min() - t.c) / t.a))
            c1 = int(math.ceil((allpts[:, 0].max() - t.c) / t.a))
            r0 = int(math.floor((allpts[:, 1].max() - t.f) / t.e))
            r1 = int(math.ceil((allpts[:, 1].min() - t.f) / t.e))
            if r1 <= 0 or c1 <= 0 or r0 >= z.shape[0] or c0 >= z.shape[1]:
                skipped += 1
                continue
            r0, r1, c0, c1, x0, y0 = _crop_window(grid, r0, r1 + 1, c0,
                                                  c1 + 1)
            zc = z[r0:r1, c0:c1]
            member = karst.shape_mask(shape, x0, y0, cs, *zc.shape) & \
                np.isfinite(zc)
            if member.sum() < 3:
                skipped += 1
                continue
            rim = karst.sample_bilinear(
                zc, x0, y0, cs, *karst.boundary_points(shape, cs / 2.0).T)
            if not np.isfinite(rim).any():
                skipped += 1
                continue
            att, geo = karst.morphometry(shape, zc, member, x0, y0, cs,
                                         float(np.nanmin(rim)), params)
            if att is None:
                skipped += 1
                continue
            att["z_rim_max"] = float(np.nanmax(rim))
            att["z_rim_mean"] = float(np.nanmean(rim))
            n_out += 1
            attrs = feat.attributes()
            geom.convertToMultiType()
            self.emit(out, n_out, [n_out] + [attrs[i] for i in keep_idx],
                      poly_fields, geom, att, geo)
        if skipped:
            feedback.pushWarning(
                "{} polygon(s) skipped (empty, outside the DEM, smaller than "
                "3 cells or without elevation data).".format(skipped))
        feedback.pushInfo("{} doline(s) measured.".format(n_out))
        return self.finish(parameters, context, out, {})


BAND_FIELDS = [
    ("band", "int"), ("lim_from", "double"), ("lim_to", "double"),
    ("n_dolines", "int"), ("n_valid", "int"), ("n_n_steep", "int"),
    ("n_s_steep", "int"), ("n_equal", "int"), ("pct_n", "double"),
    ("ci95_low", "double"), ("ci95_high", "double"), ("p_binom", "double"),
    ("n_sig_n", "int"), ("n_sig_s", "int"), ("pct_sig_n", "double"),
    ("pct_sig_s", "double"), ("mean_d_ns", "double"),
    ("median_dns", "double"),
]


class WallAsymmetryBands(TopoToolboxAlgorithm):
    NAME = "dolinewallbands"
    ICON = "doline.svg"
    FOOTER = plugin_footer()
    HELP_URL = PLUGIN_URL
    DISPLAY = "Doline wall asymmetry by bands (e.g. south to north)"
    GROUP_ID = "karst"
    TAGS = ("karst,doline,dolines,asymmetry,north,south,wall,slope,bands,"
            "sectors,proportion,aspect")
    HELP = (
        "<p>Divides the study area into parallel bands (by default 12 bands "
        "arranged from south to north) and computes, for each band, the "
        "proportion of dolines whose northern wall is steeper than the "
        "southern wall, considering only dolines with valid slope "
        "measurements for both walls.</p>"
        "<p>Input: the dolines produced by <i>Detect dolines</i> or "
        "<i>Doline morphometry</i> (fields <i>slp_n</i>, <i>slp_s</i>, "
        "<i>ns_valid</i>, <i>ns_sig</i>; other fields can be chosen). Each "
        "doline is placed in a band by its centroid.</p>"
        "<p>The bands cover the extent of the study area polygon, if given, "
        "otherwise the extent of the dolines. They are arranged along the "
        "<i>band direction</i> (0° = from south to north; 90° = from west to "
        "east) and have equal widths, or contain equal numbers of dolines "
        "(quantiles).</p>"
        "<p>Per band: <i>n_dolines</i>, <i>n_valid</i> (both walls valid), "
        "<i>n_n_steep / n_s_steep / n_equal</i>, <i>pct_n</i> = percentage "
        "of valid dolines with a steeper northern wall, its 95 % Wilson "
        "confidence interval (<i>ci95_low/high</i>) and the two-sided "
        "binomial test against 50 % (<i>p_binom</i>); <i>n_sig_n / "
        "n_sig_s</i> and <i>pct_sig_n / pct_sig_s</i>: dolines whose "
        "difference is also significant (relative difference and k·σ test "
        "of the morphometry tool); <i>mean_d_ns, median_dns</i>: slope(N) − "
        "slope(S) in degrees. <i>lim_from / lim_to</i> are the band limits along "
        "the band direction (for 0°: northing).</p>"
        "<p>Optional outputs: the dolines (centroids) with their band "
        "number, a plot of pct_n per band and the table as CSV.</p>"
        "<p>Wilson, E. B. (1927): Probable inference, the law of succession, "
        "and statistical inference. <i>J. Am. Stat. Assoc.</i> 22(158), "
        "209–212, doi:10.1080/01621459.1927.10502953.</p>")

    def initAlgorithm(self, config=None):
        self.add_source("DOLINES", "Dolines (with slp_n / slp_s fields)",
                        [Qgis.ProcessingSourceType.VectorAnyGeometry],
                        optional=False)
        for name, desc, default, optional in (
                ("N_FIELD", "Slope of the northern wall", "slp_n", False),
                ("S_FIELD", "Slope of the southern wall", "slp_s", False),
                ("VALID_FIELD", "Valid flag (1 = both walls valid)",
                 "ns_valid", True),
                ("SIG_FIELD", "Significance flag (1 = significant)",
                 "ns_sig", True)):
            p = QgsProcessingParameterField(
                name, desc, default, "DOLINES",
                Qgis.ProcessingFieldParameterDataType.Any, False, optional)
            self.addParameter(p)
        self.add_number("N_BANDS", "Number of bands", 12, 1, integer=True)
        self.add_number("DIRECTION", "Band direction (azimuth: 0 = bands from "
                        "south to north)", 0.0, 0.0, 180.0)
        self.add_enum("MODE", "Band widths", [
            "equal widths", "equal numbers of dolines (quantiles)"], 0)
        self.add_source("AREA", "Study area (polygons, optional)",
                        [SRC_POLYGON], optional=True)
        self.add_sink("OUTPUT", "Bands", SRC_POLYGON)
        self.add_sink("POINTS", "Dolines with band number (centroids)",
                      SRC_VECTOR_POINT, optional=True, default_on=False)
        self.add_file_out("PLOT", "Plot (PNG)", "PNG files (*.png)")
        self.add_file_out("PLOT_CSV", "Band table (CSV)", "CSV files (*.csv)")

    def canExecute(self):
        return True, ""

    def prepareAlgorithm(self, parameters, context, feedback):
        self._plan_output_folder(parameters, context, feedback)
        return True

    def _execute(self, parameters, context, feedback):
        source = self.parameterAsSource(parameters, "DOLINES", context)
        if source is None:
            raise QgsProcessingException("Invalid dolines layer.")
        crs = source.sourceCrs()
        fields = source.fields()

        def field(name):
            v = self.parameterAsString(parameters, name, context)
            if v and fields.indexOf(v) < 0:
                raise QgsProcessingException(
                    "Field '{}' not found in the dolines layer.".format(v))
            return fields.indexOf(v) if v else -1

        i_n, i_s = field("N_FIELD"), field("S_FIELD")
        if i_n < 0 or i_s < 0:
            raise QgsProcessingException("Choose the N and S slope fields.")
        i_v, i_g = field("VALID_FIELD"), field("SIG_FIELD")
        nb = self.parameterAsInt(parameters, "N_BANDS", context)
        az = math.radians(self.parameterAsDouble(parameters, "DIRECTION",
                                                 context))
        ux, uy = math.sin(az), math.cos(az)  # along the bands sequence
        vx, vy = uy, -ux                     # across

        def num(v):
            try:
                f = float(v)
            except (TypeError, ValueError):
                return float("nan")
            return f

        pts = []
        for feat in source.getFeatures():
            g = feat.geometry()
            if g is None or g.isEmpty():
                continue
            c = g.centroid() if g.type() != Qgis.GeometryType.Point else g
            if c is None or c.isEmpty():
                continue
            p = c.asPoint()
            a = feat.attributes()
            sn, ss = num(a[i_n]), num(a[i_s])
            valid = np.isfinite(sn) and np.isfinite(ss)
            if i_v >= 0:
                valid = valid and num(a[i_v]) == 1
            sig = i_g >= 0 and num(a[i_g]) == 1
            pts.append((p.x(), p.y(), sn, ss, valid, sig))
        if not pts:
            raise QgsProcessingException("The dolines layer has no features.")
        P = np.array([(x, y) for x, y, *_ in pts])
        s_along = P[:, 0] * ux + P[:, 1] * uy
        s_across = P[:, 0] * vx + P[:, 1] * vy

        area_geom = None
        asrc = self.parameterAsSource(parameters, "AREA", context)
        if asrc is not None:
            xf = None
            if asrc.sourceCrs().isValid() and crs.isValid() and \
                    asrc.sourceCrs() != crs:
                xf = QgsCoordinateTransform(asrc.sourceCrs(), crs,
                                            context.transformContext())
            geoms = []
            for f in asrc.getFeatures():
                g = QgsGeometry(f.geometry())
                if g.isEmpty():
                    continue
                if xf is not None:
                    g.transform(xf)
                geoms.append(g)
            if geoms:
                area_geom = QgsGeometry.unaryUnion(geoms)
        if area_geom is not None and not area_geom.isEmpty():
            verts = np.array([(v.x(), v.y()) for v in area_geom.vertices()])
            a_al = verts[:, 0] * ux + verts[:, 1] * uy
            a_ac = verts[:, 0] * vx + verts[:, 1] * vy
            lo, hi = float(a_al.min()), float(a_al.max())
            clo, chi = float(a_ac.min()), float(a_ac.max())
        else:
            lo, hi = float(s_along.min()), float(s_along.max())
            clo, chi = float(s_across.min()), float(s_across.max())
        if hi <= lo:
            hi = lo + 1.0
        if chi <= clo:
            chi = clo + 1.0
        if self.parameterAsEnum(parameters, "MODE", context) == 1:
            edges = np.quantile(s_along, np.linspace(0, 1, nb + 1))
            edges[0], edges[-1] = min(lo, edges[0]), max(hi, edges[-1])
        else:
            edges = np.linspace(lo, hi, nb + 1)
        band = karst.band_index(s_along, edges)

        rows = []
        valid = np.array([p[4] for p in pts])
        sig = np.array([p[5] for p in pts])
        dns = np.array([p[2] - p[3] for p in pts])
        for b in range(1, nb + 1):
            inb = band == b
            vb = inb & valid
            nv = int(vb.sum())
            n_n = int((vb & (dns > 0)).sum())
            n_s = int((vb & (dns < 0)).sum())
            lo_ci, hi_ci = karst.wilson_interval(n_n, nv)
            p_b = float("nan")
            if nv > 0:
                from scipy.stats import binomtest
                p_b = float(binomtest(n_n, nv, 0.5).pvalue)
            rows.append({
                "band": b, "lim_from": float(edges[b - 1]),
                "lim_to": float(edges[b]), "n_dolines": int(inb.sum()),
                "n_valid": nv, "n_n_steep": n_n, "n_s_steep": n_s,
                "n_equal": nv - n_n - n_s,
                "pct_n": 100.0 * n_n / nv if nv else None,
                "ci95_low": lo_ci if nv else None,
                "ci95_high": hi_ci if nv else None, "p_binom": p_b,
                "n_sig_n": int((vb & sig & (dns > 0)).sum()),
                "n_sig_s": int((vb & sig & (dns < 0)).sum()),
                "pct_sig_n": 100.0 * (vb & sig & (dns > 0)).sum() / nv
                if nv else None,
                "pct_sig_s": 100.0 * (vb & sig & (dns < 0)).sum() / nv
                if nv else None,
                "mean_d_ns": float(np.mean(dns[vb])) if nv else None,
                "median_dns": float(np.median(dns[vb])) if nv else None})

        bfields = make_fields(BAND_FIELDS)
        sink, dest = self.sink(parameters, "OUTPUT", context, bfields,
                               Qgis.WkbType.MultiPolygon, crs)
        for row in rows:
            a0, a1 = row["lim_from"], row["lim_to"]
            corners = [(a0, clo), (a1, clo), (a1, chi), (a0, chi),
                       (a0, clo)]
            ring = [QgsPointXY(s * ux + t * vx, s * uy + t * vy)
                    for s, t in corners]
            g = QgsGeometry.fromPolygonXY([ring])
            if area_geom is not None:
                g = g.intersection(area_geom)
            g.convertToMultiType()
            f = QgsFeature(bfields)
            f.setGeometry(g)
            f.setAttributes(_values(BAND_FIELDS, row))
            sink.addFeature(f)
        results = {"OUTPUT": dest}

        pfields = make_fields([("band", "int"), ("slp_n", "double"),
                               ("slp_s", "double"), ("d_ns", "double"),
                               ("valid", "int"), ("steeper", "string"),
                               ("sig", "int")])
        psink, pdest = self.sink(parameters, "POINTS", context, pfields,
                                 Qgis.WkbType.Point, crs)
        if psink is not None:
            for (x, y, sn, ss, v, sg), b, d in zip(pts, band, dns):
                st = ("N" if d > 0 else "S" if d < 0 else "=") if v else ""
                psink.addFeature(point_feature(pfields, x, y, [
                    int(b), py_value(sn, "double"), py_value(ss, "double"),
                    py_value(d, "double"), int(v), st, int(sg)]))
            results["POINTS"] = pdest

        csv_path = self.file_path(parameters, "PLOT_CSV", context)
        if csv_path:
            write_csv(csv_path, OrderedDict(
                (name, [r[name] for r in rows]) for name, _ in BAND_FIELDS))
            results["PLOT_CSV"] = csv_path
        plot = self.file_path(parameters, "PLOT", context)
        if plot:
            from .plotting import new_figure
            fig, ax = new_figure(9.0, 5.5)
            x = np.array([r["band"] for r in rows])
            y = np.array([np.nan if r["pct_n"] is None else r["pct_n"]
                          for r in rows])
            lo_e = np.array([np.nan if r["ci95_low"] is None else
                             r["ci95_low"] for r in rows])
            hi_e = np.array([np.nan if r["ci95_high"] is None else
                             r["ci95_high"] for r in rows])
            ax.fill_between(x, lo_e, hi_e, color="tab:blue", alpha=0.2,
                            label="95 % confidence interval (Wilson)")
            ax.plot(x, y, "o-", color="tab:blue",
                    label="dolines with steeper N wall (%)")
            ys = [np.nan if r["pct_sig_n"] is None else r["pct_sig_n"]
                  for r in rows]
            ax.plot(x, ys, "s--", color="tab:red", ms=4,
                    label="… significantly steeper N wall (%)")
            ax.axhline(50.0, color="0.4", lw=0.8, ls=":")
            for r in rows:
                ax.annotate("n={}".format(r["n_valid"]), (r["band"], 2),
                            ha="center", fontsize=7, color="0.3")
            ax.set_ylim(0, 100)
            ax.set_xticks(x)
            ax.set_xlabel("Band (1 = first along the direction {:g}°)"
                          .format(math.degrees(az)))
            ax.set_ylabel("% of dolines with valid N and S walls")
            ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13),
                      ncol=3, fontsize=8, frameon=False)
            save_figure(fig, plot)
            results["PLOT"] = plot
        return results


ALGORITHMS = [DetectDolines, DolineMorphometry, WallAsymmetryBands]
