# -*- coding: utf-8 -*-
"""Algorithms wrapping StreamObject methods."""

import numpy as np

from qgis.core import Qgis, QgsProcessingException

from .base import TopoToolboxAlgorithm, SRC_POINT, SRC_LINE
from . import stream_common as sc
from ..io_utils import make_fields, point_feature, py_value
from .. import flow_utils

SEGMENT_MODES = ["links", "edges"]
SEGMENT_LABELS = ["links (between confluences)", "single edges (cell to "
                  "cell, exact node values)"]
DEFAULT_ATTRS = ["strahler", "dist", "z", "area", "gradient", "network"]


def add_attr_params(alg, defaults=None, with_selection=True):
    if with_selection:
        defaults = DEFAULT_ATTRS if defaults is None else defaults
        alg.add_enum("ATTRIBUTES", "Attributes to compute", sc.ATTR_LABELS,
                     [sc.ATTR_KEYS.index(k) for k in defaults],
                     multiple=True, optional=True)
    alg.add_bool("IMPOSE", "Impose minimum gradient on elevations for "
                 "gradient / ksn (imposemin)", True, advanced=True)
    alg.add_number("THETA", "Reference concavity theta (ksn)", 0.45, 0.0,
                   advanced=True)
    alg.add_number("A0", "Reference area A0 for chi (map units²)", 1e6, 0.0,
                   advanced=True)
    alg.add_number("MN", "m/n ratio for chi", 0.45, 0.0, advanced=True)


def attr_options(alg, parameters, context):
    return dict(
        theta=alg.parameterAsDouble(parameters, "THETA", context),
        a0=alg.parameterAsDouble(parameters, "A0", context),
        mn=alg.parameterAsDouble(parameters, "MN", context),
        impose=alg.parameterAsBool(parameters, "IMPOSE", context))


class StreamNetwork(TopoToolboxAlgorithm):
    NAME = "streamnetwork"
    DISPLAY = "Extract stream network"
    GROUP_ID = "stream"
    TAGS = ("streams,rivers,channels,drainage network,strahler,ksn,chi,"
            "klargestconncomps,trunk,removeedgeeffects")
    HELP = (
        "<p>Extracts the stream network (<code>StreamObject</code>) from a "
        "DEM. Streams start where the upstream area exceeds the threshold, "
        "or at given channel heads, or follow a stream-pixel raster.</p>"
        "<p>Options apply StreamObject methods: <i>removeedgeeffects</i>, "
        "<i>klargestconncomps</i>, <i>upstreamto</i>, <i>downstreamto</i>, "
        "<i>trunk</i> and <i>clean</i>.</p><p>Each line carries the selected "
        "attributes. In <b>links</b> mode one line runs from a channel head "
        "or confluence to the next confluence or outlet; <i>_up/_down</i> "
        "fields hold the values at both ends and the other fields are "
        "aggregated (orders and network id: upstream value, area: maximum, "
        "others: mean). <b>Edges</b> mode writes one line per cell-to-cell "
        "connection.</p><p>Gradient and ksn use imposemin by default; chi "
        "uses A0 and m/n (advanced parameters).</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_stream_params()
        add_attr_params(self)
        self.add_enum("SEGMENTS", "Line segmentation", SEGMENT_LABELS, 0)
        self.add_flow_params()
        self.add_sink("OUTPUT", "Stream network", SRC_LINE)
        self.add_sink("NODES", "Stream nodes (points)", SRC_POINT,
                      optional=True, default_on=False)
        self.add_raster_out("RASTER", "Stream raster (1 = stream)",
                            optional=True, default_on=False)
        self.add_raster_out("FLOWACC", "Flow accumulation (cells)",
                            optional=True, default_on=False)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        self.check(feedback, 30)
        s, acc = self.stream(parameters, context, feedback, grid, crs, fd)
        self.check(feedback, 50, "Computing attributes...")
        sel = self.parameterAsEnums(parameters, "ATTRIBUTES", context)
        keys = [sc.ATTR_KEYS[i] for i in sel]
        nals = sc.compute_attrs(keys, s, grid, acc,
                                **attr_options(self, parameters, context))
        mode = SEGMENT_MODES[self.parameterAsEnum(parameters, "SEGMENTS",
                                                  context)]
        results = {}
        self.check(feedback, 70, "Writing lines...")
        sink, dest = self.sink(parameters, "OUTPUT", context,
                               make_fields(sc.line_fields(nals, mode)),
                               Qgis.WkbType.LineString, crs)
        n = sc.write_lines(sink, s, grid, nals, mode, feedback)
        feedback.pushInfo("{} line(s) written.".format(n))
        results["OUTPUT"] = dest
        nsink, ndest = self.sink(parameters, "NODES", context,
                                 make_fields(sc.node_fields(nals)),
                                 Qgis.WkbType.Point, crs)
        if nsink is not None:
            self.check(feedback, 85, "Writing nodes...")
            sc.write_nodes(nsink, s, grid, nals, feedback)
            results["NODES"] = ndest
        self.write(results, parameters, context, "RASTER",
                   np.asarray(s.gridmask, dtype=np.uint8), grid, crs)
        if self.out_path(parameters, "FLOWACC", context):
            a = np.asarray(acc.z, dtype=np.float32)
            a[np.isnan(grid.z)] = np.nan
            self.write(results, parameters, context, "FLOWACC", a, grid, crs)
        return results


class StreamPOI(TopoToolboxAlgorithm):
    NAME = "streampoi"
    DISPLAY = "Stream points of interest"
    GROUP_ID = "stream"
    TAGS = "channel heads,outlets,confluences,junctions"
    TYPES = ["channelheads", "outlets", "confluences", "bconfluences"]
    HELP = ("<p>Channel heads, outlets, confluences and the nodes just "
            "upstream of confluences (b-confluences) of a stream network "
            "(<code>StreamObject.streampoi</code>).</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_stream_params(advanced_modifiers=True)
        self.add_enum("TYPES", "Point types",
                      ["channel heads", "outlets", "confluences",
                       "b-confluences (upstream of confluences)"],
                      [0, 1, 2], multiple=True)
        self.add_flow_params()
        self.add_sink("OUTPUT", "Points of interest", SRC_POINT)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        s, acc = self.stream(parameters, context, feedback, grid, crs, fd)
        types = [self.TYPES[i] for i in
                 self.parameterAsEnums(parameters, "TYPES", context)]
        if not types:
            raise QgsProcessingException("Select at least one point type.")
        fields = make_fields([("type", "string"), ("node", "long"),
                              ("row", "int"), ("col", "int"),
                              ("z", "double"), ("area", "double"),
                              ("dist", "double")])
        sink, dest = self.sink(parameters, "OUTPUT", context, fields,
                               Qgis.WkbType.Point, crs)
        rows, cols = flow_utils.node_rows_cols(s)
        xs, ys = flow_utils.node_xy(s, grid)
        z = np.asarray(s.ezgetnal(grid), dtype=np.float64)
        area = np.asarray(s.ezgetnal(acc), np.float64) * grid.cellsize ** 2
        dist = np.asarray(s.distance(), np.float64)
        for t in types:
            idx = np.flatnonzero(s.streampoi(t))
            feedback.pushInfo("{}: {}".format(t, idx.size))
            for i in idx:
                sink.addFeature(point_feature(fields, xs[i], ys[i], [
                    t, int(i), int(rows[i]), int(cols[i]),
                    py_value(z[i], "double"), py_value(area[i], "double"),
                    py_value(dist[i], "double")]))
        return {"OUTPUT": dest}


class StreamToRaster(TopoToolboxAlgorithm):
    NAME = "streamtogrid"
    DISPLAY = "Stream attribute to raster"
    GROUP_ID = "stream"
    TAGS = "to_grid,rasterize,stream order raster"
    HELP = ("<p>Writes a stream attribute to a raster: stream cells carry "
            "the value, other cells are NoData (<code>StreamObject.to_grid"
            "</code>). Choose <i>mask</i> for a 1/0 stream raster.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_stream_params()
        self.add_enum("ATTRIBUTE", "Attribute",
                      ["mask (1 = stream, 0 = no stream)"] + sc.ATTR_LABELS,
                      1)
        add_attr_params(self, with_selection=False)
        self.add_flow_params()
        self.add_raster_out("OUTPUT", "Stream raster")

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        s, acc = self.stream(parameters, context, feedback, grid, crs, fd)
        choice = self.parameterAsEnum(parameters, "ATTRIBUTE", context)
        results = {}
        if choice == 0:
            mask = np.asarray(s.gridmask, dtype=np.uint8)
            mask = np.where(np.isnan(grid.z), 255, mask).astype(np.uint8)
            self.write(results, parameters, context, "OUTPUT", mask, grid,
                       crs, nodata=255)
            return results
        key = sc.ATTR_KEYS[choice - 1]
        nals = sc.compute_attrs([key], s, grid, acc,
                                **attr_options(self, parameters, context))
        out = flow_utils.nal_to_grid(s, nals[key])
        self.write(results, parameters, context, "OUTPUT", out, grid, crs)
        return results


class _StreamNalAlgorithm(TopoToolboxAlgorithm):
    """A stream attribute written as raster, nodes and lines."""

    GROUP_ID = "stream"
    MAIN = "z"
    EXTRA = ()

    def add_specific_params(self):
        pass

    def specific_nals(self, parameters, context, feedback, s, grid, acc,
                      crs):
        opts = (attr_options(self, parameters, context)
                if self.parameterDefinition("THETA") is not None else {})
        return sc.compute_attrs([self.MAIN] + list(self.EXTRA), s, grid, acc,
                                **opts)

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_stream_params()
        self.add_specific_params()
        self.add_flow_params()
        self.add_raster_out("OUTPUT", self.DISPLAY + " (raster)")
        self.add_sink("NODES", self.DISPLAY + " (stream nodes)", SRC_POINT,
                      optional=True, default_on=True)
        self.add_sink("LINES", self.DISPLAY + " (stream lines)", SRC_LINE,
                      optional=True, default_on=False)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        s, acc = self.stream(parameters, context, feedback, grid, crs, fd)
        self.check(feedback, 60, "Computing {}...".format(self.DISPLAY))
        nals = self.specific_nals(parameters, context, feedback, s, grid,
                                  acc, crs)
        results = {}
        main = list(nals.keys())[0]
        self.write(results, parameters, context, "OUTPUT",
                   flow_utils.nal_to_grid(s, nals[main]), grid, crs)
        nsink, ndest = self.sink(parameters, "NODES", context,
                                 make_fields(sc.node_fields(nals)),
                                 Qgis.WkbType.Point, crs)
        if nsink is not None:
            self.check(feedback, 80, "Writing nodes...")
            sc.write_nodes(nsink, s, grid, nals, feedback)
            results["NODES"] = ndest
        lsink, ldest = self.sink(parameters, "LINES", context,
                                 make_fields(sc.line_fields(nals, "links")),
                                 Qgis.WkbType.LineString, crs)
        if lsink is not None:
            self.check(feedback, 90, "Writing lines...")
            sc.write_lines(lsink, s, grid, nals, "links", feedback)
            results["LINES"] = ldest
        return results


class StreamOrder(_StreamNalAlgorithm):
    NAME = "streamorder"
    DISPLAY = "Stream order"
    TAGS = "strahler,shreve,order,magnitude"
    HELP = ("<p>Strahler or Shreve stream order "
            "(<code>StreamObject.streamorder</code>).</p>")

    def add_specific_params(self):
        self.add_enum("METHOD", "Method", ["Strahler", "Shreve"], 0)

    def specific_nals(self, parameters, context, feedback, s, grid, acc,
                      crs):
        key = ["strahler", "shreve"][self.parameterAsEnum(
            parameters, "METHOD", context)]
        return sc.compute_attrs([key], s, grid, acc)


class StreamDistance(_StreamNalAlgorithm):
    NAME = "streamdistance"
    DISPLAY = "Stream distance"
    TAGS = "distance,upstream distance,flow length,channel length"
    KINDS = ["dist", "dist_chmax", "dist_chmin", "node_to_node"]
    HELP = ("<p>Distances along the stream network "
            "(<code>StreamObject.distance</code>): from the outlet, maximum "
            "or minimum from a channel head, or node to node.</p>")

    def add_specific_params(self):
        self.add_enum("KIND", "Distance", [
            "from the outlet (upstream distance)",
            "maximum distance from a channel head",
            "minimum distance from a channel head",
            "node to node (to the downstream neighbour)"], 0)

    def specific_nals(self, parameters, context, feedback, s, grid, acc,
                      crs):
        key = self.KINDS[self.parameterAsEnum(parameters, "KIND", context)]
        if key == "node_to_node":
            from collections import OrderedDict
            return OrderedDict([("dist_n2n", np.asarray(
                s.distance("node_to_node"), np.float64))])
        return sc.compute_attrs([key], s, grid, acc)


class StreamGradient(_StreamNalAlgorithm):
    NAME = "streamgradient"
    DISPLAY = "Stream gradient"
    MAIN = "gradient"
    EXTRA = ("z", "dist")
    TAGS = "slope,channel slope,gradient"
    HELP = ("<p>Downstream gradient of each stream node "
            "(<code>StreamObject.gradient</code>). With <i>impose</i> the "
            "elevations are first made monotonically decreasing "
            "(imposemin), which avoids negative gradients.</p>")

    def add_specific_params(self):
        add_attr_params(self, with_selection=False)


class Ksn(_StreamNalAlgorithm):
    NAME = "ksn"
    DISPLAY = "Normalized steepness index (ksn)"
    MAIN = "ksn"
    EXTRA = ("gradient", "area", "z", "dist")
    TAGS = "ksn,steepness,tectonics,channel steepness"
    HELP = ("<p>Normalized channel steepness index ksn = S / A<sup>-θ</sup>"
            " (<code>StreamObject.ksn</code>), with S the stream gradient and "
            "A the upstream area in map units². With <i>impose</i> "
            "(default) the elevations are made monotonic first.</p>"
            "<p>ksn is noisy at the node level: look at the link averages "
            "(lines output) or smooth the profile first.</p>")

    def add_specific_params(self):
        add_attr_params(self, with_selection=False)


class ChiTransform(_StreamNalAlgorithm):
    NAME = "chitransform"
    DISPLAY = "Chi transform"
    MAIN = "chi"
    TAGS = "chi,integral approach,knickpoints,divide migration"
    HELP = ("<p>Chi transformation of the stream network "
            "(<code>StreamObject.chitransform</code>, Perron & Royden 2013)."
            "</p><p>χ = ∫ (A0/A)<sup>m/n</sup> dx from the outlet. With an "
            "erodibility raster K the result is the response time "
            "∫ 1/(K A<sup>m</sup>) dx (n = 1).</p><p>Optionally writes a "
            "χ-elevation plot (PNG).</p>")

    def add_specific_params(self):
        self.add_number("A0", "Reference area A0 (map units²)", 1e6, 0.0)
        self.add_number("MN", "m/n ratio (concavity)", 0.45, 0.0)
        self.add_raster("K_RASTER", "Erodibility K raster (optional, gives "
                        "response time)", optional=True, advanced=True)
        self.add_file_out("PLOT", "Chi plot (PNG)", "PNG files (*.png)")
        self.add_file_out("PLOT_CSV", "Plot data (CSV)", "CSV files (*.csv)")

    def specific_nals(self, parameters, context, feedback, s, grid, acc,
                      crs):
        k = self.aux("K_RASTER", parameters, context, feedback, grid, crs)
        kgrid = None
        if k is not None:
            if np.any(~np.isfinite(s.ezgetnal(k)) | (s.ezgetnal(k) <= 0)):
                raise QgsProcessingException(
                    "The K raster must be positive on every stream cell.")
            kgrid = grid.duplicate_with_new_data(k.astype(np.float64))
        nals = sc.compute_attrs(
            ["chi", "z", "area", "dist", "network"], s, grid, acc,
            a0=self.parameterAsDouble(parameters, "A0", context),
            mn=self.parameterAsDouble(parameters, "MN", context),
            k_grid=kgrid)
        csv_path = self.file_path(parameters, "PLOT_CSV", context)
        if csv_path:
            from collections import OrderedDict
            from .plotting import write_csv, node_columns
            write_csv(csv_path, node_columns(s, grid, OrderedDict([
                ("network", nals["network"]), ("dist", nals["dist"]),
                ("chi", nals["chi"]), ("z", nals["z"]),
                ("area", nals["area"])])))
            self._plot_csv = csv_path
        plot = self.file_path(parameters, "PLOT", context)
        if plot:
            from .plotting import new_figure, save_figure
            fig, ax = new_figure()
            s.plotdz(grid, distance=nals["chi"], ax=ax, dunit="m",
                     color="k")
            ax.set_xlabel("χ (m)" if kgrid is None else "response time")
            ax.set_ylabel("Elevation")
            ax.set_title("χ plot")
            save_figure(fig, plot)
            self._plot = plot
        return nals

    def _execute(self, parameters, context, feedback):
        self._plot = None
        self._plot_csv = None
        results = super()._execute(parameters, context, feedback)
        if self._plot:
            results["PLOT"] = self._plot
        if self._plot_csv:
            results["PLOT_CSV"] = self._plot_csv
        return results


class ConnComps(_StreamNalAlgorithm):
    NAME = "conncomps"
    DISPLAY = "Connected stream networks"
    MAIN = "network"
    TAGS = "connected components,networks,basins"
    HELP = ("<p>Labels each connected stream network (one per outlet, "
            "<code>StreamObject.conncomps</code>).</p>")


ALGORITHMS = [StreamNetwork, StreamPOI, StreamToRaster, StreamOrder,
              StreamDistance, StreamGradient, Ksn, ChiTransform, ConnComps]
