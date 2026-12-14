# -*- coding: utf-8 -*-
"""River profile analysis: smoothing, knickpoints and profile plots."""

from collections import OrderedDict

import numpy as np

from qgis.core import Qgis, QgsProcessingException

from .base import TopoToolboxAlgorithm, SRC_POINT, SRC_LINE, SRC_VECTOR
from . import stream_common as sc
from .plotting import new_figure, save_figure
from ..io_utils import (ttb, make_fields, table_feature,
                        py_value)
from .. import flow_utils


class SmoothProfile(TopoToolboxAlgorithm):
    NAME = "smoothprofile"
    DISPLAY = "Smooth / condition river profiles"
    GROUP_ID = "profile"
    METHODS = ["quantcarve", "crs", "crslin", "imposemin"]
    TAGS = ("quantcarve,crs,crslin,imposemin,constrained regularized "
            "smoothing,quantile carving,longitudinal profile")
    HELP = (
        "<p>Smooths stream elevations so that they decrease downstream:</p>"
        "<ul><li><b>quantcarve</b> - quantile carving (<code>StreamObject."
        "quantcarve</code>): the profile follows the tau-quantile of the "
        "elevations,</li><li><b>crs</b> - constrained regularized smoothing "
        "with quantile regression (<code>StreamObject.crs</code>),</li>"
        "<li><b>crslin</b> - constrained regularized smoothing, least squares "
        "(<code>StreamObject.crslin</code>),</li><li><b>imposemin</b> - "
        "downstream minima imposition (<code>imposemin</code>).</li></ul>"
        "<p>quantcarve, crs and crslin solve an optimisation problem "
        "(clarabel) whose size grows with the number of stream nodes: use "
        "'keep k largest networks' or a higher threshold for big DEMs.</p>"
        "<p>Outputs the smoothed elevation as raster, stream nodes (z, zs, "
        "zs - z) and optionally lines, a smoothed DEM (streams burnt in) and "
        "a profile plot.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_stream_params(advanced_modifiers=False)
        self.add_enum("METHOD", "Method", [
            "quantcarve - quantile carving",
            "crs - constrained regularized smoothing (quantile)",
            "crslin - constrained regularized smoothing (least squares)",
            "imposemin - minima imposition"], 0)
        self.add_number("TAU", "Quantile tau (quantcarve, crs)", 0.5, 0.0,
                        1.0)
        self.add_number("K", "Stiffness K (crs, crslin)", 1.0, 0.0)
        self.add_number("MIN_GRADIENT", "Minimum downward gradient", 0.0,
                        0.0)
        self.add_bool("MONOTONIC", "Enforce monotonic profiles (crs, crslin;"
                      " off = mingradient NaN)", True, advanced=True)
        self.add_bool("FIXED_OUTLET", "Fix outlet elevations (quantcarve, "
                      "crs)", False, advanced=True)
        self.add_bool("ATTACH_HEADS", "Fix channel head elevations (crslin)",
                      False, advanced=True)
        self.add_bool("ATTACH_TO_MIN", "Do not exceed downstream minima "
                      "(crslin)", False, advanced=True)
        self.add_flow_params()
        self.add_raster_out("OUTPUT", "Smoothed stream elevation (raster)")
        self.add_sink("NODES", "Smoothed stream nodes", SRC_POINT,
                      optional=True, default_on=True)
        self.add_sink("LINES", "Smoothed stream lines", SRC_LINE,
                      optional=True, default_on=False)
        self.add_raster_out("DEM_OUT", "DEM with smoothed streams burnt in",
                            optional=True, default_on=False)
        self.add_file_out("PLOT", "Profile plot (PNG)", "PNG files (*.png)")

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        s, acc = self.stream(parameters, context, feedback, grid, crs, fd)
        method = self.METHODS[self.parameterAsEnum(parameters, "METHOD",
                                                   context)]
        tau = self.parameterAsDouble(parameters, "TAU", context)
        k = self.parameterAsDouble(parameters, "K", context)
        ming = self.parameterAsDouble(parameters, "MIN_GRADIENT", context)
        mono = self.parameterAsBool(parameters, "MONOTONIC", context)
        fixed = self.parameterAsBool(parameters, "FIXED_OUTLET", context)
        z = np.asarray(s.ezgetnal(grid), dtype=np.float64)
        if np.isnan(z).any():
            raise QgsProcessingException(
                "Stream nodes on NoData: use 'remove edge effects'.")
        self.check(feedback, 50, "Smoothing the profiles ({}, {} nodes)..."
                   .format(method, s.stream.size))
        if method == "quantcarve":
            zs = s.quantcarve(grid, tau=tau, mingradient=ming,
                              fixedoutlet=fixed)
        elif method == "crs":
            zs = s.crs(grid, tau=tau, k=k,
                       mingradient=ming if mono else np.nan,
                       fixedoutlet=fixed)
        elif method == "crslin":
            zs = s.crslin(grid, k=k, mingradient=ming if mono else np.nan,
                          attachheads=self.parameterAsBool(
                              parameters, "ATTACH_HEADS", context),
                          attachtomin=self.parameterAsBool(
                              parameters, "ATTACH_TO_MIN", context))
        else:
            zs = tt.imposemin(s, z.astype(np.float32), ming)
        zs = np.asarray(zs, dtype=np.float64).ravel()
        if zs.size != s.stream.size:
            raise QgsProcessingException(
                "The {} solver did not return a solution.".format(method))
        self.check(feedback, 75)
        nals = OrderedDict()
        nals["zs"] = zs
        nals["z"] = z
        nals["dz"] = zs - z
        nals["dist"] = np.asarray(s.distance(), np.float64)
        nals["network"] = np.asarray(s.conncomps(), np.float64)
        results = {}
        self.write(results, parameters, context, "OUTPUT",
                   flow_utils.nal_to_grid(s, zs), grid, crs)
        if self.out_path(parameters, "DEM_OUT", context):
            dem2 = np.asarray(grid.z, dtype=np.float32).copy()
            rows, cols = flow_utils.node_rows_cols(s)
            dem2[rows, cols] = zs.astype(np.float32)
            self.write(results, parameters, context, "DEM_OUT", dem2, grid,
                       crs)
        nsink, ndest = self.sink(parameters, "NODES", context,
                                 make_fields(sc.node_fields(nals)),
                                 Qgis.WkbType.Point, crs)
        if nsink is not None:
            sc.write_nodes(nsink, s, grid, nals, feedback)
            results["NODES"] = ndest
        lsink, ldest = self.sink(parameters, "LINES", context,
                                 make_fields(sc.line_fields(nals, "links")),
                                 Qgis.WkbType.LineString, crs)
        if lsink is not None:
            sc.write_lines(lsink, s, grid, nals, "links", feedback)
            results["LINES"] = ldest
        plot = self.file_path(parameters, "PLOT", context)
        if plot:
            fig, ax = new_figure()
            s.plotdz(z, ax=ax, color="0.6", linewidths=0.8, label="DEM")
            s.plotdz(zs, ax=ax, color="tab:blue", linewidths=1.2,
                     label=method)
            ax.set_xlabel("Distance from outlet (m)")
            ax.set_ylabel("Elevation")
            ax.legend()
            save_figure(fig, plot)
            results["PLOT"] = plot
        return results


class Knickpoints(TopoToolboxAlgorithm):
    NAME = "knickpointfinder"
    DISPLAY = "Knickpoint finder"
    GROUP_ID = "profile"
    TAGS = "knickpoints,knickzones,lower envelope,lowerenv,profile"
    HELP = (
        "<p>Finds knickpoints in river profiles "
        "(<code>StreamObject.knickpointfinder</code>, Stolle et al. 2019): "
        "nodes where the elevation deviates from a convex lower envelope by "
        "more than the tolerance (elevation units).</p><p>The nodes output "
        "contains the imposemin profile (zi) and the lower convex envelope "
        "(zle, <code>StreamObject.lowerenv</code>).</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_stream_params(advanced_modifiers=False)
        self.add_number("TOLERANCE", "Tolerance (elevation units)", 100.0,
                        0.0)
        self.add_number("ITERATIONS", "Maximum iterations (0 = number of "
                        "nodes)", 0, 0, integer=True, advanced=True)
        self.add_flow_params()
        self.add_sink("OUTPUT", "Knickpoints", SRC_POINT)
        self.add_sink("NODES", "Stream nodes with lower envelope",
                      SRC_POINT, optional=True, default_on=False)
        self.add_file_out("PLOT", "Profile plot with knickpoints (PNG)",
                          "PNG files (*.png)")

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        s, acc = self.stream(parameters, context, feedback, grid, crs, fd)
        tol = self.parameterAsDouble(parameters, "TOLERANCE", context)
        it = self.parameterAsInt(parameters, "ITERATIONS", context)
        self.check(feedback, 50, "Searching knickpoints...")
        kn = s.knickpointfinder(grid, tolerance=tol,
                                iterations=it if it > 0 else None)
        kn = np.asarray(kn, dtype=bool)
        z = np.asarray(s.ezgetnal(grid), dtype=np.float64)
        zi = np.asarray(tt.imposemin(s, z.astype(np.float32)),
                        dtype=np.float64)
        self.check(feedback, 70, "Computing the lower envelope...")
        zle = np.asarray(s.lowerenv(zi, kn), dtype=np.float64)
        nals = OrderedDict()
        nals["z"] = z
        nals["zi"] = zi
        nals["zle"] = zle
        nals["dz"] = zi - zle
        nals["dist"] = np.asarray(s.distance(), np.float64)
        nals["area"] = np.asarray(s.ezgetnal(acc), np.float64) * \
            grid.cellsize ** 2
        nals["network"] = np.asarray(s.conncomps(), np.float64)
        results = {}
        sink, dest = self.sink(parameters, "OUTPUT", context,
                               make_fields(sc.node_fields(nals)),
                               Qgis.WkbType.Point, crs)
        n = sc.write_nodes(sink, s, grid, nals, feedback, mask=kn)
        feedback.pushInfo("{} knickpoint(s).".format(n))
        results["OUTPUT"] = dest
        nsink, ndest = self.sink(parameters, "NODES", context,
                                 make_fields(sc.node_fields(nals)),
                                 Qgis.WkbType.Point, crs)
        if nsink is not None:
            sc.write_nodes(nsink, s, grid, nals, feedback)
            results["NODES"] = ndest
        plot = self.file_path(parameters, "PLOT", context)
        if plot:
            fig, ax = new_figure()
            d = nals["dist"]
            s.plotdz(z, ax=ax, color="0.6", linewidths=0.8)
            s.plotdz(zle, ax=ax, color="tab:green", linewidths=1.0)
            ax.scatter(d[kn], z[kn], s=25, color="tab:red", zorder=5,
                       label="knickpoints")
            ax.set_xlabel("Distance from outlet (m)")
            ax.set_ylabel("Elevation")
            ax.legend()
            save_figure(fig, plot)
            results["PLOT"] = plot
        return results


class LongProfile(TopoToolboxAlgorithm):
    NAME = "longprofile"
    DISPLAY = "Longitudinal river profile (plot and table)"
    GROUP_ID = "profile"
    TAGS = "plotdz,profile,longitudinal profile,chi plot"
    HELP = ("<p>Plots the longitudinal profiles of the stream network "
            "(<code>StreamObject.plotdz</code>) against the distance from the"
            " outlet or χ, and writes the node values to a table.</p><p>For "
            "a clear plot keep only the largest network or the trunk "
            "stream.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_stream_params()
        self.add_enum("XAXIS", "X axis", ["distance from the outlet",
                                          "chi"], 0)
        self.add_enum("DUNIT", "Distance unit", ["m", "km"], 0)
        self.add_number("A0", "Reference area A0 for chi (map units²)",
                        1e6, 0.0, advanced=True)
        self.add_number("MN", "m/n ratio for chi", 0.45, 0.0, advanced=True)
        self.add_flow_params()
        self.add_file_out("PLOT", "Profile plot (PNG)", "PNG files (*.png)",
                          optional=False)
        self.add_sink("TABLE", "Profile table", SRC_VECTOR, optional=True,
                      default_on=True)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        s, acc = self.stream(parameters, context, feedback, grid, crs, fd)
        dunit = ["m", "km"][self.parameterAsEnum(parameters, "DUNIT",
                                                 context)]
        use_chi = self.parameterAsEnum(parameters, "XAXIS", context) == 1
        nals = sc.compute_attrs(
            ["z", "dist", "chi", "area", "network"], s, grid, acc,
            a0=self.parameterAsDouble(parameters, "A0", context),
            mn=self.parameterAsDouble(parameters, "MN", context))
        results = {}
        plot = self.file_path(parameters, "PLOT", context)
        if plot:
            fig, ax = new_figure()
            if use_chi:
                s.plotdz(grid, distance=nals["chi"].copy(), ax=ax,
                         color="k")
                ax.set_xlabel("χ (m)")
            else:
                s.plotdz(grid, ax=ax, dunit=dunit, color="k")
                ax.set_xlabel("Distance from outlet ({})".format(dunit))
            ax.set_ylabel("Elevation")
            save_figure(fig, plot)
            results["PLOT"] = plot
        spec = [("node", "long"), ("x", "double"), ("y", "double"),
                ("dist", "double"), ("z", "double"), ("chi", "double"),
                ("area", "double"), ("network", "long"),
                ("receiver", "long")]
        fields = make_fields(spec)
        sink, dest = self.sink(parameters, "TABLE", context, fields,
                               Qgis.WkbType.NoGeometry, crs)
        if sink is not None:
            xs, ys = flow_utils.node_xy(s, grid)
            recv = flow_utils.receivers(s)
            factor = 1000.0 if dunit == "km" else 1.0
            order = np.lexsort((nals["dist"], nals["network"]))
            for i in order:
                sink.addFeature(table_feature(fields, [
                    int(i), float(xs[i]), float(ys[i]),
                    py_value(nals["dist"][i] / factor, "double"),
                    py_value(nals["z"][i], "double"),
                    py_value(nals["chi"][i], "double"),
                    py_value(nals["area"][i], "double"),
                    py_value(nals["network"][i], "long"),
                    int(recv[i])]))
            results["TABLE"] = dest
        return results


ALGORITHMS = [SmoothProfile, Knickpoints, LongProfile]
