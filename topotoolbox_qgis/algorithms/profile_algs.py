# -*- coding: utf-8 -*-
"""River profile analysis: smoothing, knickpoints and profile plots."""

from collections import OrderedDict

import numpy as np

from qgis.core import Qgis, QgsProcessingException

from .base import (TopoToolboxAlgorithm, SRC_POINT, SRC_LINE, SRC_VECTOR,
                   plugin_footer, PLUGIN_URL)
from . import stream_common as sc
from .plotting import new_figure, save_figure, write_csv, node_columns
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
        self.add_file_out("PLOT_CSV", "Plot data (CSV)", "CSV files (*.csv)")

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
        csv_path = self.file_path(parameters, "PLOT_CSV", context)
        if csv_path:
            write_csv(csv_path, node_columns(s, grid, OrderedDict([
                ("network", nals["network"]), ("dist", nals["dist"]),
                ("z", z), ("zs", zs), ("dz", zs - z)])))
            results["PLOT_CSV"] = csv_path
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
    DISPLAY = "Knickpoint finder (lower envelope, TopoToolbox)"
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
        self.add_file_out("PLOT_CSV", "Plot data (CSV)", "CSV files (*.csv)")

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
        csv_path = self.file_path(parameters, "PLOT_CSV", context)
        if csv_path:
            cols = OrderedDict([("network", nals["network"]),
                                ("dist", nals["dist"]), ("z", z),
                                ("zi", zi), ("zle", zle),
                                ("knickpoint", kn.astype(np.int64))])
            write_csv(csv_path, node_columns(s, grid, cols))
            results["PLOT_CSV"] = csv_path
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
        self.add_file_out("PLOT_CSV", "Plot data (CSV)", "CSV files (*.csv)")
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
        csv_path = self.file_path(parameters, "PLOT_CSV", context)
        if csv_path:
            factor = 1000.0 if dunit == "km" else 1.0
            write_csv(csv_path, node_columns(s, grid, OrderedDict([
                ("network", nals["network"]),
                ("dist", nals["dist"]),
                ("dist_" + dunit, nals["dist"] / factor),
                ("chi", nals["chi"]), ("z", nals["z"]),
                ("area", nals["area"])])))
            results["PLOT_CSV"] = csv_path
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


class Knickzones(TopoToolboxAlgorithm):
    NAME = "knickzones"
    ICON = "knickzone.svg"
    FOOTER = plugin_footer("flow routing, the stream network and the χ "
                           "transform")
    HELP_URL = PLUGIN_URL
    DISPLAY = "Knickpoints and knickzones (χ–ksn, total variation)"
    GROUP_ID = "profile"
    TAGS = ("knickpoints,knickzones,ksn,chi,steepness,total variation "
            "denoising,tvd,kz-picker,segmentation,hanging valley")
    HELP = (
        "<p>Finds knickzones (reaches steeper than their surroundings) and "
        "their knickpoints (the lip, i.e. the top of the steep reach) in "
        "χ–elevation space, and measures their size.</p>"
        "<p><b>Method.</b> The network is split into rivers (from each "
        "channel head down to the junction with a larger river). Along each "
        "river the elevation (with minima imposed downstream) is resampled "
        "at regular χ intervals and the steepness ksn = dz/dχ is denoised "
        "with exact 1-D Total Variation Denoising (Condat 2013), which keeps "
        "sharp changes of ksn and removes DEM noise (segmentation approach "
        "of Gailleton et al. 2019). The <b>background ksn</b> is a running "
        "median over a long window along the river. A <b>knickzone</b> is a "
        "continuous reach where the denoised ksn exceeds the background.</p>"
        "<p><b>Excess height</b> (m) = ∫(ksn − ksn_bg) dχ: the elevation "
        "drop of the knickzone beyond what the background steepness would "
        "produce. Only knickzones with an excess height above the minimum "
        "are kept. Steep reaches starting at a channel head (steep "
        "headwaters) are ignored within the given buffer.</p>"
        "<p><b>Parameters.</b> <i>Smoothing</i>: λ = factor × noise of ksn "
        "(estimated from the data); larger = fewer, larger knickzones. "
        "<i>Background window</i>: should be longer than the knickzones "
        "(default 100 cells). χ uses A0 = 1 m², so ksn has units "
        "m<sup>2θ</sup>.</p>"
        "<p>Outputs: knickpoints (lips), knickzones as lines, optionally all "
        "stream nodes with denoised and background ksn, and a plot of the "
        "longest river.</p>"
        "<p>Condat, L. (2013) IEEE Signal Processing Letters 20(11), "
        "1054–1057. Gailleton, B., Mudd, S. M., Clubb, F. J., Peifer, D. "
        "and Hurst, M. D. (2019) Earth Surface Dynamics 7, 211–230. Perron, "
        "J. T. and Royden, L. (2013) Earth Surface Processes and Landforms "
        "38, 570–576.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_stream_params()
        self.add_number("THETA", "Concavity θ (m/n) for χ", 0.45, 0.0)
        self.add_number("MIN_HEIGHT", "Minimum excess height of a "
                        "knickzone (m)", 10.0, 0.0)
        self.add_number("SMOOTHING", "Smoothing factor (λ = factor × "
                        "noise)", 4.0, 0.0)
        self.add_number("WINDOW", "Background window along the river "
                        "(map units, 0 = 100 cells)", 0.0, 0.0)
        self.add_number("HEAD_BUFFER", "Ignore knickzones whose lip is "
                        "closer to the channel head than (map units, "
                        "0 = 10 cells)", 0.0, 0.0, advanced=True)
        self.add_number("DCHI", "χ sampling interval (0 = median node "
                        "spacing)", 0.0, 0.0, advanced=True)
        self.add_flow_params()
        self.add_sink("OUTPUT", "Knickpoints (lips of knickzones)",
                      SRC_POINT)
        self.add_sink("ZONES", "Knickzones (lines)", SRC_LINE,
                      optional=True, default_on=True)
        self.add_sink("NODES", "Stream nodes with denoised ksn", SRC_POINT,
                      optional=True, default_on=False)
        self.add_file_out("PLOT", "Plot of the longest river (PNG)",
                          "PNG files (*.png)")
        self.add_file_out("PLOT_CSV", "Plot data (CSV)", "CSV files (*.csv)")

    ZONE_FIELDS = [("kz_id", "long"), ("river", "long"),
                   ("excess_h", "double"), ("drop", "double"),
                   ("length", "double"), ("ksn", "double"),
                   ("ksn_bg", "double"), ("z_lip", "double"),
                   ("z_base", "double"), ("chi_lip", "double"),
                   ("chi_base", "double"), ("dist_lip", "double"),
                   ("area_lip", "double"), ("dist_head", "double")]

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        from .. import knickzones as kzm
        from ..io_utils import point_feature, line_feature
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        s, acc = self.stream(parameters, context, feedback, grid, crs, fd)
        if s.stream.size < 3:
            raise QgsProcessingException("The stream network is too small.")
        theta = self.parameterAsDouble(parameters, "THETA", context)
        min_h = self.parameterAsDouble(parameters, "MIN_HEIGHT", context)
        factor = self.parameterAsDouble(parameters, "SMOOTHING", context)
        cs = float(grid.cellsize)
        window = self.parameterAsDouble(parameters, "WINDOW", context) or \
            100.0 * cs
        head_buffer = self.parameterAsDouble(parameters, "HEAD_BUFFER",
                                             context) or 10.0 * cs
        dchi = self.parameterAsDouble(parameters, "DCHI", context)

        self.check(feedback, 40, "Computing χ and stream attributes...")
        z = np.asarray(s.ezgetnal(grid), dtype=np.float64)
        z = np.asarray(tt.imposemin(s, z.astype(np.float32)),
                       dtype=np.float64)
        with np.errstate(divide="ignore", invalid="ignore"):
            chi = np.asarray(s.chitransform(acc, a0=1.0, mn=theta,
                                            correctcellsize=True),
                             dtype=np.float64)
        area = np.asarray(s.ezgetnal(acc), np.float64) * cs ** 2
        dist = np.asarray(s.distance(), np.float64)
        source = np.asarray(s.source)
        target = np.asarray(s.target)
        rivers = kzm.split_rivers(source, target, s.stream.size, area)
        if dchi <= 0:
            dchi = kzm.median_spacing(source, target, chi)
        if not dchi > 0:
            raise QgsProcessingException("Could not determine the χ "
                                         "sampling interval.")
        noise = kzm.noise_level(rivers, chi, z, dchi)
        lam = factor * noise
        feedback.pushInfo(
            "{} rivers, χ interval {:.4g}, ksn noise {:.4g}, λ = {:.4g}, "
            "background window {:g}, head buffer {:g}.".format(
                len(rivers), dchi, noise, lam, window, head_buffer))

        def check(fraction):
            self.check(feedback, 50 + 30 * fraction)

        self.check(feedback, 50, "Denoising ksn and detecting knickzones...")
        zones, ksn_node, bg_node = kzm.detect(
            rivers, chi, z, dist, dchi, lam, window, min_h, head_buffer, cs,
            check)
        zones.sort(key=lambda zd: -zd["excess_h"])
        feedback.pushInfo("{} knickzone(s) with an excess height of at "
                          "least {:g} m.".format(len(zones), min_h))

        self.check(feedback, 82, "Writing outputs...")
        xs, ys = flow_utils.node_xy(s, grid)
        fields = make_fields(self.ZONE_FIELDS)

        def values(i, zd):
            lip, base = zd["lip"], zd["base"]
            return [i + 1, int(zd["river"]) + 1, zd["excess_h"], zd["drop"],
                    zd["length"], zd["ksn"], zd["ksn_bg"], float(z[lip]),
                    float(z[base]), float(chi[lip]), float(chi[base]),
                    float(dist[lip]), float(area[lip]), zd["dist_head"]]

        results = {}
        sink, dest = self.sink(parameters, "OUTPUT", context, fields,
                               Qgis.WkbType.Point, crs)
        for i, zd in enumerate(zones):
            sink.addFeature(point_feature(fields, xs[zd["lip"]],
                                          ys[zd["lip"]], values(i, zd)))
        results["OUTPUT"] = dest
        zsink, zdest = self.sink(parameters, "ZONES", context, fields,
                                 Qgis.WkbType.LineString, crs)
        if zsink is not None:
            for i, zd in enumerate(zones):
                nodes = zd["nodes"]
                zsink.addFeature(line_feature(fields, xs[nodes], ys[nodes],
                                              values(i, zd)))
            results["ZONES"] = zdest
        nals = OrderedDict()
        nals["z"] = z
        nals["chi"] = chi
        nals["ksn_tvd"] = ksn_node
        nals["ksn_bg"] = bg_node
        nals["dist"] = dist
        nals["area"] = area
        nsink, ndest = self.sink(parameters, "NODES", context,
                                 make_fields(sc.node_fields(nals)),
                                 Qgis.WkbType.Point, crs)
        if nsink is not None:
            sc.write_nodes(nsink, s, grid, nals, feedback)
            results["NODES"] = ndest

        longest = max(range(len(rivers)),
                      key=lambda r: dist[rivers[r][0]] -
                      dist[rivers[r][-1]])
        csv_path = self.file_path(parameters, "PLOT_CSV", context)
        if csv_path:
            # every river (downstream first); "longest" marks the plotted one
            zone_of = {}
            for i, zd in enumerate(zones):
                for nd in zd["nodes"][1:]:
                    zone_of[(zd["river"], int(nd))] = i + 1
            cols = OrderedDict((k, []) for k in (
                "river", "longest", "node", "x", "y", "dist", "chi", "z",
                "ksn_tvd", "ksn_bg", "kz_id"))
            for rid, path in enumerate(rivers):
                for j, nd in enumerate(path[::-1].tolist()):
                    # the first node (outlet or junction with a larger
                    # river) has no interval of this river below it
                    own = j > 0
                    cols["river"].append(rid + 1)
                    cols["longest"].append(int(rid == longest))
                    cols["node"].append(nd)
                    cols["x"].append(float(xs[nd]))
                    cols["y"].append(float(ys[nd]))
                    cols["dist"].append(float(dist[nd]))
                    cols["chi"].append(float(chi[nd]))
                    cols["z"].append(float(z[nd]))
                    cols["ksn_tvd"].append(float(ksn_node[nd]) if own
                                           else float("nan"))
                    cols["ksn_bg"].append(float(bg_node[nd]) if own
                                          else float("nan"))
                    cols["kz_id"].append(zone_of.get((rid, nd), 0))
            write_csv(csv_path, cols)
            results["PLOT_CSV"] = csv_path
        plot = self.file_path(parameters, "PLOT", context)
        if plot:
            p = rivers[longest][::-1]
            fig, (ax1, ax2) = new_figure(width=9.0, height=8.0, nrows=2)
            ax1.plot(chi[p], z[p], color="0.2", lw=0.8)
            ax2.plot(chi[p], ksn_node[p], color="tab:blue", lw=1.0,
                     label="ksn (denoised)")
            ax2.plot(chi[p], bg_node[p], color="tab:green", lw=1.0,
                     ls="--", label="background ksn")
            for zd in zones:
                if zd["river"] != longest:
                    continue
                nodes = zd["nodes"]
                ax1.plot(chi[nodes], z[nodes], color="tab:red", lw=4,
                         alpha=0.6)
                ax1.annotate("{:.0f} m".format(zd["excess_h"]),
                             (chi[zd["lip"]], z[zd["lip"]]), fontsize=8,
                             xytext=(3, 3), textcoords="offset points")
                ax2.axvspan(chi[zd["base"]], chi[zd["lip"]],
                            color="tab:red", alpha=0.15)
            ax1.set_ylabel("Elevation")
            ax1.set_title("Longest river: knickzones (red) with excess "
                          "height")
            ax2.set_xlabel("χ (m)")
            ax2.set_ylabel("ksn")
            ax2.legend()
            save_figure(fig, plot)
            results["PLOT"] = plot
        return results


ALGORITHMS = [SmoothProfile, Knickpoints, Knickzones, LongProfile]
