# -*- coding: utf-8 -*-
"""Point patterns on stream networks (PPS)."""

from collections import OrderedDict

import numpy as np

from qgis.core import (Qgis, QgsProcessingException,
                       QgsProcessingOutputNumber)

from .base import TopoToolboxAlgorithm, SRC_POINT, SRC_VECTOR
from .plotting import new_figure, save_figure, write_csv
from ..io_utils import (ttb, make_fields, point_feature, table_feature,
                        py_value, points_from_source)
from .. import flow_utils


class PointPatternOnStreams(TopoToolboxAlgorithm):
    NAME = "pps"
    DISPLAY = "Point pattern analysis on stream networks"
    GROUP_ID = "pps"
    TAGS = ("pps,point process,intensity,rhohat,ksdensity,kernel density,"
            "landslides,knickpoints,samples")
    HELP = (
        "<p>Analyses a pattern of points located on a stream network "
        "(<code>PPS</code>): e.g. knickpoints, landslide toes, samples.</p>"
        "<p>Points are snapped to the nearest stream node. The algorithm "
        "reports the number of points, the total network length and the "
        "intensity (points per unit length) and estimates</p><ul>"
        "<li>the kernel density of a covariate at the points and on the "
        "whole network (<code>PPS.ksdensity</code>),</li><li>the intensity "
        "as a function of the covariate with bootstrap confidence intervals "
        "(<code>PPS.rhohat</code>).</li></ul><p>The covariate is the "
        "distance from the outlet, the elevation or any raster.</p>")

    COVARIATES = ["distance from the outlet", "elevation (DEM)",
                  "covariate raster"]

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_source("POINTS", "Points on the stream network",
                        [SRC_POINT], optional=False)
        self.add_number("POINT_SNAP", "Maximum snapping distance of the "
                        "points (map units, 0 = unlimited)", 0.0, 0.0)
        self.add_stream_params()
        self.add_enum("COVARIATE", "Covariate", self.COVARIATES, 0)
        self.add_raster("COVARIATE_RASTER", "Covariate raster",
                        optional=True)
        self.add_number("N_BOOTSTRAPS", "Number of bootstrap samples", 1000,
                        0, integer=True)
        self.add_number("ALPHA", "Significance level alpha", 0.05, 0.0, 1.0)
        self.add_number("SEED", "Random seed (-1 = random)", -1, -1,
                        integer=True, advanced=True)
        self.add_flow_params()
        self.add_sink("SNAPPED", "Snapped points", SRC_POINT)
        self.add_sink("TABLE", "Density and intensity table", SRC_VECTOR)
        self.add_file_out("PLOT", "Plot (PNG)", "PNG files (*.png)")
        self.add_file_out("PLOT_CSV", "Plot data (CSV)", "CSV files (*.csv)")
        self.addOutput(QgsProcessingOutputNumber("NPOINTS",
                                                 "Number of points"))
        self.addOutput(QgsProcessingOutputNumber("TLENGTH",
                                                 "Total network length"))
        self.addOutput(QgsProcessingOutputNumber("INTENSITY", "Intensity"))
        self.addOutput(QgsProcessingOutputNumber("BANDWIDTH",
                                                 "KDE bandwidth factor"))

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        grid, crs = self.dem(parameters, context, feedback)
        source = self.parameterAsSource(parameters, "POINTS", context)
        if source is None:
            raise QgsProcessingException(
                self.invalidSourceError(parameters, "POINTS"))
        fd = self.flow(parameters, context, feedback, grid, crs)
        s, acc = self.stream(parameters, context, feedback, grid, crs, fd)
        xs, ys, fids = points_from_source(source, crs, context, feedback)
        if xs.size == 0:
            raise QgsProcessingException("The point layer is empty.")
        idx, dist, ok = flow_utils.snap_to_nodes(
            s, grid, xs, ys,
            self.parameterAsDouble(parameters, "POINT_SNAP", context))
        if not ok.any():
            raise QgsProcessingException(
                "No point is within the snapping distance of the network.")
        if (~ok).any():
            feedback.pushWarning("{} point(s) farther than the snapping "
                                 "distance were ignored.".format(
                                     int((~ok).sum())))
        nal = np.zeros(s.stream.size, dtype=bool)
        nal[idx[ok]] = True
        n_dup = int(ok.sum()) - int(nal.sum())
        if n_dup:
            feedback.pushWarning("{} point(s) snapped to an already occupied "
                                 "node (one point per node is kept)."
                                 .format(n_dup))
        p = tt.PPS.from_nal(s, nal)
        if p.npoints < 2:
            raise QgsProcessingException(
                "At least two points are needed on the network.")

        cov_choice = self.parameterAsEnum(parameters, "COVARIATE", context)
        if cov_choice == 0:
            covariate, cov_name = None, "distance from outlet"
        elif cov_choice == 1:
            covariate, cov_name = np.asarray(s.ezgetnal(grid), np.float64), \
                "elevation"
        else:
            arr = self.aux("COVARIATE_RASTER", parameters, context, feedback,
                           grid, crs)
            if arr is None:
                raise QgsProcessingException(
                    "Select a covariate raster.")
            covariate = np.asarray(s.ezgetnal(arr), np.float64)
            if not np.all(np.isfinite(covariate)):
                raise QgsProcessingException(
                    "The covariate raster has NoData on the stream network.")
            cov_name = "covariate"
        seed = self.parameterAsInt(parameters, "SEED", context)
        rng = np.random.default_rng(None if seed < 0 else seed)
        nb = self.parameterAsInt(parameters, "N_BOOTSTRAPS", context)
        alpha = self.parameterAsDouble(parameters, "ALPHA", context)

        self.check(feedback, 60, "Kernel density estimation...")
        x, n, nbk, ns, bw = p.ksdensity(covariate, n_bootstraps=0, rng=rng)
        if nb > 0:
            self.check(feedback, 70, "rhohat with {} bootstrap samples..."
                       .format(nb))
            x2, rho, rhol, rhou = p.rhohat(covariate, alpha=alpha,
                                           n_bootstraps=nb, rng=rng)
        else:
            intensity = p.intensity()
            rho = intensity * n / nbk
            rhol = np.full_like(rho, np.nan)
            rhou = np.full_like(rho, np.nan)
        results = {"NPOINTS": int(p.npoints), "TLENGTH": float(p.tlength),
                   "INTENSITY": float(p.intensity()), "BANDWIDTH": float(bw)}
        feedback.pushInfo("Points: {}  network length: {:.1f}  intensity: "
                          "{:.6g}".format(p.npoints, p.tlength,
                                          p.intensity()))

        cov_nal = p.get_covariate(covariate)
        fields = make_fields([("fid_in", "long"), ("node", "long"),
                              ("snap_dist", "double"), ("covariate",
                                                        "double"),
                              ("z", "double"), ("dist", "double")])
        sink, dest = self.sink(parameters, "SNAPPED", context, fields,
                               Qgis.WkbType.Point, crs)
        nx, ny = flow_utils.node_xy(s, grid)
        z = np.asarray(s.ezgetnal(grid), np.float64)
        dd = np.asarray(s.distance(), np.float64)
        seen = set()
        for i in np.flatnonzero(ok):
            node = int(idx[i])
            if node in seen:
                continue
            seen.add(node)
            sink.addFeature(point_feature(fields, nx[node], ny[node], [
                fids[i], node, float(dist[i]),
                py_value(cov_nal[node], "double"),
                py_value(z[node], "double"), py_value(dd[node], "double")]))
        results["SNAPPED"] = dest

        tf = make_fields([("covariate", "double"), ("density_points",
                                                    "double"),
                          ("density_network", "double"), ("rho", "double"),
                          ("rho_lower", "double"), ("rho_upper", "double")])
        tsink, tdest = self.sink(parameters, "TABLE", context, tf,
                                 Qgis.WkbType.NoGeometry, crs)
        for i in range(len(x)):
            tsink.addFeature(table_feature(tf, [
                py_value(x[i], "double"), py_value(n[i], "double"),
                py_value(nbk[i], "double"), py_value(rho[i], "double"),
                py_value(rhol[i], "double"), py_value(rhou[i], "double")]))
        results["TABLE"] = tdest

        csv_path = self.file_path(parameters, "PLOT_CSV", context)
        if csv_path:
            write_csv(csv_path, OrderedDict([
                ("covariate", x),
                ("density_points", n), ("density_network", nbk),
                ("rho", rho), ("rho_lower", rhol), ("rho_upper", rhou)]))
            results["PLOT_CSV"] = csv_path
        plot = self.file_path(parameters, "PLOT", context)
        if plot:
            fig, (ax1, ax2) = new_figure(9.0, 7.0, 2, 1)
            ax1.plot(x, n, color="tab:red", label="points")
            ax1.plot(x, nbk, color="0.4", label="network")
            ax1.set_ylabel("density")
            ax1.legend()
            ax2.plot(x, rho, color="k", label="rho")
            if nb > 0:
                ax2.fill_between(x, rhol, rhou, color="0.8",
                                 label="{:.0f}% CI".format(
                                     100 * (1 - alpha)))
            ax2.set_xlabel(cov_name)
            ax2.set_ylabel("intensity")
            ax2.legend()
            save_figure(fig, plot)
            results["PLOT"] = plot
        return results


ALGORITHMS = [PointPatternOnStreams]
