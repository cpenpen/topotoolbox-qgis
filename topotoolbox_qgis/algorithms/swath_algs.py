# -*- coding: utf-8 -*-
"""Swath profile algorithms (topotoolbox.swath)."""

from collections import OrderedDict

import numpy as np

from qgis.core import (
    Qgis,
    QgsGeometry,
    QgsPointXY,
    QgsProcessingException,
    QgsProcessingParameterString,
    QgsRectangle,
)

from .base import TopoToolboxAlgorithm, SRC_POINT, SRC_LINE, SRC_VECTOR
from .plotting import new_figure, save_figure, write_csv
from ..io_utils import (ttb, make_fields, py_value, point_feature,
                        line_feature, table_feature, pixel_centers,
                        lines_from_source, apply_inverse)

TRACK_HELP = ("<p>The track is the <b>first line feature</b> of the layer "
              "(tick 'Selected features only' to choose one). It is clipped "
              "to the DEM and converted to a gap-free chain of cells "
              "(<code>prepare_track</code>); its direction defines left "
              "(positive distances) and right (negative).</p>")


def parse_percentiles(text):
    if text is None or not str(text).strip():
        return None
    out = []
    for piece in str(text).replace(";", ",").split(","):
        piece = piece.strip()
        if not piece:
            continue
        try:
            v = int(round(float(piece)))
        except ValueError:
            raise QgsProcessingException(
                "Invalid percentile '{}'".format(piece))
        if v < 0 or v > 100:
            raise QgsProcessingException(
                "Percentiles must be between 0 and 100.")
        out.append(v)
    return sorted(set(out)) or None


def _clip_to_grid(points, grid):
    """Clip a polyline (list of (x, y)) to the inner part of the grid."""
    left, right, bottom, top = grid.extent
    eps = grid.cellsize * 0.5
    rect = QgsRectangle(left + eps, bottom + eps, right - eps, top - eps)
    geom = QgsGeometry.fromPolylineXY([QgsPointXY(x, y) for x, y in points])
    clipped = geom.clipped(rect)
    if clipped is None or clipped.isNull() or clipped.isEmpty():
        return None
    parts = clipped.asMultiPolyline() if clipped.isMultipart() else \
        [clipped.asPolyline()]
    parts = [p for p in parts if len(p) >= 2]
    if not parts:
        return None
    best = max(parts, key=lambda p: QgsGeometry.fromPolylineXY(p).length())
    return [(p.x(), p.y()) for p in best]


def line_to_cells(grid, points):
    """Polyline in map coordinates -> (rows, cols) float arrays (integers)."""
    pts = _clip_to_grid(points, grid)
    if pts is None:
        return None
    arr = np.asarray(pts, dtype=np.float64)
    cols, rows = apply_inverse(grid.transform, arr[:, 0], arr[:, 1])
    rows = np.clip(np.floor(np.asarray(rows)), 0, grid.z.shape[0] - 1)
    cols = np.clip(np.floor(np.asarray(cols)), 0, grid.z.shape[1] - 1)
    keep = np.ones(rows.size, dtype=bool)
    keep[1:] = (np.diff(rows) != 0) | (np.diff(cols) != 0)
    rows, cols = rows[keep], cols[keep]
    if rows.size < 2:
        return None
    return rows.astype(np.float32), cols.astype(np.float32)


def prepared_track(grid, points):
    tt = ttb()
    cells = line_to_cells(grid, points)
    if cells is None:
        return None
    ti, tj = tt.prepare_track(grid, cells[0], cells[1],
                              input_mode="indices2D")
    ti = np.asarray(ti, dtype=np.float32)
    tj = np.asarray(tj, dtype=np.float32)
    if ti.size < 2:
        return None
    return ti, tj


class _SwathBase(TopoToolboxAlgorithm):
    GROUP_ID = "swath"

    def add_track(self, description="Track (line layer)"):
        self.add_dem()
        self.add_source("TRACK", description, [SRC_LINE], optional=False)

    def track(self, parameters, context, feedback, grid, crs):
        source = self.parameterAsSource(parameters, "TRACK", context)
        if source is None:
            raise QgsProcessingException(
                self.invalidSourceError(parameters, "TRACK"))
        lines = lines_from_source(source, crs, context, feedback)
        if not lines:
            raise QgsProcessingException("The track layer has no line.")
        if len(lines) > 1:
            feedback.pushInfo("Using the first line of the track layer.")
        track = prepared_track(grid, lines[0][1])
        if track is None:
            raise QgsProcessingException(
                "The track does not cross the DEM (or is shorter than one "
                "cell).")
        feedback.pushInfo("Track: {} cells.".format(track[0].size))
        return track

    def add_percentiles(self):
        self.addParameter(QgsProcessingParameterString(
            "PERCENTILES", "Percentiles (comma separated, e.g. 5,95)", "",
            optional=True))


class TransverseSwath(_SwathBase):
    NAME = "transverseswath"
    DISPLAY = "Transverse swath profile"
    TAGS = "swath,cross section,transverse profile,valley"
    HELP = ("<p>Statistics of the elevations binned by their signed "
            "distance across the track (<code>compute_swath_distance_map"
            "</code> + <code>transverse_swath</code>): mean, standard "
            "deviation, min, max, count and optionally median, quartiles and"
            " percentiles.</p>" + TRACK_HELP)

    def initAlgorithm(self, config=None):
        self.add_track()
        self.add_number("HALF_WIDTH", "Swath half width (map units)",
                        1000.0, 0.0)
        self.add_number("BIN_RES", "Bin width (map units)", 50.0, 0.0)
        self.add_bool("NORMALIZE", "Normalize (relative to the elevation at"
                      " the track)", False)
        self.add_percentiles()
        self.add_sink("OUTPUT", "Transverse swath table", SRC_VECTOR)
        self.add_raster_out("DISTANCE", "Signed distance map", optional=True,
                            default_on=False)
        self.add_file_out("PLOT", "Swath plot (PNG)", "PNG files (*.png)")
        self.add_file_out("PLOT_CSV", "Plot data (CSV)", "CSV files (*.csv)")

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        grid, crs = self.dem(parameters, context, feedback)
        ti, tj = self.track(parameters, context, feedback, grid, crs)
        hw = self.parameterAsDouble(parameters, "HALF_WIDTH", context)
        br = self.parameterAsDouble(parameters, "BIN_RES", context)
        if hw <= 0 or br <= 0:
            raise QgsProcessingException(
                "Half width and bin width must be positive.")
        perc = parse_percentiles(self.parameterAsString(
            parameters, "PERCENTILES", context))
        self.check(feedback, 30, "Computing the distance map...")
        dmap = tt.compute_swath_distance_map(grid, ti, tj, half_width=hw,
                                             input_mode="indices2D",
                                             compute_signed=True)
        self.check(feedback, 70, "Computing the transverse swath...")
        sw = tt.transverse_swath(
            grid, dmap, hw, bin_resolution=br,
            normalize=self.parameterAsBool(parameters, "NORMALIZE", context),
            percentiles=perc)
        spec = [("distance", "double"), ("mean", "double"),
                ("std", "double"), ("min", "double"), ("max", "double"),
                ("count", "long")]
        if sw.medians is not None:
            spec += [("median", "double"), ("q1", "double"),
                     ("q3", "double")]
        if sw.percentiles:
            spec += [("p{}".format(p), "double") for p in sw.percentiles]
        fields = make_fields(spec)
        sink, dest = self.sink(parameters, "OUTPUT", context, fields,
                               Qgis.WkbType.NoGeometry, crs)
        table_rows = []
        for i in range(len(sw)):
            vals = [sw.distances[i], sw.means[i], sw.stddevs[i], sw.mins[i],
                    sw.maxs[i], sw.counts[i]]
            if sw.medians is not None:
                vals += [sw.medians[i], sw.q1[i], sw.q3[i]]
            if sw.percentiles:
                vals += [sw.percentiles[p][i] for p in sw.percentiles]
            table_rows.append(vals)
            sink.addFeature(table_feature(fields, [
                py_value(v, k) for v, (_, k) in zip(vals, spec)]))
        results = {"OUTPUT": dest}
        self.write(results, parameters, context, "DISTANCE", dmap, grid, crs)
        csv_path = self.file_path(parameters, "PLOT_CSV", context)
        if csv_path:
            cols = OrderedDict()
            for j, (name, _) in enumerate(spec):
                cols[name] = [row[j] for row in table_rows]
            write_csv(csv_path, cols)
            results["PLOT_CSV"] = csv_path
        plot = self.file_path(parameters, "PLOT", context)
        if plot:
            fig, ax = new_figure()
            d = np.asarray(sw.distances)
            ax.fill_between(d, sw.mins, sw.maxs, color="0.85",
                            label="min-max")
            ax.fill_between(d, np.asarray(sw.means) - sw.stddevs,
                            np.asarray(sw.means) + sw.stddevs, color="0.6",
                            label="mean ± std")
            ax.plot(d, sw.means, color="k", label="mean")
            if sw.medians is not None:
                ax.plot(d, sw.medians, color="tab:blue", ls="--",
                        label="median")
            ax.set_xlabel("Distance from the track (left +, right -)")
            ax.set_ylabel("Elevation")
            ax.legend()
            save_figure(fig, plot)
            results["PLOT"] = plot
        return results


class LongitudinalSwath(_SwathBase):
    NAME = "longitudinalswath"
    DISPLAY = "Longitudinal swath profile"
    TAGS = "swath,along track,longitudinal profile,topographic profile"
    METHODS = ["nearest", "windowed"]
    HELP = ("<p>Statistics of the elevations within the swath for each "
            "point of the track:</p><ul><li><b>nearest track point</b>: "
            "pixels are assigned to their nearest track point through the "
            "distance map (<code>longitudinal_swath</code>),</li><li><b>"
            "windowed</b>: oriented rectangular window around each track "
            "point, orientation from a local PCA of the track "
            "(<code>longitudinal_swath_windowed</code>).</li></ul>"
            "<p>The binning distance extends the window along the track.</p>"
            + TRACK_HELP)

    def initAlgorithm(self, config=None):
        self.add_track()
        self.add_number("HALF_WIDTH", "Swath half width (map units)",
                        1000.0, 0.0)
        self.add_number("BINNING_DISTANCE", "Along-track half window "
                        "(map units, 0 = none)", 0.0, 0.0)
        self.add_enum("METHOD", "Method", [
            "nearest track point (distance map)",
            "windowed (oriented rectangles)"], 0)
        self.add_number("N_POINTS_REGRESSION", "Track points for the local "
                        "orientation (windowed)", 5, 2, integer=True,
                        advanced=True)
        self.add_number("SKIP", "Output every n-th track point", 1, 1,
                        integer=True)
        self.add_percentiles()
        self.add_sink("OUTPUT", "Longitudinal swath (track points)",
                      SRC_POINT)
        self.add_file_out("PLOT", "Swath plot (PNG)", "PNG files (*.png)")
        self.add_file_out("PLOT_CSV", "Plot data (CSV)", "CSV files (*.csv)")

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        grid, crs = self.dem(parameters, context, feedback)
        ti, tj = self.track(parameters, context, feedback, grid, crs)
        hw = self.parameterAsDouble(parameters, "HALF_WIDTH", context)
        bd = self.parameterAsDouble(parameters, "BINNING_DISTANCE", context)
        if hw <= 0:
            raise QgsProcessingException("The half width must be positive.")
        skip = self.parameterAsInt(parameters, "SKIP", context)
        perc = parse_percentiles(self.parameterAsString(
            parameters, "PERCENTILES", context))
        method = self.METHODS[self.parameterAsEnum(parameters, "METHOD",
                                                   context)]
        self.check(feedback, 20, "Computing the longitudinal swath...")
        if method == "nearest":
            res = tt.compute_swath_distance_map(
                grid, ti, tj, half_width=hw, input_mode="indices2D",
                compute_signed=True, return_nearest_point=True)
            sw = tt.longitudinal_swath(
                grid, ti, tj, res.distance_map, hw, bd, res.nearest_point,
                percentiles=perc, input_mode="indices2D", skip=skip)
        else:
            sw = tt.longitudinal_swath_windowed(
                grid, ti, tj, hw, bd,
                n_points_regression=self.parameterAsInt(
                    parameters, "N_POINTS_REGRESSION", context),
                percentiles=perc, input_mode="indices2D", skip=skip)
        rows = np.asarray(sw.track_x, dtype=np.float64)
        cols = np.asarray(sw.track_y, dtype=np.float64)
        xs, ys = pixel_centers(grid, rows, cols)
        spec = [("point", "long"), ("distance", "double"), ("mean", "double"),
                ("std", "double"), ("min", "double"), ("max", "double"),
                ("count", "long"), ("median", "double"), ("q1", "double"),
                ("q3", "double")]
        if sw.percentiles:
            spec += [("p{}".format(p), "double") for p in sw.percentiles]
        fields = make_fields(spec)
        sink, dest = self.sink(parameters, "OUTPUT", context, fields,
                               Qgis.WkbType.Point, crs)
        d = np.asarray(sw.along_track_distances)
        for i in range(len(sw)):
            vals = [i * skip, d[i], sw.means[i], sw.stddevs[i], sw.mins[i],
                    sw.maxs[i], sw.counts[i], sw.medians[i], sw.q1[i],
                    sw.q3[i]]
            if sw.percentiles:
                vals += [sw.percentiles[p][i] for p in sw.percentiles]
            sink.addFeature(point_feature(fields, xs[i], ys[i], [
                py_value(v, k) for v, (_, k) in zip(vals, spec)]))
        results = {"OUTPUT": dest}
        csv_path = self.file_path(parameters, "PLOT_CSV", context)
        if csv_path:
            cols = OrderedDict()
            cols["point"] = [i * skip for i in range(len(sw))]
            cols["x"] = xs
            cols["y"] = ys
            cols["distance"] = d
            for name in ("means", "stddevs", "mins", "maxs", "counts",
                         "medians", "q1", "q3"):
                label = {"means": "mean", "stddevs": "std", "mins": "min",
                         "maxs": "max", "counts": "count",
                         "medians": "median"}.get(name, name)
                cols[label] = list(getattr(sw, name))
            if sw.percentiles:
                for p in sw.percentiles:
                    cols["p{}".format(p)] = list(sw.percentiles[p])
            write_csv(csv_path, cols)
            results["PLOT_CSV"] = csv_path
        plot = self.file_path(parameters, "PLOT", context)
        if plot:
            fig, ax = new_figure()
            ax.fill_between(d, sw.mins, sw.maxs, color="0.85",
                            label="min-max")
            ax.fill_between(d, np.asarray(sw.means) - sw.stddevs,
                            np.asarray(sw.means) + sw.stddevs, color="0.6",
                            label="mean ± std")
            ax.plot(d, sw.means, color="k", label="mean")
            ax.set_xlabel("Distance along the track")
            ax.set_ylabel("Elevation")
            ax.legend()
            save_figure(fig, plot)
            results["PLOT"] = plot
        return results


class SwathDistanceMap(_SwathBase):
    NAME = "swathdistancemap"
    DISPLAY = "Swath distance map and centre line"
    TAGS = "swath,distance map,centre line,medial axis,valley width"
    HELP = ("<p>Perpendicular distance of every cell to the track "
            "(<code>compute_swath_distance_map</code>), signed (left "
            "positive) or absolute, the index of the nearest track point, "
            "the distance to the swath boundary and the medial centre line "
            "of the swath with its local half width (centre line needs a "
            "half width).</p>" + TRACK_HELP)

    def initAlgorithm(self, config=None):
        self.add_track()
        self.add_number("HALF_WIDTH", "Swath half width (map units, 0 = "
                        "unlimited)", 1000.0, 0.0)
        self.add_bool("SIGNED", "Signed distance (left +, right -)", True)
        self.add_raster("MASK", "Mask raster (non-zero = active cells)",
                        optional=True, advanced=True)
        self.add_raster_out("OUTPUT", "Distance map")
        self.add_raster_out("NEAREST", "Nearest track point index",
                            optional=True, default_on=False)
        self.add_raster_out("BOUNDARY", "Distance from the swath boundary",
                            optional=True, default_on=False)
        self.add_sink("CENTRELINE", "Centre line", SRC_LINE, optional=True,
                      default_on=False)
        self.add_sink("CENTREPOINTS", "Centre line points with half width",
                      SRC_POINT, optional=True, default_on=False)

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        grid, crs = self.dem(parameters, context, feedback)
        ti, tj = self.track(parameters, context, feedback, grid, crs)
        hw = self.parameterAsDouble(parameters, "HALF_WIDTH", context)
        signed = self.parameterAsBool(parameters, "SIGNED", context)
        mask = self.aux("MASK", parameters, context, feedback, grid, crs)
        if mask is not None:
            mask = (np.isfinite(mask) & (mask != 0)).astype(np.int8)
        want_centre = any(parameters.get(k) for k in ("CENTRELINE",
                                                      "CENTREPOINTS")) or \
            bool(self.out_path(parameters, "BOUNDARY", context))
        if want_centre and hw <= 0:
            raise QgsProcessingException(
                "The centre line and boundary distance need a half width.")
        self.check(feedback, 20, "Computing the distance map...")
        res = tt.compute_swath_distance_map(
            grid, ti, tj, half_width=hw if hw > 0 else None,
            input_mode="indices2D", compute_signed=signed,
            return_nearest_point=True, return_centre_line=want_centre,
            mask=mask)
        results = {}
        self.write(results, parameters, context, "OUTPUT", res.distance_map,
                   grid, crs)
        if self.out_path(parameters, "NEAREST", context):
            near = np.asarray(res.nearest_point.z, dtype=np.int64)
            self.write(results, parameters, context, "NEAREST",
                       near.astype(np.int32), grid, crs, nodata=-1)
        if want_centre:
            self.write(results, parameters, context, "BOUNDARY",
                       res.dist_from_boundary, grid, crs)
            r = np.asarray(res.centre_line_x, dtype=np.float64)
            c = np.asarray(res.centre_line_y, dtype=np.float64)
            w = np.asarray(res.centre_width, dtype=np.float64)
            xs, ys = pixel_centers(grid, r, c)
            lf = make_fields([("n_points", "long"), ("mean_halfwidth",
                                                      "double")])
            lsink, ldest = self.sink(parameters, "CENTRELINE", context, lf,
                                     Qgis.WkbType.LineString, crs)
            if lsink is not None and xs.size >= 2:
                lsink.addFeature(line_feature(lf, xs, ys, [
                    int(xs.size), py_value(np.nanmean(w), "double")]))
                results["CENTRELINE"] = ldest
            pf = make_fields([("point", "long"), ("halfwidth", "double")])
            psink, pdest = self.sink(parameters, "CENTREPOINTS", context, pf,
                                     Qgis.WkbType.Point, crs)
            if psink is not None:
                for i in range(xs.size):
                    psink.addFeature(point_feature(pf, xs[i], ys[i], [
                        i, py_value(w[i], "double")]))
                results["CENTREPOINTS"] = pdest
            feedback.pushInfo("Centre line: {} cells.".format(xs.size))
        return results


class SwathPointPixels(_SwathBase):
    NAME = "swathpointpixels"
    DISPLAY = "Swath cells of one track point"
    TAGS = "swath,debug,window,pixels"
    HELP = ("<p>Returns the cells that contribute to the statistics of one "
            "track point of a longitudinal swath (<code>get_point_pixels"
            "</code> or <code>get_windowed_point_samples</code>). Useful to "
            "check the swath geometry.</p>" + TRACK_HELP)

    def initAlgorithm(self, config=None):
        self.add_track()
        self.add_number("POINT_INDEX", "Track point index (0-based)", 0, 0,
                        integer=True)
        self.add_number("HALF_WIDTH", "Swath half width (map units)",
                        1000.0, 0.0)
        self.add_number("BINNING_DISTANCE", "Along-track half window "
                        "(map units)", 0.0, 0.0)
        self.add_enum("METHOD", "Method", [
            "nearest track point (distance map)",
            "windowed (oriented rectangles)"], 0)
        self.add_number("N_POINTS_REGRESSION", "Track points for the local "
                        "orientation (windowed)", 5, 2, integer=True,
                        advanced=True)
        self.add_sink("OUTPUT", "Swath cells", SRC_POINT)

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        grid, crs = self.dem(parameters, context, feedback)
        ti, tj = self.track(parameters, context, feedback, grid, crs)
        k = self.parameterAsInt(parameters, "POINT_INDEX", context)
        if k >= ti.size:
            raise QgsProcessingException(
                "The track has only {} points (index 0 to {}).".format(
                    ti.size, ti.size - 1))
        hw = self.parameterAsDouble(parameters, "HALF_WIDTH", context)
        bd = self.parameterAsDouble(parameters, "BINNING_DISTANCE", context)
        if hw <= 0:
            raise QgsProcessingException("The half width must be positive.")
        if self.parameterAsEnum(parameters, "METHOD", context) == 0:
            res = tt.compute_swath_distance_map(
                grid, ti, tj, half_width=hw, input_mode="indices2D",
                compute_signed=True, return_nearest_point=True)
            r, c = tt.get_point_pixels(grid, ti, tj, res.distance_map, k, hw,
                                       bd, res.nearest_point,
                                       input_mode="indices2D")
        else:
            r, c = tt.get_windowed_point_samples(
                grid, ti, tj, k, hw, bd,
                n_points_regression=self.parameterAsInt(
                    parameters, "N_POINTS_REGRESSION", context),
                input_mode="indices2D")
        r = np.asarray(r, dtype=np.int64)
        c = np.asarray(c, dtype=np.int64)
        xs, ys = pixel_centers(grid, r, c)
        fields = make_fields([("row", "int"), ("col", "int"),
                              ("z", "double")])
        sink, dest = self.sink(parameters, "OUTPUT", context, fields,
                               Qgis.WkbType.Point, crs)
        for i in range(r.size):
            sink.addFeature(point_feature(fields, xs[i], ys[i], [
                int(r[i]), int(c[i]), py_value(grid.z[r[i], c[i]],
                                               "double")]))
        feedback.pushInfo("{} cell(s).".format(r.size))
        return {"OUTPUT": dest}


class SimplifyLine(_SwathBase):
    NAME = "simplifyline"
    DISPLAY = "Simplify line on the grid"
    TAGS = "simplify,generalize,douglas peucker,visvalingam,kneedle"
    HELP = ("<p>Simplifies lines in grid (cell) space "
            "(<code>simplify_line</code>):</p><ul><li><b>fixed number</b> of "
            "points (iterative end-point fit),</li><li><b>kneedle</b>: number"
            " of points chosen automatically at the knee of the error curve,"
            "</li><li><b>Visvalingam-Whyatt</b>: minimum triangle area in "
            "cells².</li></ul><p>All line features are processed; lines are "
            "first converted to gap-free cell chains.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem("DEM", "Reference grid (raster)")
        self.add_source("TRACK", "Lines", [SRC_LINE], optional=False)
        self.add_enum("METHOD", "Method", [
            "fixed number of points", "kneedle (automatic)",
            "Visvalingam-Whyatt area threshold"], 0)
        self.add_number("TOLERANCE", "Number of points (fixed) / minimum area"
                        " in cells² (Visvalingam)", 10.0, 0.0)
        self.add_sink("OUTPUT", "Simplified lines", SRC_LINE)

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        grid, crs = self.dem(parameters, context, feedback)
        source = self.parameterAsSource(parameters, "TRACK", context)
        if source is None:
            raise QgsProcessingException(
                self.invalidSourceError(parameters, "TRACK"))
        method = self.parameterAsEnum(parameters, "METHOD", context)
        tol = self.parameterAsDouble(parameters, "TOLERANCE", context)
        fields = make_fields([("fid_in", "long"), ("n_in", "long"),
                              ("n_out", "long")])
        sink, dest = self.sink(parameters, "OUTPUT", context, fields,
                               Qgis.WkbType.LineString, crs)
        for feat, pts in lines_from_source(source, crs, context, feedback):
            track = prepared_track(grid, pts)
            if track is None:
                feedback.pushWarning("Feature {} does not cross the grid."
                                     .format(feat.id()))
                continue
            r, c = tt.simplify_line(grid, track[0], track[1], tolerance=tol,
                                    method=method, input_mode="indices2D")
            r = np.asarray(r, dtype=np.float64)
            c = np.asarray(c, dtype=np.float64)
            if r.size < 2:
                continue
            xs, ys = pixel_centers(grid, r, c)
            sink.addFeature(line_feature(fields, xs, ys, [
                feat.id(), int(track[0].size), int(r.size)]))
        return {"OUTPUT": dest}


class RasterizePath(_SwathBase):
    NAME = "rasterizepath"
    DISPLAY = "Rasterize path (gap-free cell chain)"
    TAGS = "rasterize,line to raster,bresenham,d4,d8"
    HELP = ("<p>Converts lines into gap-free chains of cells "
            "(<code>rasterize_path</code>), 8-connected (D8) or "
            "4-connected (D4). Outputs a raster mask and optionally the "
            "ordered cells as points.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem("DEM", "Reference grid (raster)")
        self.add_source("TRACK", "Lines", [SRC_LINE], optional=False)
        self.add_bool("CLOSE_LOOP", "Close the loop (connect last to first "
                      "point)", False)
        self.add_bool("USE_D4", "4-connected (D4) instead of D8", False)
        self.add_raster_out("OUTPUT", "Path raster")
        self.add_sink("POINTS", "Path cells (ordered points)", SRC_POINT,
                      optional=True, default_on=False)

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        grid, crs = self.dem(parameters, context, feedback)
        source = self.parameterAsSource(parameters, "TRACK", context)
        if source is None:
            raise QgsProcessingException(
                self.invalidSourceError(parameters, "TRACK"))
        close = self.parameterAsBool(parameters, "CLOSE_LOOP", context)
        d4 = self.parameterAsBool(parameters, "USE_D4", context)
        mask = np.zeros(grid.z.shape, dtype=np.uint8)
        fields = make_fields([("fid_in", "long"), ("order", "long"),
                              ("row", "int"), ("col", "int")])
        psink, pdest = self.sink(parameters, "POINTS", context, fields,
                                 Qgis.WkbType.Point, crs)
        n = 0
        for feat, pts in lines_from_source(source, crs, context, feedback):
            cells = line_to_cells(grid, pts)
            if cells is None:
                feedback.pushWarning("Feature {} does not cross the grid."
                                     .format(feat.id()))
                continue
            r, c = tt.rasterize_path(grid, cells[0], cells[1],
                                     input_mode="indices2D",
                                     close_loop=close, use_d4=d4)
            r = np.asarray(r, dtype=np.int64)
            c = np.asarray(c, dtype=np.int64)
            ok = (r >= 0) & (r < grid.z.shape[0]) & (c >= 0) & \
                (c < grid.z.shape[1])
            r, c = r[ok], c[ok]
            mask[r, c] = 1
            n += 1
            if psink is not None:
                xs, ys = pixel_centers(grid, r, c)
                for i in range(r.size):
                    psink.addFeature(point_feature(fields, xs[i], ys[i], [
                        feat.id(), i, int(r[i]), int(c[i])]))
        if n == 0:
            raise QgsProcessingException("No line crosses the grid.")
        results = {}
        self.write(results, parameters, context, "OUTPUT", mask, grid, crs)
        if psink is not None:
            results["POINTS"] = pdest
        return results


ALGORITHMS = [TransverseSwath, LongitudinalSwath, SwathDistanceMap,
              SwathPointPixels, SimplifyLine, RasterizePath]
