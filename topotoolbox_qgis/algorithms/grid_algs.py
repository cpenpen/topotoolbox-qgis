# -*- coding: utf-8 -*-
"""Algorithms wrapping GridObject methods."""

import numpy as np

from qgis.core import (
    Qgis,
    QgsProcessingException,
    QgsProcessingOutputNumber,
    QgsProcessingOutputString,
    QgsProcessingParameterCrs,
    QgsProcessingParameterExtent,
)

from .base import TopoToolboxAlgorithm, SRC_POINT, SRC_ANY_GEOM
from .. import flow_utils
from ..io_utils import (make_fields, py_value, point_feature,
                        pixel_centers, qgs_crs_to_rasterio,
                        apply_inverse)

RESAMPLING = ["nearest", "bilinear", "cubic", "cubic_spline", "lanczos",
              "average", "mode", "max", "min", "med", "q1", "q3", "sum",
              "rms"]


def _resampling(index):
    from rasterio.enums import Resampling
    return getattr(Resampling, RESAMPLING[index])


class FillSinks(TopoToolboxAlgorithm):
    NAME = "fillsinks"
    DISPLAY = "Fill sinks"
    GROUP_ID = "dem"
    TAGS = "fill,depressions,pits,hydrological correction"
    HELP = ("<p>Fills topographic depressions (sinks) of a DEM using "
            "morphological reconstruction (<code>GridObject.fillsinks</code>)."
            "</p><p>By default pixels on the DEM edges and next to NoData are "
            "outlets. Optionally add more outlet pixels (e.g. karst sinks, "
            "lakes) as raster (non-zero values) or vector features.</p>"
            "<p>The optional <b>sink depth</b> output is filled - original "
            "DEM.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_raster("BC_RASTER", "Additional outlet pixels (raster, "
                        "non-zero = not filled)", optional=True)
        self.add_source("BC_VECTOR", "Additional outlet pixels (vector)",
                        [SRC_ANY_GEOM], optional=True)
        self.add_bool("HYBRID", "Use hybrid reconstruction (faster, more "
                      "memory)", True, advanced=True)
        self.add_raster_out("OUTPUT", "Filled DEM")
        self.add_raster_out("DEPTH", "Sink depth", optional=True,
                            default_on=False)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        mask = self.mask_from("BC_RASTER", "BC_VECTOR", parameters, context,
                              feedback, grid, crs)
        hybrid = self.parameterAsBool(parameters, "HYBRID", context)
        self.check(feedback, 20, "Filling sinks...")
        filled = flow_utils.fillsinks(grid, mask, hybrid)
        self.check(feedback, 80)
        results = {}
        self.write(results, parameters, context, "OUTPUT", filled, grid, crs)
        self.write(results, parameters, context, "DEPTH",
                   np.asarray(filled.z) - np.asarray(grid.z), grid, crs)
        return results


class IdentifyFlats(TopoToolboxAlgorithm):
    NAME = "identifyflats"
    DISPLAY = "Identify flats and sills"
    GROUP_ID = "dem"
    TAGS = "flats,sills,presills"
    HELP = ("<p>Identifies flat areas and sills in a DEM "
            "(<code>GridObject.identifyflats</code>). Run it on a "
            "sink-filled DEM to find the flats created by filling.</p>"
            "<p>Outputs: flats (1/0), sills (1/0) and optionally the raw "
            "classification code (bit 1 = flat, bit 2 = sill, 5 = presill).</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_bool("FILL_FIRST", "Fill sinks first", True)
        self.add_raster_out("FLATS", "Flats")
        self.add_raster_out("SILLS", "Sills")
        self.add_raster_out("RAW", "Raw classification codes", optional=True,
                            default_on=False)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        if self.parameterAsBool(parameters, "FILL_FIRST", context):
            self.check(feedback, 10, "Filling sinks...")
            grid = grid.fillsinks()
        self.check(feedback, 40, "Identifying flats and sills...")
        flats, sills = grid.identifyflats(output=["flats", "sills"])
        results = {}
        nan = np.isnan(grid.z)
        f = np.asarray(flats.z, dtype=np.uint8)
        s = np.asarray(sills.z, dtype=np.uint8)
        self.write(results, parameters, context, "FLATS",
                   np.where(nan, 255, f).astype(np.uint8), grid, crs,
                   nodata=255)
        self.write(results, parameters, context, "SILLS",
                   np.where(nan, 255, s).astype(np.uint8), grid, crs,
                   nodata=255)
        if self.out_path(parameters, "RAW", context):
            raw = grid.identifyflats(raw=True)[0]
            self.write(results, parameters, context, "RAW",
                       np.asarray(raw, dtype=np.int32), grid, crs)
        return results


class ExcessTopography(TopoToolboxAlgorithm):
    NAME = "excesstopography"
    DISPLAY = "Excess topography"
    GROUP_ID = "dem"
    TAGS = "threshold slope,hillslope,landslide"
    HELP = ("<p>Computes the two-dimensional excess topography, i.e. the "
            "topography that lies above a threshold slope surface "
            "(<code>GridObject.excesstopography</code>, Blöthe et al. 2015)."
            "</p><p>The threshold is a slope expressed as a tangent (e.g. "
            "0.2 = 11.3°). It can vary in space by supplying a raster.</p>"
            "<p>Methods: <b>fsm2d</b> fast sweeping, <b>fmm2d</b> fast "
            "marching.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_number("THRESHOLD", "Threshold slope (tangent)", 0.2, 0.0)
        self.add_raster("THRESHOLD_RASTER", "Spatially variable threshold "
                        "slope (tangent, overrides the value)", optional=True)
        self.add_enum("METHOD", "Method", ["fsm2d (fast sweeping)",
                                           "fmm2d (fast marching)"], 0)
        self.add_raster_out("OUTPUT", "Excess topography")

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        method = ["fsm2d", "fmm2d"][self.parameterAsEnum(parameters, "METHOD",
                                                         context)]
        thr = self.aux("THRESHOLD_RASTER", parameters, context, feedback,
                       grid, crs)
        if thr is None:
            thr = float(self.parameterAsDouble(parameters, "THRESHOLD",
                                               context))
        else:
            bad = ~np.isfinite(thr) & np.isfinite(grid.z)
            if bad.any():
                raise QgsProcessingException(
                    "The threshold raster has NoData where the DEM has data.")
            thr = np.nan_to_num(thr, nan=0.0).astype(np.float32)
        self.check(feedback, 20, "Computing excess topography...")
        ext = grid.excesstopography(threshold=thr, method=method)
        out = np.asarray(ext.z, dtype=np.float32)
        out[np.isnan(grid.z)] = np.nan
        results = {}
        self.write(results, parameters, context, "OUTPUT", out, grid, crs)
        return results


class Filter(TopoToolboxAlgorithm):
    NAME = "filter"
    DISPLAY = "Filter DEM"
    GROUP_ID = "dem"
    TAGS = "smooth,mean,median,sobel,scharr,wiener,std"
    METHODS = ["mean", "median", "sobel", "scharr", "wiener", "std"]
    HELP = ("<p>Filters the DEM with a square moving window "
            "(<code>GridObject.filter</code>): mean, median, sobel and scharr "
            "edge detection (3x3 only), wiener (adaptive noise removal) and "
            "std (standard deviation).</p><p>The kernel size must be odd.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_enum("METHOD", "Filter", self.METHODS, 0)
        self.add_number("KERNEL", "Kernel size (odd number of cells)", 3, 3,
                        integer=True)
        self.add_raster_out("OUTPUT", "Filtered DEM")

    def _execute(self, parameters, context, feedback):
        method = self.METHODS[self.parameterAsEnum(parameters, "METHOD",
                                                   context)]
        k = self.parameterAsInt(parameters, "KERNEL", context)
        if k % 2 == 0:
            raise QgsProcessingException("The kernel size must be odd.")
        if method in ("sobel", "scharr") and k != 3:
            raise QgsProcessingException(
                "The {} filter needs a kernel size of 3.".format(method))
        grid, crs = self.dem(parameters, context, feedback)
        self.check(feedback, 20, "Filtering ({})...".format(method))
        out = grid.filter(method=method, kernelsize=k)
        results = {}
        self.write(results, parameters, context, "OUTPUT", out, grid, crs)
        return results


class Gradient8(TopoToolboxAlgorithm):
    NAME = "gradient8"
    DISPLAY = "Gradient (steepest descent slope, gradient8)"
    GROUP_ID = "dem"
    TAGS = "slope,gradient"
    UNITS = ["tangent", "radian", "degree", "sine", "percent"]
    HELP = ("<p>Steepest downward gradient to one of the eight neighbours "
            "(<code>GridObject.gradient8</code>).</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_enum("UNIT", "Unit", self.UNITS, 0)
        self.add_bool("MULTIPROCESSING", "Use multiprocessing", True,
                      advanced=True)
        self.add_raster_out("OUTPUT", "Gradient")

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        unit = self.UNITS[self.parameterAsEnum(parameters, "UNIT", context)]
        mp = self.parameterAsBool(parameters, "MULTIPROCESSING", context)
        self.check(feedback, 20, "Computing gradient...")
        out = grid.gradient8(unit=unit, multiprocessing=mp)
        z = np.asarray(out.z, dtype=np.float32)
        z[np.isnan(grid.z)] = np.nan
        results = {}
        self.write(results, parameters, context, "OUTPUT", z, grid, crs)
        return results


class Curvature(TopoToolboxAlgorithm):
    NAME = "curvature"
    DISPLAY = "Curvature"
    GROUP_ID = "dem"
    TAGS = "profile curvature,planform,tangential,mean curvature"
    TYPES = ["profc", "planc", "tangc", "meanc", "total"]
    HELP = ("<p>Second derivative of the DEM (<code>GridObject.curvature"
            "</code>): profile (profc, 1/m), planform (planc), tangential "
            "(tangc), mean (meanc) or total curvature (1/m²).</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_enum("CTYPE", "Curvature type",
                      ["profc - profile curvature", "planc - planform "
                       "curvature", "tangc - tangential curvature",
                       "meanc - mean curvature", "total - total curvature"],
                      0)
        self.add_bool("MEANFILT", "Apply a 3x3 mean filter first", False)
        self.add_raster_out("OUTPUT", "Curvature")

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        ctype = self.TYPES[self.parameterAsEnum(parameters, "CTYPE", context)]
        mf = self.parameterAsBool(parameters, "MEANFILT", context)
        self.check(feedback, 20, "Computing curvature...")
        out = grid.curvature(ctype=ctype, meanfilt=mf)
        results = {}
        self.write(results, parameters, context, "OUTPUT", out, grid, crs)
        return results


class _Morphology(TopoToolboxAlgorithm):
    GROUP_ID = "dem"
    OPERATION = "dilate"

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_number("ROWS", "Structuring element rows", 3, 1,
                        integer=True)
        self.add_number("COLS", "Structuring element columns", 3, 1,
                        integer=True)
        self.add_raster_out("OUTPUT", self.DISPLAY)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        size = (self.parameterAsInt(parameters, "ROWS", context),
                self.parameterAsInt(parameters, "COLS", context))
        self.check(feedback, 20, "{}...".format(self.DISPLAY))
        out = getattr(grid, self.OPERATION)(size=size)
        results = {}
        self.write(results, parameters, context, "OUTPUT", out, grid, crs)
        return results


class Dilate(_Morphology):
    NAME = "dilate"
    DISPLAY = "Morphological dilation (maximum filter)"
    OPERATION = "dilate"
    TAGS = "dilation,maximum,morphology"
    HELP = ("<p>Grey-scale dilation with a flat rectangular structuring "
            "element (<code>GridObject.dilate</code>), NoData aware.</p>")


class Erode(_Morphology):
    NAME = "erode"
    DISPLAY = "Morphological erosion (minimum filter)"
    OPERATION = "erode"
    TAGS = "erosion,minimum,morphology"
    HELP = ("<p>Grey-scale erosion with a flat rectangular structuring "
            "element (<code>GridObject.erode</code>), NoData aware.</p>")


class EvansSlope(TopoToolboxAlgorithm):
    NAME = "evansslope"
    DISPLAY = "Evans slope"
    GROUP_ID = "dem"
    TAGS = "slope,partial derivatives,regression"
    MODES = ["nearest", "reflect", "constant", "mirror", "wrap",
             "grid-mirror", "grid-constant", "grid-wrap"]
    HELP = ("<p>Slope (tangent) from a second order polynomial fitted to "
            "3x3 neighbourhoods (Evans method, <code>GridObject.evansslope"
            "</code>). Less sensitive to noise than gradient8.</p>"
            "<p>Optionally outputs the partial derivatives dz/dx and dz/dy."
            "</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_enum("MODE", "Edge handling mode", self.MODES, 0,
                      advanced=True)
        self.add_bool("MODIFIED", "Modified (weak smoothing first, Shary et "
                      "al. 2002)", False)
        self.add_raster_out("OUTPUT", "Slope (tangent)")
        self.add_raster_out("FX", "Partial derivative dz/dx", optional=True,
                            default_on=False)
        self.add_raster_out("FY", "Partial derivative dz/dy", optional=True,
                            default_on=False)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        mode = self.MODES[self.parameterAsEnum(parameters, "MODE", context)]
        modified = self.parameterAsBool(parameters, "MODIFIED", context)
        self.check(feedback, 20, "Computing Evans slope...")
        slope = grid.evansslope(mode=mode, modified=modified)
        results = {}
        self.write(results, parameters, context, "OUTPUT", slope, grid, crs)
        if self.out_path(parameters, "FX", context) or \
                self.out_path(parameters, "FY", context):
            fx, fy = grid.evansslope(partial_derivatives=True, mode=mode,
                                     modified=modified)
            nan = np.isnan(grid.z)
            fxz = np.asarray(fx.z, dtype=np.float32)
            fyz = np.asarray(fy.z, dtype=np.float32)
            fxz[nan] = np.nan
            fyz[nan] = np.nan
            self.write(results, parameters, context, "FX", fxz, grid, crs)
            self.write(results, parameters, context, "FY", fyz, grid, crs)
        return results


class Aspect(TopoToolboxAlgorithm):
    NAME = "aspect"
    DISPLAY = "Aspect"
    GROUP_ID = "dem"
    TAGS = "exposition,orientation"
    HELP = ("<p>Slope exposition in degrees clockwise from north "
            "(<code>GridObject.aspect</code>). Optionally classified into 8 "
            "classes following Gómez-Plaza et al. (2001): "
            "1=N, 2=NW, 3=NE, 4=W, 5=E, 6=SW, 7=SE, 8=S.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_bool("CLASSIFY", "Classify (8 classes)", False)
        self.add_raster_out("OUTPUT", "Aspect")

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        classify = self.parameterAsBool(parameters, "CLASSIFY", context)
        self.check(feedback, 20, "Computing aspect...")
        nan = np.isnan(grid.z)
        if classify:
            # NaN cannot be classified: compute on a gap-filled copy and
            # mask NoData afterwards
            work = grid.duplicate_with_new_data(
                np.where(nan, np.nanmean(grid.z), grid.z).astype(np.float32))
            cls = work.aspect(classify=True)
            out = np.asarray(cls.z, dtype=np.int16)
            out[nan] = 0
            results = {}
            self.write(results, parameters, context, "OUTPUT", out, grid, crs,
                       nodata=0)
            return results
        out = grid.aspect(classify=False)
        z = np.asarray(out.z, dtype=np.float32)
        z[nan] = np.nan
        results = {}
        self.write(results, parameters, context, "OUTPUT", z, grid, crs)
        return results


class Prominence(TopoToolboxAlgorithm):
    NAME = "prominence"
    DISPLAY = "Peak prominence"
    GROUP_ID = "dem"
    TAGS = "peaks,summits,mountains"
    HELP = ("<p>Finds peaks and their topographic prominence "
            "(<code>GridObject.prominence</code>). The algorithm iteratively "
            "finds the next most prominent peak and stops when the prominence "
            "drops below the tolerance (in elevation units). It can take a "
            "while on large DEMs.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_number("TOLERANCE", "Minimum prominence (tolerance)", 100.0,
                        0.0)
        self.add_bool("HYBRID", "Use hybrid reconstruction", True,
                      advanced=True)
        self.add_sink("OUTPUT", "Peaks", SRC_POINT)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        tol = self.parameterAsDouble(parameters, "TOLERANCE", context)
        hybrid = self.parameterAsBool(parameters, "HYBRID", context)
        self.check(feedback, 10, "Computing prominence...")
        prom, coords = grid.prominence(tol, use_hybrid=hybrid)
        xs, ys = np.asarray(coords[0]), np.asarray(coords[1])
        cols, rows = apply_inverse(grid.transform, xs, ys)
        rows = np.rint(np.asarray(rows)).astype(np.int64)
        cols = np.rint(np.asarray(cols)).astype(np.int64)
        px, py = pixel_centers(grid, rows, cols)
        fields = make_fields([("rank", "int"), ("prominence", "double"),
                              ("elevation", "double"), ("row", "int"),
                              ("col", "int")])
        sink, dest = self.sink(parameters, "OUTPUT", context, fields,
                               Qgis.WkbType.Point, crs)
        for i in range(len(prom)):
            z = grid.z[rows[i], cols[i]] if (0 <= rows[i] < grid.z.shape[0]
                                             and 0 <= cols[i] <
                                             grid.z.shape[1]) else np.nan
            sink.addFeature(point_feature(
                fields, px[i], py[i],
                [i + 1, py_value(prom[i], "double"), py_value(z, "double"),
                 int(rows[i]), int(cols[i])]))
        feedback.pushInfo("{} peak(s) found.".format(len(prom)))
        return {"OUTPUT": dest}


class Hillshade(TopoToolboxAlgorithm):
    NAME = "hillshade"
    DISPLAY = "Hillshade"
    GROUP_ID = "dem"
    TAGS = "shaded relief,illumination"
    HELP = ("<p>Hillshade of the DEM (<code>GridObject.hillshade</code>). "
            "Values range from 0 (dark) to 1 (bright).</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_number("AZIMUTH", "Azimuth of the light source (degrees "
                        "clockwise from north)", 315.0, 0.0, 360.0)
        self.add_number("ALTITUDE", "Altitude of the light source (degrees)",
                        60.0, 0.0, 90.0)
        self.add_number("EXAGGERATE", "Vertical exaggeration", 1.0, 0.0)
        self.add_bool("FUSED", "Fused computation (less memory)", True,
                      advanced=True)
        self.add_raster_out("OUTPUT", "Hillshade")

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        self.check(feedback, 20, "Computing hillshade...")
        out = grid.hillshade(
            azimuth=self.parameterAsDouble(parameters, "AZIMUTH", context),
            altitude=self.parameterAsDouble(parameters, "ALTITUDE", context),
            exaggerate=self.parameterAsDouble(parameters, "EXAGGERATE",
                                              context),
            fused=self.parameterAsBool(parameters, "FUSED", context))
        z = np.asarray(out.z, dtype=np.float32)
        z[np.isnan(grid.z)] = np.nan
        results = {}
        self.write(results, parameters, context, "OUTPUT", z, grid, crs)
        return results


class ZScore(TopoToolboxAlgorithm):
    NAME = "zscore"
    DISPLAY = "Z-score (standardise raster)"
    GROUP_ID = "dem"
    TAGS = "normalize,standardize"
    HELP = ("<p>Centres the values to mean 0 and scales them to standard "
            "deviation 1 (<code>GridObject.zscore</code>).</p>")

    def initAlgorithm(self, config=None):
        self.add_dem("DEM", "Input raster")
        self.add_raster_out("OUTPUT", "Z-score")

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        out = grid.zscore(dtype=np.float64)
        results = {}
        self.write(results, parameters, context, "OUTPUT", out, grid, crs)
        return results


class ShuffleLabel(TopoToolboxAlgorithm):
    NAME = "shufflelabel"
    DISPLAY = "Shuffle labels"
    GROUP_ID = "dem"
    TAGS = "labels,basins,random,colour"
    HELP = ("<p>Randomly reassigns the labels of a label raster (e.g. "
            "drainage basins) so that neighbouring labels get different "
            "colours (<code>GridObject.shufflelabel</code>). NoData stays "
            "NoData.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem("DEM", "Label raster")
        self.add_number("SEED", "Random seed (-1 = random)", -1, -1,
                        integer=True)
        self.add_raster_out("OUTPUT", "Shuffled labels")

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        seed = self.parameterAsInt(parameters, "SEED", context)
        nan = np.isnan(grid.z)
        out = grid.shufflelabel(seed=None if seed < 0 else seed)
        z = np.asarray(out.z, dtype=np.float32)
        z[nan] = np.nan
        results = {}
        self.write(results, parameters, context, "OUTPUT", z, grid, crs)
        return results


class Crop(TopoToolboxAlgorithm):
    NAME = "crop"
    DISPLAY = "Crop grid"
    GROUP_ID = "dem"
    TAGS = "clip,subset,extent"
    MODES = ["coordinate", "percent", "pixel"]
    HELP = ("<p>Crops the raster (<code>GridObject.crop</code>).</p><ul>"
            "<li><b>coordinate</b>: use the extent parameter (clamped to the "
            "raster extent).</li><li><b>percent</b>: left/right/top/bottom "
            "between 0 and 1 of the raster width/height.</li><li><b>pixel"
            "</b>: column (left/right) and row (top/bottom) indices.</li>"
            "</ul>")

    def initAlgorithm(self, config=None):
        self.add_dem("DEM", "Raster")
        self.add_enum("MODE", "Crop mode", ["coordinates (use the extent)",
                                            "percent (0-1)",
                                            "pixel indices"], 0)
        self.addParameter(QgsProcessingParameterExtent(
            "EXTENT", "Extent (coordinate mode)", optional=True))
        self.add_number("LEFT", "Left (percent / column)", 0.0, 0.0)
        self.add_number("RIGHT", "Right (percent / column)", 1.0, 0.0)
        self.add_number("TOP", "Top (percent / row)", 0.0, 0.0)
        self.add_number("BOTTOM", "Bottom (percent / row)", 1.0, 0.0)
        self.add_raster_out("OUTPUT", "Cropped raster")

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        mode = self.MODES[self.parameterAsEnum(parameters, "MODE", context)]
        if mode == "coordinate":
            ext = self.parameterAsExtent(parameters, "EXTENT", context, crs)
            if ext is None or ext.isNull() or ext.isEmpty():
                raise QgsProcessingException(
                    "Please give an extent for the coordinate mode.")
            left, right, bottom, top = grid.extent
            l = min(max(ext.xMinimum(), left), right)
            r = min(max(ext.xMaximum(), left), right)
            b = min(max(ext.yMinimum(), bottom), top)
            t = min(max(ext.yMaximum(), bottom), top)
            if r - l < grid.cellsize or t - b < grid.cellsize:
                raise QgsProcessingException(
                    "The extent does not overlap the raster.")
            out = grid.crop(l, r, t, b, "coordinate")
        else:
            vals = [self.parameterAsDouble(parameters, k, context)
                    for k in ("LEFT", "RIGHT", "TOP", "BOTTOM")]
            if mode == "pixel":
                vals = [int(round(v)) for v in vals]
            out = grid.crop(vals[0], vals[1], vals[2], vals[3], mode)
        if out.z.size == 0 or min(out.z.shape) == 0:
            raise QgsProcessingException("The cropped raster is empty.")
        results = {}
        self.write(results, parameters, context, "OUTPUT", out, out, crs)
        return results


class Resample(TopoToolboxAlgorithm):
    NAME = "resample"
    DISPLAY = "Resample grid"
    GROUP_ID = "dem"
    TAGS = "resolution,cell size,aggregate"
    HELP = ("<p>Changes the cell size (<code>GridObject.resample</code>, "
            "rasterio). The raster needs a valid CRS.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem("DEM", "Raster")
        self.add_number("RESOLUTION", "New cell size (map units)", 30.0,
                        0.0)
        self.add_enum("RESAMPLING", "Resampling method", RESAMPLING, 1)
        self.add_raster_out("OUTPUT", "Resampled raster")

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        if grid.georef is None:
            raise QgsProcessingException("The raster has no valid CRS.")
        res = self.parameterAsDouble(parameters, "RESOLUTION", context)
        if res <= 0:
            raise QgsProcessingException("The cell size must be positive.")
        rs = _resampling(self.parameterAsEnum(parameters, "RESAMPLING",
                                              context))
        self.check(feedback, 20, "Resampling...")
        out = grid.resample(res, rs)
        results = {}
        self.write(results, parameters, context, "OUTPUT", out, out, crs)
        return results


class Reproject(TopoToolboxAlgorithm):
    NAME = "reproject"
    DISPLAY = "Reproject grid"
    GROUP_ID = "dem"
    TAGS = "warp,projection,crs,utm"
    HELP = ("<p>Reprojects the raster to another CRS "
            "(<code>GridObject.reproject</code>, rasterio). Leave the cell "
            "size at 0 to let rasterio choose one.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem("DEM", "Raster")
        self.addParameter(QgsProcessingParameterCrs("TARGET_CRS",
                                                    "Target CRS",
                                                    "EPSG:4326"))
        self.add_number("RESOLUTION", "Cell size in target units (0 = "
                        "automatic)", 0.0, 0.0)
        self.add_enum("RESAMPLING", "Resampling method", RESAMPLING, 1)
        self.add_raster_out("OUTPUT", "Reprojected raster")

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        if grid.georef is None:
            raise QgsProcessingException("The raster has no valid CRS.")
        target = self.parameterAsCrs(parameters, "TARGET_CRS", context)
        rcrs = qgs_crs_to_rasterio(target, feedback)
        if rcrs is None:
            raise QgsProcessingException("Unsupported target CRS.")
        res = self.parameterAsDouble(parameters, "RESOLUTION", context)
        rs = _resampling(self.parameterAsEnum(parameters, "RESAMPLING",
                                              context))
        self.check(feedback, 20, "Reprojecting...")
        out = grid.reproject(rcrs, res if res > 0 else None, rs)
        results = {}
        self.write(results, parameters, context, "OUTPUT", out, out, target)
        return results


class AuxiliaryTopography(TopoToolboxAlgorithm):
    NAME = "auxiliarytopography"
    DISPLAY = "Auxiliary topography (flat routing surface)"
    GROUP_ID = "dem"
    TAGS = "flats,carving,gwdt"
    HELP = ("<p>Computes the auxiliary topography used to route flow "
            "through flats (<code>GridObject.auxiliary_topography</code>): "
            "a geodesic distance surface inside flats, the sink-filled DEM "
            "and the flat identification codes.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_bool("HYBRID", "Use hybrid reconstruction", True,
                      advanced=True)
        self.add_raster_out("AUX", "Auxiliary topography")
        self.add_raster_out("FILLED", "Filled DEM", optional=True,
                            default_on=False)
        self.add_raster_out("FLATS", "Flats codes", optional=True,
                            default_on=False)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        hybrid = self.parameterAsBool(parameters, "HYBRID", context)
        self.check(feedback, 20, "Computing auxiliary topography...")
        aux, filled, flats = grid.auxiliary_topography(hybrid=hybrid)
        nan = np.isnan(grid.z)
        aux = np.asarray(aux, dtype=np.float32)
        aux[nan] = np.nan
        results = {}
        self.write(results, parameters, context, "AUX", aux, grid, crs)
        self.write(results, parameters, context, "FILLED",
                   np.asarray(filled, dtype=np.float32), grid, crs)
        self.write(results, parameters, context, "FLATS",
                   np.asarray(flats, dtype=np.int32), grid, crs)
        return results


class GridInfo(TopoToolboxAlgorithm):
    NAME = "gridinfo"
    DISPLAY = "Grid information"
    GROUP_ID = "data"
    TAGS = "info,metadata,statistics"
    HELP = ("<p>Reports the properties of a raster as TopoToolbox sees it "
            "(<code>GridObject.info</code>): size, cell size, bounds, CRS and "
            "value range.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem("DEM", "Raster")
        for name, desc in (("ROWS", "Rows"), ("COLUMNS", "Columns"),
                           ("CELLSIZE", "Cell size"), ("MIN", "Minimum"),
                           ("MAX", "Maximum"), ("NODATA", "NoData cells")):
            self.addOutput(QgsProcessingOutputNumber(name, desc))
        self.addOutput(QgsProcessingOutputString("INFO", "Information"))

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        z = np.asarray(grid.z)
        nan = int(np.isnan(z).sum())
        info = [
            "name: {}".format(grid.name),
            "path: {}".format(grid.path),
            "rows: {}".format(grid.rows),
            "cols: {}".format(grid.columns),
            "cellsize: {}".format(grid.cellsize),
            "bounds: {}".format(grid.bounds),
            "transform: {}".format(tuple(grid.transform)[:6]),
            "coordinate system: {}".format(
                crs.authid() or crs.description()),
            "geographic: {}".format(crs.isGeographic()),
            "memory order: {}".format("C (row major)"
                                      if z.flags.c_contiguous else "F"),
            "minimum z-value: {}".format(float(np.nanmin(z))),
            "maximum z-value: {}".format(float(np.nanmax(z))),
            "NoData cells: {}".format(nan),
        ]
        text = "\n".join(info)
        feedback.pushInfo(text)
        return {"ROWS": grid.rows, "COLUMNS": grid.columns,
                "CELLSIZE": grid.cellsize, "MIN": float(np.nanmin(z)),
                "MAX": float(np.nanmax(z)), "NODATA": nan, "INFO": text}


ALGORITHMS = [FillSinks, IdentifyFlats, ExcessTopography, Filter, Gradient8,
              Curvature, Dilate, Erode, EvansSlope, Aspect, Prominence,
              Hillshade, ZScore, ShuffleLabel, Crop, Resample, Reproject,
              AuxiliaryTopography, GridInfo]
