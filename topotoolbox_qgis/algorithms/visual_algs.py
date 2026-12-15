# -*- coding: utf-8 -*-
"""Terrain visualisation: topographic openness and Red Relief Image Maps."""

import math

import numpy as np

from qgis.core import Qgis, QgsProcessingException

from .base import TopoToolboxAlgorithm, plugin_footer, PLUGIN_URL
from ..io_utils import write_multiband

# 8 directions (row step, column step): N, NE, E, SE, S, SW, W, NW
DIRECTIONS = [(-1, 0), (-1, 1), (0, 1), (1, 1),
              (1, 0), (1, -1), (0, -1), (-1, -1)]

AUTO_RADIUS_CELLS = 30
MAX_STEPS_WARNING = 500

OPENNESS_REF = (
    "<p>Yokoyama, R., Shirasawa, M. and Pike, R. J. (2002): Visualizing "
    "topography by openness: a new application of image processing to "
    "digital elevation models. <i>Photogrammetric Engineering and Remote "
    "Sensing</i>, 68(3), 257–265.</p>")

RRIM_REF = (
    "<p>Chiba, T., Kaneta, S. and Suzuki, Y. (2008): Red Relief Image Map: "
    "new visualization method for three dimensional data. <i>The "
    "International Archives of the Photogrammetry, Remote Sensing and "
    "Spatial Information Sciences</i>, XXXVII(B2), 1071–1076.</p>"
    "<p><b>Note:</b> the Red Relief Image Map method was developed by Asia "
    "Air Survey Co., Ltd., which holds rights (patents/trademarks) on it. "
    "This open implementation is meant for research and education; check "
    "the conditions before commercial use.</p>")

RADIUS_HELP = (
    "<p><b>Search radius</b> (map units) is the distance L along which the "
    "horizon is searched in each of the 8 directions. 0 = automatic "
    "({} × cell size). Larger radii emphasise larger landforms and take "
    "longer (the time grows linearly with the radius in cells).</p>"
    .format(AUTO_RADIUS_CELLS))


def search_steps(radius, cellsize):
    """Number of steps along orthogonal and diagonal directions."""
    return (int(math.floor(radius / cellsize + 1e-9)),
            int(math.floor(radius / (cellsize * math.sqrt(2.0)) + 1e-9)))


def openness(z, cellsize, radius, check=None):
    """Positive and negative topographic openness (degrees).

    Yokoyama et al. (2002): for each of 8 directions the maximum (minimum)
    elevation angle of the terrain within distance ``radius`` is found;
    positive openness is the mean of (90 - max angle), negative openness the
    mean of (90 + min angle).  Directions leaving the grid immediately (at
    the border) and NoData cells are ignored.  ``check(fraction)`` is called
    regularly for progress/cancellation.
    """
    z = np.asarray(z, dtype=np.float64)
    rows, cols = z.shape
    n_orth, n_diag = search_steps(radius, cellsize)
    if n_orth < 1:
        raise QgsProcessingException(
            "The search radius must be at least one cell ({:g} map units)."
            .format(cellsize))
    pad = n_orth
    zp = np.pad(z, pad, mode="constant", constant_values=np.nan)
    pos_sum = np.zeros(z.shape)
    neg_sum = np.zeros(z.shape)
    count = np.zeros(z.shape, dtype=np.int16)
    total = 4 * n_orth + 4 * max(n_diag, 0)
    done = 0
    tmax = np.empty(z.shape)
    tmin = np.empty(z.shape)
    with np.errstate(invalid="ignore"):
        for dr, dc in DIRECTIONS:
            diagonal = dr != 0 and dc != 0
            n = n_diag if diagonal else n_orth
            if n < 1:
                continue
            step = cellsize * (math.sqrt(2.0) if diagonal else 1.0)
            tmax.fill(-np.inf)
            tmin.fill(np.inf)
            for k in range(1, n + 1):
                r0 = pad + k * dr
                c0 = pad + k * dc
                t = (zp[r0:r0 + rows, c0:c0 + cols] - z) / (k * step)
                np.fmax(tmax, t, out=tmax)
                np.fmin(tmin, t, out=tmin)
                done += 1
                if check is not None and (done % 8 == 0):
                    check(done / float(total))
            valid = np.isfinite(tmax)
            pos_sum += np.where(valid, 90.0 - np.degrees(np.arctan(tmax)),
                                0.0)
            neg_sum += np.where(valid, 90.0 + np.degrees(np.arctan(tmin)),
                                0.0)
            count += valid
    with np.errstate(invalid="ignore", divide="ignore"):
        pos = pos_sum / count
        neg = neg_sum / count
    bad = (count == 0) | np.isnan(z)
    pos[bad] = np.nan
    neg[bad] = np.nan
    return pos, neg


def slope_degrees(grid):
    """Slope in degrees (Evans 3x3 polynomial, as GridObject.evansslope)."""
    s = np.asarray(grid.evansslope().z, dtype=np.float64)
    return np.degrees(np.arctan(s))


def scale_fixed(a, lo, hi):
    return (np.clip(a, lo, hi) - lo) / max(hi - lo, 1e-12)


def scale_percentiles(a, p_lo, p_hi):
    finite = np.isfinite(a)
    if not finite.any():
        return np.zeros_like(a)
    lo, hi = np.percentile(a[finite], [p_lo, p_hi])
    if not (np.isfinite(lo) and np.isfinite(hi)) or hi <= lo:
        lo, hi = float(np.nanmin(a)), float(np.nanmax(a))
        if hi <= lo:
            hi = lo + 1.0
    return scale_fixed(a, lo, hi)


class _OpennessBase(TopoToolboxAlgorithm):
    GROUP_ID = "visual"
    ICON = "visual.svg"
    FOOTER = plugin_footer()
    HELP_URL = PLUGIN_URL

    def add_radius(self):
        self.add_number("RADIUS", "Search radius (map units, 0 = automatic)",
                        0.0, 0.0)

    def radius_and_openness(self, parameters, context, feedback, grid,
                            p0, p1):
        cs = float(grid.cellsize)
        radius = self.parameterAsDouble(parameters, "RADIUS", context)
        if radius <= 0:
            radius = AUTO_RADIUS_CELLS * cs
        n_orth, _ = search_steps(radius, cs)
        feedback.pushInfo("Search radius {:g} map units = {} cells.".format(
            radius, n_orth))
        if n_orth > MAX_STEPS_WARNING:
            feedback.pushWarning(
                "The radius spans {} cells; this can take a long time."
                .format(n_orth))

        def check(fraction):
            self.check(feedback, p0 + (p1 - p0) * fraction)

        self.check(feedback, p0, "Computing topographic openness...")
        return openness(grid.z, cs, radius, check)


class TopographicOpenness(_OpennessBase):
    NAME = "openness"
    DISPLAY = "Topographic openness (positive / negative)"
    TAGS = ("openness,positive openness,negative openness,visualisation,"
            "ridge,valley,yokoyama,rrim")
    HELP = ("<p>Positive and negative topographic openness in degrees "
            "(Yokoyama et al. 2002), computed in 8 directions.</p>"
            "<p>Positive openness is high on ridges and summits, negative "
            "openness is high in valleys and depressions; both are 90° on "
            "flat ground. The ridge–valley index is (positive − negative) / "
            "2.</p>" + RADIUS_HELP + OPENNESS_REF)

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_radius()
        self.add_raster_out("POSITIVE", "Positive openness (degrees)")
        self.add_raster_out("NEGATIVE", "Negative openness (degrees)")
        self.add_raster_out("RIDGE_VALLEY", "Ridge-valley index (degrees)",
                            optional=True, default_on=False)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        pos, neg = self.radius_and_openness(parameters, context, feedback,
                                            grid, 5, 90)
        self.check(feedback, 92, "Writing outputs...")
        results = {}
        self.write(results, parameters, context, "POSITIVE",
                   pos.astype(np.float32), grid, crs)
        self.write(results, parameters, context, "NEGATIVE",
                   neg.astype(np.float32), grid, crs)
        self.write(results, parameters, context, "RIDGE_VALLEY",
                   ((pos - neg) / 2.0).astype(np.float32), grid, crs)
        return results


class RedReliefImageMap(_OpennessBase):
    NAME = "rrim"
    DISPLAY = "Red Relief Image Map (RRIM)"
    TAGS = ("rrim,red relief,red relief image map,openness,slope,"
            "visualisation,hillshade,lidar,archaeology")
    MODES = ["Classic red RRIM (slope → red saturation, ridge–valley → "
             "brightness)",
             "Analysis RGB (R = slope, G = positive openness, B = negative "
             "openness)"]
    HELP = ("<p>Red Relief Image Map (Chiba et al. 2008) from slope and "
            "topographic openness. No SAGA needed: openness is computed "
            "directly (Yokoyama et al. 2002) and slope with the Evans 3×3 "
            "method.</p>"
            "<p><b>Classic red RRIM</b>: hue is fixed to red, the slope "
            "(0 … maximum slope) controls the saturation, and the ridge–"
            "valley index (positive − negative openness) / 2, stretched "
            "between the given percentiles, controls the brightness. Steep "
            "slopes are deep red, ridges bright, valleys dark.</p>"
            "<p><b>Analysis RGB</b>: R = slope, G = positive openness, "
            "B = negative openness, each stretched to 0–1.</p>"
            "<p>Output: an RGB GeoTIFF (8-bit with an alpha band for NoData, "
            "or Float32 0–1; the 8-bit image is recommended for display, since QGIS "
            "stretches each Float32 band separately). Use a DEM in a projected "
            "CRS in metres.</p>"
            + RADIUS_HELP + OPENNESS_REF + RRIM_REF)

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_radius()
        self.add_enum("MODE", "Colour mode", self.MODES, 0)
        self.add_number("SLOPE_MAX", "Slope giving full colour (degrees)",
                        60.0, 1.0, 90.0)
        self.add_number("P_LOW", "Lower percentile for the openness stretch",
                        2.0, 0.0, 50.0)
        self.add_number("P_HIGH", "Upper percentile for the openness "
                        "stretch", 98.0, 50.0, 100.0)
        self.add_bool("BYTE", "Write 8-bit RGB (otherwise Float32 0–1)",
                      True)
        self.add_raster_out("OUTPUT", "Red Relief Image Map")
        self.add_raster_out("SLOPE", "Slope (degrees)", optional=True,
                            default_on=False)
        self.add_raster_out("POSITIVE", "Positive openness (degrees)",
                            optional=True, default_on=False)
        self.add_raster_out("NEGATIVE", "Negative openness (degrees)",
                            optional=True, default_on=False)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        mode = self.parameterAsEnum(parameters, "MODE", context)
        slope_max = self.parameterAsDouble(parameters, "SLOPE_MAX", context)
        p_lo = self.parameterAsDouble(parameters, "P_LOW", context)
        p_hi = self.parameterAsDouble(parameters, "P_HIGH", context)
        if p_hi <= p_lo:
            raise QgsProcessingException(
                "The upper percentile must be larger than the lower one.")
        as_byte = self.parameterAsBool(parameters, "BYTE", context)

        self.check(feedback, 2, "Computing slope...")
        slope = slope_degrees(grid)
        pos, neg = self.radius_and_openness(parameters, context, feedback,
                                            grid, 5, 85)
        self.check(feedback, 87, "Composing the image...")
        nodata = np.isnan(np.asarray(grid.z)) | np.isnan(pos)
        sat = scale_fixed(slope, 0.0, slope_max)
        if mode == 0:
            value = scale_percentiles((pos - neg) / 2.0, p_lo, p_hi)
            red = value
            green = blue = value * (1.0 - sat)
        else:
            red = sat
            green = scale_percentiles(pos, p_lo, p_hi)
            blue = scale_percentiles(neg, p_lo, p_hi)
        bands = []
        for b in (red, green, blue):
            b = np.clip(np.nan_to_num(b, nan=0.0), 0.0, 1.0)
            if as_byte:
                b = np.round(b * 255.0).astype(np.uint8)
                b[nodata] = 0
            else:
                b = b.astype(np.float32)
                b[nodata] = np.nan
            bands.append(b)

        results = {}
        path = self.out_path(parameters, "OUTPUT", context)
        if path:
            if as_byte:
                alpha = np.where(nodata, 0, 255).astype(np.uint8)
                write_multiband(path, bands, grid.transform, crs,
                                Qgis.DataType.Byte, rgb=True, alpha=alpha)
            else:
                write_multiband(path, bands, grid.transform, crs,
                                Qgis.DataType.Float32, rgb=True)
            results["OUTPUT"] = path
        self.check(feedback, 95, "Writing optional outputs...")
        slope_out = slope.astype(np.float32)
        slope_out[np.isnan(np.asarray(grid.z))] = np.nan
        self.write(results, parameters, context, "SLOPE", slope_out, grid,
                   crs)
        self.write(results, parameters, context, "POSITIVE",
                   pos.astype(np.float32), grid, crs)
        self.write(results, parameters, context, "NEGATIVE",
                   neg.astype(np.float32), grid, crs)
        return results


ALGORITHMS = [TopographicOpenness, RedReliefImageMap]
