# -*- coding: utf-8 -*-
"""Data loading and utility algorithms (topotoolbox.utils)."""

import os
import tempfile

import numpy as np

from qgis.core import (
    QgsCoordinateReferenceSystem,
    QgsProcessingException,
    QgsProcessingOutputString,
    QgsProcessingParameterCrs,
    QgsProcessingParameterExtent,
    QgsProcessingParameterString,
)

from .base import TopoToolboxAlgorithm
from .grid_algs import RESAMPLING, _resampling
from ..io_utils import ttb, rasterio_crs_to_qgs, qgs_crs_to_rasterio

EXAMPLE_DEMS = ["bigtujunga", "greenriver", "kedarnath", "kunashiri",
                "perfectworld", "taalvolcano", "taiwan", "tibet"]
OPEN_TOPO_DATASETS = ["SRTMGL3", "SRTMGL1", "SRTMGL1_E", "AW3D30",
                      "AW3D30_E", "SRTM15Plus", "NASADEM", "COP30", "COP90",
                      "EU_DTM", "GEDI_L3", "GEBCOIceTopo", "GEBCOSubIceTopo",
                      "CA_MRDEM_DTM", "CA_MRDEM_DSM"]


class _NoDemInput(TopoToolboxAlgorithm):
    GROUP_ID = "data"

    def write_loaded(self, parameters, context, feedback, grid, results,
                     name="OUTPUT", target_crs=None):
        crs = rasterio_crs_to_qgs(grid.georef)
        if target_crs is not None and target_crs.isValid() and \
                grid.georef is not None and target_crs != crs:
            rcrs = qgs_crs_to_rasterio(target_crs, feedback)
            if rcrs is None:
                raise QgsProcessingException("Unsupported target CRS.")
            self.check(feedback, 70, "Reprojecting to {}...".format(
                target_crs.authid()))
            grid = grid.reproject(rcrs, None, _resampling(
                self.parameterAsEnum(parameters, "RESAMPLING", context)))
            crs = target_crs
        z = np.asarray(grid.z, dtype=np.float32)
        self.write(results, parameters, context, name, z, grid, crs)
        feedback.pushInfo("{} x {} cells, cell size {}".format(
            z.shape[0], z.shape[1], grid.cellsize))
        return results


class LoadExampleDEM(_NoDemInput):
    NAME = "loadexampledem"
    DISPLAY = "Load example DEM"
    TAGS = "example,sample data,download,bigtujunga,taiwan"
    HELP = ("<p>Downloads one of the TopoToolbox example DEMs from GitHub "
            "(<code>load_dem</code>) and saves it as a raster. Downloaded "
            "files are cached (see 'Manage example data cache').</p>")

    def initAlgorithm(self, config=None):
        self.add_enum("NAME", "Example DEM", EXAMPLE_DEMS, 0)
        self.addParameter(QgsProcessingParameterString(
            "OTHER", "Other DEM name (overrides the list)", "",
            optional=True))
        self.add_bool("CACHE", "Use the local cache", True)
        self.add_raster_out("OUTPUT", "Example DEM")

    def prepareAlgorithm(self, parameters, context, feedback):
        ttb()
        self._plan_output_folder(parameters, context, feedback)
        return True

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        name = (self.parameterAsString(parameters, "OTHER", context) or
                "").strip()
        if not name:
            name = EXAMPLE_DEMS[self.parameterAsEnum(parameters, "NAME",
                                                     context)]
        self.check(feedback, 10, "Downloading '{}'...".format(name))
        try:
            grid = tt.load_dem(name, cache=self.parameterAsBool(
                parameters, "CACHE", context))
        except ValueError as err:
            raise QgsProcessingException(str(err))
        except OSError as err:
            raise QgsProcessingException(
                "Download failed ({}). Check the internet connection."
                .format(err))
        return self.write_loaded(parameters, context, feedback, grid, {})


class LoadOpenTopography(_NoDemInput):
    NAME = "loadopentopography"
    DISPLAY = "Download DEM from OpenTopography"
    TAGS = "opentopography,srtm,copernicus,alos,nasadem,download,global dem"
    HELP = ("<p>Downloads a global DEM from the OpenTopography API "
            "(<code>load_opentopography</code>). An API key is required "
            "(free at opentopography.org, MyOpenTopo dashboard); "
            "'demoapikeyot2022' works for tests with limits.</p><p>The "
            "extent is converted to WGS 84. Global DEMs come in geographic "
            "coordinates: choose a projected target CRS (e.g. UTM) to use "
            "the DEM with the other tools.</p>")

    def initAlgorithm(self, config=None):
        self.addParameter(QgsProcessingParameterExtent("EXTENT", "Extent"))
        self.add_enum("DEM_TYPE", "Dataset", OPEN_TOPO_DATASETS, 0)
        self.addParameter(QgsProcessingParameterString(
            "API_KEY", "OpenTopography API key", "", optional=False))
        self.addParameter(QgsProcessingParameterCrs(
            "TARGET_CRS", "Reproject to (optional)", None, optional=True))
        self.add_enum("RESAMPLING", "Resampling for reprojection",
                      RESAMPLING, 1, advanced=True)
        self.add_raster_out("OUTPUT", "Downloaded DEM")

    def prepareAlgorithm(self, parameters, context, feedback):
        ttb()
        self._plan_output_folder(parameters, context, feedback)
        return True

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        wgs84 = QgsCoordinateReferenceSystem("EPSG:4326")
        ext = self.parameterAsExtent(parameters, "EXTENT", context, wgs84)
        if ext is None or ext.isEmpty():
            raise QgsProcessingException("Invalid extent.")
        key = (self.parameterAsString(parameters, "API_KEY", context) or
               "").strip()
        if not key:
            raise QgsProcessingException("An API key is required.")
        dem_type = OPEN_TOPO_DATASETS[self.parameterAsEnum(
            parameters, "DEM_TYPE", context)]
        tmp = tempfile.mkdtemp(prefix="ttb_opentopo_")
        path = os.path.join(tmp, "opentopo.tif")
        self.check(feedback, 10, "Downloading {} for {} ...".format(
            dem_type, ext.toString(4)))
        try:
            grid = tt.load_opentopography(
                south=ext.yMinimum(), north=ext.yMaximum(),
                west=ext.xMinimum(), east=ext.xMaximum(), api_key=key,
                dem_type=dem_type, save_path=path, overwrite=True)
        except (ValueError, ConnectionError, OSError) as err:
            raise QgsProcessingException(
                "OpenTopography download failed: {}".format(err))
        target = self.parameterAsCrs(parameters, "TARGET_CRS", context)
        return self.write_loaded(parameters, context, feedback, grid, {},
                                 target_crs=target)


class RandomDEM(_NoDemInput):
    NAME = "randomdem"
    DISPLAY = "Generate random DEM"
    TAGS = "random,synthetic,opensimplex,test data"
    HELP = ("<p>Generates a synthetic terrain with OpenSimplex noise "
            "(<code>gen_random</code>, needs the optional package "
            "'opensimplex') or a random 0/1 grid (<code>gen_random_bool"
            "</code>, square grids only). The grid's upper left corner is at "
            "the given origin.</p>")

    def initAlgorithm(self, config=None):
        self.add_enum("TYPE", "Type", ["terrain (OpenSimplex noise)",
                                       "random boolean (0/1)"], 0)
        self.add_number("ROWS", "Rows", 128, 3, integer=True)
        self.add_number("COLUMNS", "Columns", 128, 3, integer=True)
        self.add_number("CELLSIZE", "Cell size", 10.0, 0.0)
        self.add_number("HILLSIZE", "Hill size (smoothness)", 24, 1,
                        integer=True)
        self.add_number("SEED", "Seed", 3, 0, integer=True)
        self.addParameter(QgsProcessingParameterCrs(
            "CRS", "CRS", "EPSG:3857", optional=True))
        self.add_number("X0", "Origin X (upper left)", 0.0, advanced=True)
        self.add_number("Y0", "Origin Y (upper left)", 0.0, advanced=True)
        self.add_raster_out("OUTPUT", "Random DEM")

    def prepareAlgorithm(self, parameters, context, feedback):
        ttb()
        self._plan_output_folder(parameters, context, feedback)
        return True

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        from rasterio import Affine
        from rasterio.coords import BoundingBox
        rows = self.parameterAsInt(parameters, "ROWS", context)
        cols = self.parameterAsInt(parameters, "COLUMNS", context)
        cs = self.parameterAsDouble(parameters, "CELLSIZE", context)
        if cs <= 0:
            raise QgsProcessingException("The cell size must be positive.")
        kind = self.parameterAsEnum(parameters, "TYPE", context)
        self.check(feedback, 10, "Generating...")
        if kind == 0:
            try:
                grid = tt.gen_random(
                    hillsize=self.parameterAsInt(parameters, "HILLSIZE",
                                                 context),
                    rows=rows, columns=cols, cellsize=cs,
                    seed=self.parameterAsInt(parameters, "SEED", context))
            except ImportError:
                raise QgsProcessingException(
                    "The optional package 'opensimplex' is missing: install "
                    "it with Plugins > TopoToolbox > Install / check Python "
                    "dependencies.")
        else:
            if rows != cols:
                raise QgsProcessingException(
                    "gen_random_bool only supports square grids "
                    "(rows = columns).")
            import random
            random.seed(self.parameterAsInt(parameters, "SEED", context))
            grid = tt.gen_random_bool(rows=rows, columns=cols, cellsize=cs)
        x0 = self.parameterAsDouble(parameters, "X0", context)
        y0 = self.parameterAsDouble(parameters, "Y0", context)
        grid.transform = Affine(cs, 0.0, x0, 0.0, -cs, y0)
        grid.bounds = BoundingBox(x0, y0 - rows * cs, x0 + cols * cs, y0)
        crs = self.parameterAsCrs(parameters, "CRS", context)
        results = {}
        self.write(results, parameters, context, "OUTPUT",
                   np.asarray(grid.z, dtype=np.float32), grid, crs)
        return results


class ManageCache(_NoDemInput):
    NAME = "managecache"
    DISPLAY = "Manage example data cache"
    TAGS = "cache,clear,delete,downloads"
    HELP = ("<p>Lists or clears the cache folder used by 'Load example DEM'"
            " and OpenTopography downloads (<code>get_cache_contents</code>,"
            " <code>clear_cache</code>, <code>read_from_cache</code>).</p>"
            "<p>With a file name, 'load' writes that cached file as a raster."
            "</p>")

    def initAlgorithm(self, config=None):
        self.add_enum("ACTION", "Action", ["list the cache contents",
                                           "clear one file",
                                           "clear the whole cache",
                                           "load a cached file"], 0)
        self.addParameter(QgsProcessingParameterString(
            "FILENAME", "File name (e.g. bigtujunga.tif)", "",
            optional=True))
        self.add_raster_out("OUTPUT", "Loaded raster", optional=True,
                            default_on=False)
        self.addOutput(QgsProcessingOutputString("CACHE_DIR",
                                                 "Cache folder"))
        self.addOutput(QgsProcessingOutputString("CONTENTS",
                                                 "Cache contents"))

    def prepareAlgorithm(self, parameters, context, feedback):
        ttb()
        self._plan_output_folder(parameters, context, feedback)
        return True

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        action = self.parameterAsEnum(parameters, "ACTION", context)
        fname = (self.parameterAsString(parameters, "FILENAME", context) or
                 "").strip()
        from topotoolbox.utils import get_save_location
        folder = get_save_location()
        results = {"CACHE_DIR": folder}
        if action == 1:
            if not fname:
                raise QgsProcessingException("Give a file name.")
            if os.path.basename(fname) != fname:
                raise QgsProcessingException("Give a file name, not a path.")
            if not os.path.exists(os.path.join(folder, fname)):
                raise QgsProcessingException(
                    "'{}' is not in the cache.".format(fname))
            tt.clear_cache(fname)
            feedback.pushInfo("Deleted {}".format(fname))
        elif action == 2:
            tt.clear_cache()
            feedback.pushInfo("Cache cleared.")
        elif action == 3:
            if not fname:
                raise QgsProcessingException("Give a file name.")
            if not self.out_path(parameters, "OUTPUT", context):
                raise QgsProcessingException(
                    "Enable the 'Loaded raster' output.")
            grid = tt.read_from_cache(fname)
            self.write_loaded(parameters, context, feedback, grid, results)
        contents = []
        if os.path.isdir(folder):
            contents = sorted(os.listdir(folder))
        text = "\n".join(contents) if contents else "(empty)"
        feedback.pushInfo("Cache folder: {}\n{}".format(folder, text))
        results["CONTENTS"] = text
        return results


ALGORITHMS = [LoadExampleDEM, LoadOpenTopography, RandomDEM, ManageCache]
