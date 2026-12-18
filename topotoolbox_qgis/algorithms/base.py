# -*- coding: utf-8 -*-
"""Base class and shared parameter helpers for all TopoToolbox algorithms."""

import datetime
import os
import re
import traceback

import numpy as np

from qgis.core import (
    Qgis,
    QgsProcessingAlgorithm,
    QgsProcessingException,
    QgsProcessingOutputLayerDefinition,
    QgsProcessingParameterBand,
    QgsProcessingParameterBoolean,
    QgsProcessingParameterFile,
    QgsProcessingParameterString,
    QgsProject,
    QgsProperty,
    QgsSettings,
    QgsProcessingParameterEnum,
    QgsProcessingParameterFeatureSink,
    QgsProcessingParameterFeatureSource,
    QgsProcessingParameterFileDestination,
    QgsProcessingParameterNumber,
    QgsProcessingParameterRasterDestination,
    QgsProcessingParameterRasterLayer,
)
from qgis.PyQt.QtGui import QIcon

from .. import deps
from ..io_utils import (RasterInfo, read_grid, read_aligned, write_raster,
                        rasterize_source, ttb)
from .. import flow_utils

PLUGIN_DIR = os.path.dirname(os.path.dirname(__file__))

GROUPS = {
    "dem": "1 - DEM analysis (GridObject)",
    "flow": "2 - Flow routing (FlowObject)",
    "stream": "3 - Stream networks (StreamObject)",
    "profile": "4 - River profile analysis",
    "pps": "5 - Point patterns on streams (PPS)",
    "graphflood": "6 - GraphFlood hydrodynamics",
    "swath": "7 - Swath profiles",
    "data": "8 - Data and utilities",
    "visual": "9 - Visualization",
    "karst": "Karst landforms (dolines)",
}

FLAG_ADVANCED = Qgis.ProcessingParameterFlag.Advanced
NUM_DOUBLE = Qgis.ProcessingNumberParameterType.Double
NUM_INT = Qgis.ProcessingNumberParameterType.Integer
SRC_POINT = Qgis.ProcessingSourceType.VectorPoint
SRC_LINE = Qgis.ProcessingSourceType.VectorLine
SRC_POLYGON = Qgis.ProcessingSourceType.VectorPolygon
SRC_ANY_GEOM = Qgis.ProcessingSourceType.VectorAnyGeometry
SRC_VECTOR = Qgis.ProcessingSourceType.Vector

SINK_RESOLUTIONS = ["carve", "lcat"]
SINK_RESOLUTION_LABELS = [
    "carve - least cost auxiliary topography carving (default)",
    "lcat - fill + least cost auxiliary topography (flats only)",
]
STREAM_UNITS = ["pixels", "mapunits", "m2", "km2"]
STREAM_UNIT_LABELS = ["pixels (number of cells)",
                      "map units squared (projected CRS)",
                      "square metres (m2)", "square kilometres (km2)"]

HELP_FOOTER = (
    "<p><i>Powered by <a href='https://github.com/TopoToolbox/pytopotoolbox'>"
    "pytopotoolbox</a> (Schwanghart, Scherler, Kearney, Bringezu et al.). "
    "Please cite TopoToolbox when you publish results.</i></p>")

PLUGIN_URL = "https://github.com/cpenpen/topotoolbox-qgis#readme"


def plugin_footer(uses=None):
    """Help footer of the tools implemented in this plugin."""
    text = ("<p><i><b>Implemented in this QGIS plugin – not part of "
            "TopoToolbox.</b> ")
    if uses:
        text += ("It uses <a href='https://github.com/TopoToolbox/"
                 "pytopotoolbox'>pytopotoolbox</a> for {}. ".format(uses))
    text += ("Please cite the methods given above when you publish "
             "results.</i></p>")
    return text



class Canceled(Exception):
    """Raised internally when the user cancels the algorithm."""


# Parameters added to every tool: save all outputs in one folder per tool.
SAVE_OUTPUTS = "SAVE_OUTPUTS"
FOLDER_NAME = "OUTPUT_FOLDER_NAME"
FOLDER_LOCATION = "OUTPUT_LOCATION"
_SETTINGS = "topotoolbox_qgis/"
TEMPORARY = ("", "TEMPORARY_OUTPUT", "memory:")


def safe_name(text, fallback="outputs"):
    """A file / folder name that is valid on Windows, macOS and Linux."""
    text = re.sub(r"\([^)]*\)", "", str(text or ""))
    text = re.sub(r'[<>:"/\\|?*\x00-\x1f]', " ", text)
    text = re.sub(r"\s+", " ", text).strip(" .")
    return text[:80].rstrip(" .") or fallback


def plugin_version():
    try:
        with open(os.path.join(PLUGIN_DIR, "metadata.txt"),
                  encoding="utf-8") as f:
            for line in f:
                if line.startswith("version="):
                    return line.split("=", 1)[1].strip()
    except OSError:
        pass
    return "?"


def _sink_value(value):
    """Destination value as a plain string (None if not a string)."""
    if isinstance(value, QgsProcessingOutputLayerDefinition):
        prop = value.sink
        if prop.propertyType() != Qgis.PropertyType.Static:
            return None
        value = prop.staticValue()
    if value is None:
        return None
    return str(value)


class TopoToolboxAlgorithm(QgsProcessingAlgorithm):
    """Common behaviour of every algorithm of the provider."""

    def __init_subclass__(cls, **kwargs):
        # every tool gets the "save outputs in a folder" parameters, added
        # after its own parameters
        super().__init_subclass__(**kwargs)
        init = cls.__dict__.get("initAlgorithm")
        if init is None or getattr(init, "_ttb_wrapped", False):
            return

        def initAlgorithm(self, config=None, _init=init):
            depth = getattr(self, "_ttb_init_depth", 0)
            self._ttb_init_depth = depth + 1
            try:
                _init(self, config)
            finally:
                self._ttb_init_depth = depth
            if depth == 0:
                self.add_output_folder_params()
        initAlgorithm._ttb_wrapped = True
        initAlgorithm.__doc__ = init.__doc__
        cls.initAlgorithm = initAlgorithm

    NAME = ""
    DISPLAY = ""
    GROUP_ID = "dem"
    HELP = ""
    TAGS = ""
    ICON = "topotoolbox.svg"
    FOOTER = None  # None = "Powered by pytopotoolbox"
    HELP_URL = "https://topotoolbox.github.io/pytopotoolbox/"

    def __init__(self):
        super().__init__()
        self._rasters = {}
        self._vectors_needed = []
        self._redirect = {}
        self._out_dir = None

    # ----------------------------------------------------------- metadata
    def createInstance(self):
        return type(self)()

    def name(self):
        return self.NAME

    def displayName(self):
        return self.DISPLAY

    def group(self):
        return GROUPS[self.GROUP_ID]

    def groupId(self):
        return self.GROUP_ID

    def tags(self):
        base = ["topotoolbox", "geomorphology", "dem", "terrain"]
        return base + [t.strip() for t in self.TAGS.split(",") if t.strip()]

    def shortHelpString(self):
        return self.HELP + (self.FOOTER if self.FOOTER is not None
                            else HELP_FOOTER)

    def helpUrl(self):
        return self.HELP_URL

    def icon(self):
        return QIcon(os.path.join(PLUGIN_DIR, "icons", self.ICON))

    def canExecute(self):
        try:
            deps.topotoolbox_module()
        except ImportError as err:
            return (False,
                    "The Python package 'topotoolbox' is not available ({}). "
                    "Use Plugins > TopoToolbox > Install / check Python "
                    "dependencies.".format(err))
        return True, ""

    # ----------------------------------------------------- output folder
    def add_output_folder_params(self):
        if self.parameterDefinition(SAVE_OUTPUTS) is not None:
            return
        if not any(d.isDestination() for d in self.parameterDefinitions()):
            return
        st = QgsSettings()
        self.addParameter(QgsProcessingParameterBoolean(
            SAVE_OUTPUTS, "Save all outputs in a folder (one subfolder per "
            "tool)", st.value(_SETTINGS + "save_outputs", False, type=bool)))
        self.addParameter(QgsProcessingParameterString(
            FOLDER_NAME, "Folder name (empty = name of the QGIS project)",
            st.value(_SETTINGS + "folder_name", "", type=str), False, True))
        p = QgsProcessingParameterFile(
            FOLDER_LOCATION, "Create the folder in (empty = folder of the "
            "QGIS project)", Qgis.ProcessingFileParameterBehavior.Folder, "",
            st.value(_SETTINGS + "folder_location", "", type=str) or None,
            True)
        self.addParameter(p)

    def _plan_output_folder(self, parameters, context, feedback):
        """Outputs left as temporary go to <location>/<name>/<tool>/."""
        self._redirect = {}
        self._out_dir = None
        # only when the value is given (a dialog always gives it): scripts
        # and models that do not set it keep their usual outputs
        if SAVE_OUTPUTS not in parameters:
            return
        save = self.parameterAsBool(parameters, SAVE_OUTPUTS, context)
        name = (self.parameterAsString(parameters, FOLDER_NAME, context)
                if FOLDER_NAME in parameters else "") or ""
        location = (self.parameterAsFile(parameters, FOLDER_LOCATION,
                                         context)
                    if FOLDER_LOCATION in parameters else "") or ""
        st = QgsSettings()
        st.setValue(_SETTINGS + "save_outputs", bool(save))
        st.setValue(_SETTINGS + "folder_name", name.strip())
        st.setValue(_SETTINGS + "folder_location", location.strip())
        if not save:
            return
        project = context.project() or QgsProject.instance()
        has_file = project is not None and bool(project.fileName())
        if not name.strip():
            name = project.baseName() if has_file else ""
            if not name:
                name = "TopoToolbox outputs"
                feedback.pushWarning(
                    "The QGIS project has not been saved, so it has no name: "
                    "the folder is called '{}'. Save the project or type a "
                    "folder name.".format(name))
        if not location.strip():
            location = project.homePath() if has_file else ""
            if not location:
                location = os.path.expanduser("~")
                feedback.pushWarning(
                    "The QGIS project has not been saved: the folder is "
                    "created in {}.".format(location))
        base = os.path.join(location.strip(), safe_name(name))
        tool = safe_name(self.displayName(), self.name())
        out_dir = os.path.join(base, tool)
        k = 2
        while os.path.isdir(out_dir) and os.listdir(out_dir):
            out_dir = os.path.join(base, "{} ({})".format(tool, k))
            k += 1
        redirect = {}
        used = set()
        for d in self.parameterDefinitions():
            if not d.isDestination():
                continue
            key = d.name()
            optional = bool(d.flags() & Qgis.ProcessingParameterFlag.Optional)
            if key not in parameters:
                if optional and not d.createByDefault():
                    continue
                value = None
            else:
                value = parameters[key]
                if value is None:
                    continue  # optional output switched off
            sval = _sink_value(value) if value is not None else ""
            if sval is None or sval.strip() not in TEMPORARY and not \
                    sval.startswith("memory:"):
                continue  # the user chose a file: keep it
            ext = d.defaultFileExtension() or "dat"
            stem = safe_name(d.description(), key.lower()).replace(" ", "_")
            stem = stem.lower()
            fname = stem + "." + ext
            n = 2
            while fname in used:
                fname = "{}_{}.{}".format(stem, n, ext)
                n += 1
            used.add(fname)
            path = os.path.join(out_dir, fname)
            if isinstance(value, QgsProcessingOutputLayerDefinition):
                new = QgsProcessingOutputLayerDefinition(value)
                new.sink = QgsProperty.fromValue(path)
                redirect[key] = new
            else:
                redirect[key] = path
        if not redirect:
            return
        try:
            os.makedirs(out_dir, exist_ok=True)
        except OSError as err:
            raise QgsProcessingException(
                "Could not create the output folder {}: {}".format(out_dir,
                                                                   err))
        self._redirect = redirect
        self._out_dir = out_dir
        feedback.pushInfo("Outputs are saved in {}".format(out_dir))

    def _write_run_info(self, parameters, context, results):
        if not self._out_dir:
            return
        lines = ["Tool: {} (topotoolbox:{})".format(self.displayName(),
                                                  self.name()),
                 "Date: {}".format(datetime.datetime.now().strftime(
                     "%Y-%m-%d %H:%M:%S")),
                 "TopoToolbox QGIS plugin {}, QGIS {}".format(
                     plugin_version(), Qgis.version()),
                 "", "Parameters:"]
        for d in self.parameterDefinitions():
            if d.isDestination():
                continue
            value = parameters.get(d.name(), d.defaultValue())
            try:
                text = d.valueAsPythonString(value, context)
            except Exception:  # pylint: disable=broad-except
                text = repr(value)
            lines.append("  {} = {}".format(d.description(), text))
        lines += ["", "Outputs:"]
        for key, value in sorted((results or {}).items()):
            lines.append("  {} = {}".format(key, value))
        try:
            with open(os.path.join(self._out_dir, "run_info.txt"), "w",
                      encoding="utf-8") as f:
                f.write("\n".join(lines) + "\n")
        except OSError:
            pass

    # ----------------------------------------------------------- execution
    def prepareAlgorithm(self, parameters, context, feedback):
        # Import topotoolbox (and matplotlib, rasterio ...) in the main thread.
        ttb()
        self._plan_output_folder(parameters, context, feedback)
        self._rasters = {}
        for definition in self.parameterDefinitions():
            if isinstance(definition, QgsProcessingParameterRasterLayer):
                layer = self.parameterAsRasterLayer(parameters,
                                                    definition.name(), context)
                if layer is not None:
                    self._rasters[definition.name()] = RasterInfo(layer)
                elif not (definition.flags() &
                          Qgis.ProcessingParameterFlag.Optional):
                    raise QgsProcessingException(
                        "Invalid raster layer for parameter '{}'".format(
                            definition.description()))
        return True

    def processAlgorithm(self, parameters, context, feedback):
        if self._redirect:
            parameters = dict(parameters)
            parameters.update(self._redirect)
        try:
            results = self._execute(parameters, context, feedback)
        except Canceled:
            feedback.pushInfo("Canceled.")
            return {}
        except QgsProcessingException:
            raise
        except MemoryError:
            raise QgsProcessingException(
                "Not enough memory for this DEM. Try a smaller extent or a "
                "coarser resolution.")
        except Exception as err:  # pylint: disable=broad-except
            feedback.reportError(traceback.format_exc(), False)
            raise QgsProcessingException(
                "{}: {}".format(type(err).__name__, err))
        self._write_run_info(parameters, context, results)
        return results or {}

    def _execute(self, parameters, context, feedback):  # pragma: no cover
        raise NotImplementedError

    @staticmethod
    def check(feedback, progress=None, text=None):
        if feedback.isCanceled():
            raise Canceled()
        if progress is not None:
            feedback.setProgress(progress)
        if text:
            feedback.pushInfo(text)

    # ----------------------------------------------------------- parameters
    def add_dem(self, name="DEM", description="DEM (elevation raster)"):
        self.addParameter(QgsProcessingParameterRasterLayer(name, description))
        band = QgsProcessingParameterBand(name + "_BAND", "Band", 1, name)
        band.setFlags(band.flags() | FLAG_ADVANCED)
        self.addParameter(band)

    def add_raster(self, name, description, optional=True, advanced=False):
        p = QgsProcessingParameterRasterLayer(name, description,
                                              optional=optional)
        if advanced:
            p.setFlags(p.flags() | FLAG_ADVANCED)
        self.addParameter(p)
        return p

    def add_number(self, name, description, default, minimum=None,
                   maximum=None, integer=False, optional=False,
                   advanced=False):
        p = QgsProcessingParameterNumber(
            name, description, NUM_INT if integer else NUM_DOUBLE,
            default, optional)
        if minimum is not None:
            p.setMinimum(minimum)
        if maximum is not None:
            p.setMaximum(maximum)
        if advanced:
            p.setFlags(p.flags() | FLAG_ADVANCED)
        self.addParameter(p)
        return p

    def add_bool(self, name, description, default, advanced=False):
        p = QgsProcessingParameterBoolean(name, description, default)
        if advanced:
            p.setFlags(p.flags() | FLAG_ADVANCED)
        self.addParameter(p)
        return p

    def add_enum(self, name, description, options, default=0,
                 advanced=False, multiple=False, optional=False):
        p = QgsProcessingParameterEnum(name, description, options,
                                       multiple, default, optional)
        if advanced:
            p.setFlags(p.flags() | FLAG_ADVANCED)
        self.addParameter(p)
        return p

    def add_source(self, name, description, types, optional=True,
                   advanced=False):
        p = QgsProcessingParameterFeatureSource(name, description, types,
                                                None, optional)
        if advanced:
            p.setFlags(p.flags() | FLAG_ADVANCED)
        self.addParameter(p)
        return p

    def add_raster_out(self, name, description, optional=False,
                       default_on=True):
        p = QgsProcessingParameterRasterDestination(
            name, description, None, optional, default_on if optional
            else True)
        self.addParameter(p)
        return p

    def add_sink(self, name, description, sink_type, optional=False,
                 default_on=True):
        p = QgsProcessingParameterFeatureSink(
            name, description, sink_type, None, optional,
            default_on if optional else True)
        self.addParameter(p)
        return p

    def add_file_out(self, name, description, file_filter, optional=True,
                     default_on=False):
        p = QgsProcessingParameterFileDestination(
            name, description, file_filter, None, optional,
            default_on if optional else True)
        self.addParameter(p)
        return p

    # ----------------------------------------------------------- inputs
    def dem(self, parameters, context, feedback, name="DEM", window=None):
        """Read the DEM; ``window`` (io_utils.pixel_window) reads a part."""
        info = self._rasters.get(name)
        if info is None:
            raise QgsProcessingException("No DEM given.")
        band = self.parameterAsInt(parameters, name + "_BAND", context) or 1
        w, h = (window[1], window[2]) if window else (info.width, info.height)
        self.check(feedback, None, "Reading '{}' ({} x {} cells{})...".format(
            info.name, w, h, "" if window is None else
            " of {} x {}".format(info.width, info.height)))
        grid = read_grid(info, band, feedback, window=window)
        return grid, info.crs

    def aux(self, name, parameters, context, feedback, grid, crs, band=1):
        """Optional auxiliary raster read on the DEM grid (None if unset)."""
        info = self._rasters.get(name)
        if info is None:
            return None
        return read_aligned(info, grid, crs, band, context.transformContext(),
                            feedback)

    def mask_from(self, raster_name, vector_name, parameters, context,
                  feedback, grid, crs):
        """Boolean mask from an optional raster (non-zero) and/or vector."""
        mask = None
        arr = self.aux(raster_name, parameters, context, feedback, grid, crs) \
            if raster_name else None
        if arr is not None:
            mask = np.isfinite(arr) & (arr != 0)
        if vector_name:
            source = self.parameterAsSource(parameters, vector_name, context)
            if source is not None:
                vm = rasterize_source(source, grid, crs, context, feedback)
                mask = vm if mask is None else (mask | vm)
        return mask

    # ----------------------------------------------------------- outputs
    def out_path(self, parameters, name, context):
        if name not in parameters or parameters[name] is None:
            dest = self.parameterDefinition(name)
            if dest is not None and dest.flags() & \
                    Qgis.ProcessingParameterFlag.Optional and \
                    not dest.createByDefault():
                return None
        path = self.parameterAsOutputLayer(parameters, name, context)
        return path or None

    def file_path(self, parameters, name, context):
        if name not in parameters or parameters[name] is None:
            return None
        path = self.parameterAsFileOutput(parameters, name, context)
        return path or None

    def write(self, results, parameters, context, name, data, grid, crs,
              nodata=None, data_type=None, feedback=None):
        path = self.out_path(parameters, name, context)
        if not path:
            return None
        z = data.z if hasattr(data, "z") else data
        transform = data.transform if hasattr(data, "transform") \
            else grid.transform
        write_raster(path, np.asarray(z), transform, crs, nodata=nodata,
                     data_type=data_type, feedback=feedback)
        results[name] = path
        return path

    def sink(self, parameters, name, context, fields, wkb_type, crs):
        sink, dest_id = self.parameterAsSink(parameters, name, context,
                                             fields, wkb_type, crs)
        if sink is None:
            p = self.parameterDefinition(name)
            if p is not None and not (p.flags() &
                                      Qgis.ProcessingParameterFlag.Optional):
                raise QgsProcessingException(
                    self.invalidSinkError(parameters, name))
        return sink, dest_id

    # ----------------------------------------------------------- flow/stream
    def add_flow_params(self, with_bc=True):
        self.add_enum("SINK_RESOLUTION", "Sink resolution (FlowObject)",
                      SINK_RESOLUTION_LABELS, 0, advanced=True)
        if with_bc:
            self.add_raster(
                "BC_RASTER",
                "Additional outlet pixels / boundary conditions "
                "(raster, non-zero = water may leave here)",
                optional=True, advanced=True)
            self.add_source(
                "BC_VECTOR",
                "Additional outlet pixels / boundary conditions (vector)",
                [SRC_ANY_GEOM], optional=True, advanced=True)
        self.add_bool("HYBRID", "Use hybrid reconstruction for sink filling "
                      "(faster, more memory)", True, advanced=True)

    def flow(self, parameters, context, feedback, grid, crs):
        sr = SINK_RESOLUTIONS[self.parameterAsEnum(parameters,
                                                   "SINK_RESOLUTION",
                                                   context)]
        hybrid = self.parameterAsBool(parameters, "HYBRID", context)
        bc_mask = None
        if self.parameterDefinition("BC_RASTER") is not None:
            bc_mask = self.mask_from("BC_RASTER", "BC_VECTOR", parameters,
                                     context, feedback, grid, crs)
        self.check(feedback, None,
                   "Computing flow directions (FlowObject, {})...".format(sr))
        fd = flow_utils.make_flow(grid, bc_mask, sr, hybrid)
        return fd

    def add_stream_params(self, default_threshold=1000.0,
                          default_units=0, advanced_modifiers=False):
        self.add_number("THRESHOLD", "Minimum upstream area to initiate a "
                        "stream (0 = automatic)", default_threshold, 0.0)
        self.add_enum("UNITS", "Units of the threshold", STREAM_UNIT_LABELS,
                      default_units)
        self.add_raster("STREAM_PIXELS", "Stream pixels raster (non-zero = "
                        "stream; overrides the threshold)", optional=True,
                        advanced=True)
        self.add_source("CHANNELHEADS", "Channel heads (points; streams start "
                        "here and override the threshold)", [SRC_POINT],
                        optional=True, advanced=True)
        self.add_bool("REMOVE_EDGE", "Remove streams affected by the DEM "
                      "edges / NoData (removeedgeeffects)", False,
                      advanced=advanced_modifiers)
        self.add_number("KLARGEST", "Keep only the k largest connected "
                        "networks (0 = keep all)", 0, 0, integer=True,
                        advanced=advanced_modifiers)
        self.add_source("UPSTREAM_OF", "Keep only streams upstream of these "
                        "points (upstreamto)", [SRC_POINT], optional=True,
                        advanced=True)
        self.add_source("DOWNSTREAM_OF", "Keep only streams downstream of "
                        "these points (downstreamto)", [SRC_POINT],
                        optional=True, advanced=True)
        self.add_number("SNAP_DISTANCE", "Snapping distance of points to the "
                        "stream network (map units, 0 = unlimited)", 0.0, 0.0,
                        advanced=True)
        self.add_bool("TRUNK", "Keep only the trunk streams (trunk)", False,
                      advanced=advanced_modifiers)

    def stream(self, parameters, context, feedback, grid, crs, fd):
        """Build the StreamObject and apply the selected modifiers.

        Returns (stream, flow_accumulation_grid).
        """
        tt = ttb()
        from ..io_utils import points_from_source, map_to_pixel, inside
        threshold = self.parameterAsDouble(parameters, "THRESHOLD", context)
        units = STREAM_UNITS[self.parameterAsEnum(parameters, "UNITS",
                                                  context)]
        if units == "mapunits" and (grid.georef is None or
                                    not grid.georef.is_projected):
            raise QgsProcessingException(
                "Threshold units 'map units' need a DEM in a projected CRS. "
                "Use pixels, m2 or km2 instead.")
        self.check(feedback, None, "Computing flow accumulation...")
        acc = fd.flow_accumulation()
        stream_pixels = None
        sp = self.aux("STREAM_PIXELS", parameters, context, feedback, grid,
                      crs)
        if sp is not None:
            stream_pixels = (np.isfinite(sp) & (sp != 0))
        channelheads = None
        ch_src = self.parameterAsSource(parameters, "CHANNELHEADS", context)
        if ch_src is not None and stream_pixels is None:
            xs, ys, _ = points_from_source(ch_src, crs, context, feedback)
            r, c = map_to_pixel(grid, xs, ys)
            ok = inside(grid, r, c)
            if ok.sum() == 0:
                raise QgsProcessingException(
                    "No channel head lies inside the DEM.")
            channelheads = (r[ok], c[ok])
        self.check(feedback, None, "Extracting the stream network...")
        if stream_pixels is not None:
            s = tt.StreamObject(fd, stream_pixels=stream_pixels)
        elif channelheads is not None:
            s = tt.StreamObject(fd, channelheads=channelheads)
        else:
            if threshold == 0:
                s = tt.StreamObject(fd, units=units)
            else:
                s = tt.StreamObject(fd, units=units, threshold=threshold)
        if s.stream.size == 0:
            raise QgsProcessingException(
                "The stream network is empty: decrease the threshold.")

        if self.parameterAsBool(parameters, "REMOVE_EDGE", context):
            self.check(feedback, None, "Removing edge effects...")
            s = s.removeedgeeffects(fd, grid)
        k = self.parameterAsInt(parameters, "KLARGEST", context)
        if k > 0:
            self.check(feedback, None,
                       "Keeping the {} largest network(s)...".format(k))
            s = s.klargestconncomps(k)
        snap = self.parameterAsDouble(parameters, "SNAP_DISTANCE", context)
        for pname, method in (("UPSTREAM_OF", "upstreamto"),
                              ("DOWNSTREAM_OF", "downstreamto")):
            src = self.parameterAsSource(parameters, pname, context)
            if src is None:
                continue
            xs, ys, _ = points_from_source(src, crs, context, feedback)
            if xs.size == 0:
                continue
            if s.stream.size == 0:
                break
            idx, dist, ok = flow_utils.snap_to_nodes(s, grid, xs, ys, snap)
            if not ok.any():
                raise QgsProcessingException(
                    "None of the points of '{}' is within the snapping "
                    "distance of the stream network.".format(pname))
            if (~ok).any():
                feedback.pushWarning("{} point(s) ignored (too far from the "
                                     "network).".format(int((~ok).sum())))
            nal = np.zeros(s.stream.size, dtype=bool)
            nal[idx[ok]] = True
            s = getattr(s, method)(nal)
        if self.parameterAsBool(parameters, "TRUNK", context):
            self.check(feedback, None, "Extracting trunk streams...")
            s = s.trunk(flow_accumulation=acc)
        if s.stream.size > 0:
            s = s.clean()
        if s.stream.size == 0 or s.source.size == 0:
            raise QgsProcessingException(
                "The stream network is empty after applying the options.")
        feedback.pushInfo("Stream network: {} nodes, {} edges.".format(
            s.stream.size, s.source.size))
        return s, acc
