# -*- coding: utf-8 -*-
"""Conversion between QGIS layers and topotoolbox objects.

Raster I/O goes through the QGIS raster API (QgsRasterBlock /
QgsRasterFileWriter) so that every raster format QGIS can read or write is
supported and the GDAL python bindings are not needed.
"""

import copy
import math
import os

import numpy as np

from qgis.core import (
    Qgis,
    QgsCoordinateReferenceSystem,
    QgsCoordinateTransform,
    QgsFeature,
    QgsField,
    QgsFields,
    QgsGeometry,
    QgsPointXY,
    QgsProcessingException,
    QgsRasterBlock,
    QgsRasterFileWriter,
    QgsRasterLayer,
    QgsRasterProjector,
    QgsRectangle,
)
from qgis.PyQt.QtCore import QByteArray, QMetaType

from . import deps


# ---------------------------------------------------------------------------
# topotoolbox access
# ---------------------------------------------------------------------------

def ttb():
    """Return the topotoolbox module or raise a QgsProcessingException."""
    try:
        return deps.topotoolbox_module()
    except ImportError as err:
        raise QgsProcessingException(
            "The Python package 'topotoolbox' could not be loaded ({}).\n"
            "Install it from the menu Plugins > TopoToolbox > Install / check "
            "Python dependencies.\n{}".format(err, deps.manual_install_hint()))


# ---------------------------------------------------------------------------
# Raster description captured in the main thread
# ---------------------------------------------------------------------------

class RasterInfo(object):
    """Everything needed to re-open a raster layer in a worker thread."""

    def __init__(self, layer):
        self.source = layer.source()
        self.provider_key = layer.providerType()
        self.name = layer.name()
        self.crs = QgsCoordinateReferenceSystem(layer.crs())
        self.extent = QgsRectangle(layer.extent())
        self.width = int(layer.width())
        self.height = int(layer.height())
        self.band_count = int(layer.bandCount())

    def open_provider(self):
        options = QgsRasterLayer.LayerOptions()
        options.loadDefaultStyle = False
        options.skipCrsValidation = True
        layer = QgsRasterLayer(self.source, self.name, self.provider_key,
                               options)
        if not layer.isValid():
            raise QgsProcessingException(
                "Could not open raster layer '{}' ({})".format(
                    self.name, self.source))
        return layer, layer.dataProvider()


class GridSpec(object):
    """Geometry of a north-up grid: extent, size and CRS."""

    def __init__(self, extent, width, height, crs):
        self.extent = QgsRectangle(extent)
        self.width = int(width)
        self.height = int(height)
        self.crs = QgsCoordinateReferenceSystem(crs)

    @classmethod
    def from_grid(cls, grid, crs):
        extent = extent_from_transform(grid.transform, grid.z.shape)
        return cls(extent, grid.z.shape[1], grid.z.shape[0], crs)


def extent_from_transform(transform, shape):
    rows, cols = shape[0], shape[1]
    if abs(transform.b) > 1e-12 or abs(transform.d) > 1e-12:
        raise QgsProcessingException(
            "Rotated rasters are not supported. Warp the raster first.")
    x0, y0 = transform.c, transform.f
    x1 = x0 + transform.a * cols
    y1 = y0 + transform.e * rows
    return QgsRectangle(min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1))


def _block_dtype(data_type):
    table = {
        Qgis.DataType.Byte: np.uint8,
        Qgis.DataType.UInt16: np.uint16,
        Qgis.DataType.Int16: np.int16,
        Qgis.DataType.UInt32: np.uint32,
        Qgis.DataType.Int32: np.int32,
        Qgis.DataType.Float32: np.float32,
        Qgis.DataType.Float64: np.float64,
    }
    int8 = getattr(Qgis.DataType, "Int8", None)
    if int8 is not None:
        table[int8] = np.int8
    return table.get(data_type)


def _block_to_array(block):
    """Decode a QgsRasterBlock into a float64 array with NaN as NoData.

    ``QgsRasterBlock.as_numpy()`` is not used on purpose: it decodes Byte
    rasters as signed int8 and, for rasters without a NoData value, masks
    every cell equal to 0.
    """
    if block is None or not block.isValid():
        raise QgsProcessingException("Could not read raster data block.")
    np_type = _block_dtype(block.dataType())
    if np_type is None:
        raise QgsProcessingException(
            "Unsupported raster data type ({}); only real-valued rasters "
            "can be used.".format(block.dataType()))
    rows, cols = block.height(), block.width()
    raw = np.frombuffer(bytes(block.data()), dtype=np_type)
    if raw.size != rows * cols:
        raise QgsProcessingException("Could not read raster data block.")
    out = raw.reshape((rows, cols)).astype(np.float64)
    if block.hasNoDataValue():
        nd = block.noDataValue()
        if not math.isnan(nd):
            out[out == np.asarray(nd).astype(np_type).astype(np.float64)] = \
                np.nan
    elif block.hasNoData():
        # NoData stored in a bitmap (e.g. cells outside the source extent
        # of a raster without NoData value).
        is_nd = block.isNoData
        for r in range(rows):
            row = out[r]
            for c in range(cols):
                if is_nd(r, c):
                    row[c] = np.nan
    return out


def read_raster_array(info, band=1, target=None, transform_context=None,
                      feedback=None, dtype=np.float32, window=None):
    """Read one band as a numpy array (NoData -> NaN).

    If ``target`` (a GridSpec) is given, the raster is resampled (nearest
    neighbour) and, if needed, reprojected to that grid. ``window`` (extent,
    width, height), aligned with the raster's own pixels, reads a part of the
    raster as it is.
    """
    if band < 1 or band > info.band_count:
        raise QgsProcessingException(
            "Raster '{}' has {} band(s); band {} requested.".format(
                info.name, info.band_count, band))
    layer, provider = info.open_provider()
    if window is not None:
        extent, width, height = window
        block = provider.block(band, extent, width, height)
        arr = _block_to_array(block)
        nodata_source = provider
    elif target is None:
        extent, width, height = info.extent, info.width, info.height
        block = provider.block(band, extent, width, height)
        arr = _block_to_array(block)
        nodata_source = provider
    else:
        extent, width, height = target.extent, target.width, target.height
        same_crs = (not target.crs.isValid() or not info.crs.isValid()
                    or target.crs == info.crs)
        if same_crs:
            same_grid = (width == info.width and height == info.height and
                         _rect_close(extent, info.extent, width, height))
            if not same_grid and feedback is not None:
                feedback.pushWarning(
                    "Raster '{}' is not aligned with the DEM: it is resampled "
                    "to the DEM grid (nearest neighbour).".format(info.name))
            block = provider.block(band, extent, width, height)
        else:
            if feedback is not None:
                feedback.pushWarning(
                    "Raster '{}' has a different CRS than the DEM: it is "
                    "reprojected on the fly (nearest neighbour).".format(
                        info.name))
            projector = QgsRasterProjector()
            if transform_context is None:
                from qgis.core import QgsProject
                transform_context = QgsProject.instance().transformContext()
            projector.setCrs(info.crs, target.crs, transform_context)
            projector.setInput(provider)
            block = projector.block(band, extent, width, height)
        arr = _block_to_array(block)
        nodata_source = provider
    # user defined NoData ranges
    try:
        for rng in nodata_source.userNoDataValues(band):
            arr[(arr >= rng.min()) & (arr <= rng.max())] = np.nan
    except Exception:
        pass
    del layer
    return np.ascontiguousarray(arr, dtype=dtype)


def _rect_close(a, b, width, height):
    tol_x = a.width() / max(width, 1) * 1e-3
    tol_y = a.height() / max(height, 1) * 1e-3
    return (abs(a.xMinimum() - b.xMinimum()) <= tol_x and
            abs(a.xMaximum() - b.xMaximum()) <= tol_x and
            abs(a.yMinimum() - b.yMinimum()) <= tol_y and
            abs(a.yMaximum() - b.yMaximum()) <= tol_y)


def qgs_crs_to_rasterio(crs, feedback=None):
    """QgsCoordinateReferenceSystem -> rasterio.crs.CRS (or None)."""
    if crs is None or not crs.isValid():
        return None
    try:
        from rasterio.crs import CRS
    except Exception:
        return None
    authid = crs.authid()
    try:
        if authid and authid.upper().startswith("EPSG:"):
            return CRS.from_user_input(authid)
    except Exception:
        pass
    for variant in ("Wkt2_2019", "Wkt1Gdal"):
        try:
            wkt = crs.toWkt(getattr(Qgis.CrsWktVariant, variant))
            if wkt:
                return CRS.from_wkt(wkt)
        except Exception:
            continue
    if feedback is not None:
        feedback.pushWarning("The CRS {} could not be passed to topotoolbox; "
                             "it will be ignored.".format(authid))
    return None


def rasterio_crs_to_qgs(rcrs):
    if rcrs is None:
        return QgsCoordinateReferenceSystem()
    try:
        epsg = rcrs.to_epsg()
        if epsg:
            crs = QgsCoordinateReferenceSystem("EPSG:{}".format(epsg))
            if crs.isValid():
                return crs
    except Exception:
        pass
    try:
        crs = QgsCoordinateReferenceSystem.fromWkt(rcrs.to_wkt())
        if crs.isValid():
            return crs
    except Exception:
        pass
    return QgsCoordinateReferenceSystem()


def pixel_window(info, rect):
    """Part of a raster's pixel grid covering ``rect`` (in the raster CRS).

    Returns (extent, width, height) snapped to whole pixels, or None if
    ``rect`` does not overlap the raster.
    """
    ext = info.extent
    xres = ext.width() / info.width
    yres = ext.height() / info.height
    eps = 1e-6
    c0 = max(int(math.floor((rect.xMinimum() - ext.xMinimum()) / xres
                            + eps)), 0)
    c1 = min(int(math.ceil((rect.xMaximum() - ext.xMinimum()) / xres
                           - eps)), info.width)
    r0 = max(int(math.floor((ext.yMaximum() - rect.yMaximum()) / yres
                            + eps)), 0)
    r1 = min(int(math.ceil((ext.yMaximum() - rect.yMinimum()) / yres
                           - eps)), info.height)
    if c1 <= c0 or r1 <= r0:
        return None
    sub = QgsRectangle(ext.xMinimum() + c0 * xres, ext.yMaximum() - r1 * yres,
                       ext.xMinimum() + c1 * xres, ext.yMaximum() - r0 * yres)
    return sub, c1 - c0, r1 - r0


def read_grid(info, band=1, feedback=None, check_units=True, window=None):
    """Read a raster layer into a topotoolbox GridObject (float32, NaN NoData).

    ``window`` (from :func:`pixel_window`) reads only that part of the raster.
    """
    tt = ttb()
    from rasterio import Affine
    from rasterio.coords import BoundingBox

    if info.width < 3 or info.height < 3:
        raise QgsProcessingException(
            "The raster '{}' is too small ({} x {} pixels).".format(
                info.name, info.width, info.height))
    xres = info.extent.width() / info.width
    yres = info.extent.height() / info.height
    extent = info.extent
    if window is not None:
        extent = window[0]
        if window[1] < 3 or window[2] < 3:
            raise QgsProcessingException(
                "The selected area covers only {} x {} pixels of '{}'."
                .format(window[1], window[2], info.name))
    if abs(xres - yres) > 1e-6 * max(abs(xres), abs(yres)):
        raise QgsProcessingException(
            "TopoToolbox requires square pixels but '{}' has a resolution of "
            "{} x {}. Resample it first (e.g. Raster > Projections > Warp with "
            "equal X and Y resolution).".format(info.name, xres, yres))
    z = read_raster_array(info, band, feedback=feedback, dtype=np.float32,
                          window=window)

    grid = tt.GridObject()
    grid.z = z
    grid.cellsize = float(xres)
    grid.transform = Affine(xres, 0.0, extent.xMinimum(),
                            0.0, -yres, extent.yMaximum())
    grid.bounds = BoundingBox(extent.xMinimum(), extent.yMinimum(),
                              extent.xMaximum(), extent.yMaximum())
    grid.georef = qgs_crs_to_rasterio(info.crs, feedback)
    grid.name = info.name
    grid.path = info.source
    if np.all(np.isnan(z)):
        raise QgsProcessingException(
            "Raster '{}' contains only NoData{}.".format(
                info.name, " in the selected area" if window else ""))
    if check_units and feedback is not None and info.crs.isValid() \
            and info.crs.isGeographic():
        feedback.pushWarning(
            "The DEM '{}' uses a geographic CRS (cell size in degrees). Most "
            "TopoToolbox tools assume metric cell sizes: reproject the DEM to "
            "a projected CRS (e.g. UTM) for meaningful results.".format(
                info.name))
    return grid


def read_aligned(info, dem_grid, dem_crs, band=1, transform_context=None,
                 feedback=None, dtype=np.float32):
    """Read an auxiliary raster on the grid of ``dem_grid``."""
    spec = GridSpec.from_grid(dem_grid, dem_crs)
    return read_raster_array(info, band, target=spec,
                             transform_context=transform_context,
                             feedback=feedback, dtype=dtype)


def grid_with(grid, z):
    """Shallow copy of ``grid`` with new data."""
    out = copy.copy(grid)
    out.z = np.asarray(z)
    return out


# ---------------------------------------------------------------------------
# Raster writing
# ---------------------------------------------------------------------------

_NUMPY_TO_QGIS = {
    np.dtype(np.uint8): Qgis.DataType.Byte,
    np.dtype(np.int8): Qgis.DataType.Int16,
    np.dtype(np.uint16): Qgis.DataType.UInt16,
    np.dtype(np.int16): Qgis.DataType.Int16,
    np.dtype(np.uint32): Qgis.DataType.UInt32,
    np.dtype(np.int32): Qgis.DataType.Int32,
    np.dtype(np.float32): Qgis.DataType.Float32,
    np.dtype(np.float64): Qgis.DataType.Float32,
}

_QGIS_TO_NUMPY = {
    Qgis.DataType.Byte: np.uint8,
    Qgis.DataType.UInt16: np.uint16,
    Qgis.DataType.Int16: np.int16,
    Qgis.DataType.UInt32: np.uint32,
    Qgis.DataType.Int32: np.int32,
    Qgis.DataType.Float32: np.float32,
    Qgis.DataType.Float64: np.float64,
}


def write_raster(path, array, transform, crs, nodata=None, data_type=None,
                 feedback=None):
    """Write a 2-D array to ``path`` with the given affine transform and CRS.

    Floating point outputs use NaN as NoData.  Boolean arrays are written as
    Byte (0/1).  ``nodata`` may be given for integer outputs.
    """
    if not path:
        return None
    arr = np.asarray(array)
    if arr.ndim != 2:
        raise QgsProcessingException("Internal error: raster must be 2-D")
    if arr.dtype == np.bool_:
        arr = arr.astype(np.uint8)
    if data_type is None:
        if arr.dtype in _NUMPY_TO_QGIS:
            data_type = _NUMPY_TO_QGIS[arr.dtype]
        elif np.issubdtype(arr.dtype, np.integer):
            finite = arr
            lo = int(finite.min()) if finite.size else 0
            hi = int(finite.max()) if finite.size else 0
            if lo >= -2**31 and hi < 2**31:
                data_type = Qgis.DataType.Int32
            else:
                data_type = Qgis.DataType.Float64
        else:
            data_type = Qgis.DataType.Float32
    np_type = _QGIS_TO_NUMPY[data_type]
    is_float = np.issubdtype(np.dtype(np_type), np.floating)
    if is_float:
        out = np.asarray(arr, dtype=np_type)
        nodata_value = float("nan")
    else:
        out = np.asarray(arr)
        if np.issubdtype(out.dtype, np.floating):
            fill = 0 if nodata is None else nodata
            out = np.where(np.isfinite(out), out, fill)
        out = out.astype(np_type)
        nodata_value = nodata
    out = np.ascontiguousarray(out)
    rows, cols = out.shape
    extent = extent_from_transform(transform, out.shape)

    folder = os.path.dirname(path)
    if folder and not os.path.isdir(folder):
        os.makedirs(folder, exist_ok=True)
    ext = os.path.splitext(path)[1].lstrip(".").lower()
    driver = QgsRasterFileWriter.driverForExtension(ext) if ext else ""
    if not driver:
        driver = "GTiff"
    writer = QgsRasterFileWriter(path)
    writer.setOutputProviderKey("gdal")
    writer.setOutputFormat(driver)
    if driver == "GTiff":
        options = ["COMPRESS=DEFLATE", "TILED=YES", "BIGTIFF=IF_SAFER"]
        setter = getattr(writer, "setCreationOptions", None) or \
            getattr(writer, "setCreateOptions")
        setter(options)
    provider = writer.createOneBandRaster(data_type, cols, rows, extent,
                                          crs if crs is not None
                                          else QgsCoordinateReferenceSystem())
    if provider is None or not provider.isValid():
        raise QgsProcessingException(
            "Could not create output raster '{}' (driver {}).".format(
                path, driver))
    if not provider.isEditable():
        provider.setEditable(True)
    block = QgsRasterBlock(data_type, cols, rows)
    block.setData(QByteArray(out.tobytes()))
    if not provider.writeBlock(block, 1, 0, 0):
        raise QgsProcessingException(
            "Could not write data to '{}'.".format(path))
    if nodata_value is not None:
        provider.setNoDataValue(1, nodata_value)
    provider.setEditable(False)
    del provider
    return path


def write_multiband(path, arrays, transform, crs, data_type, rgb=False,
                    alpha=None):
    """Write several 2-D arrays as the bands of one GeoTIFF.

    ``data_type`` is Qgis.DataType.Byte or Qgis.DataType.Float32.  With
    ``rgb`` the first three bands are tagged as red/green/blue.  ``alpha``
    (Byte only) is an extra 0/255 band marking transparent cells.  Float32
    outputs use NaN as NoData.
    """
    if not path:
        return None
    arrays = [np.asarray(a) for a in arrays]
    if alpha is not None:
        arrays.append(np.asarray(alpha))
    shape = arrays[0].shape
    if any(a.shape != shape for a in arrays):
        raise QgsProcessingException("Internal error: band shapes differ")
    np_type = _QGIS_TO_NUMPY[data_type]
    rows, cols = shape
    extent = extent_from_transform(transform, shape)
    folder = os.path.dirname(path)
    if folder and not os.path.isdir(folder):
        os.makedirs(folder, exist_ok=True)
    ext = os.path.splitext(path)[1].lstrip(".").lower()
    driver = (QgsRasterFileWriter.driverForExtension(ext) if ext else "") \
        or "GTiff"
    writer = QgsRasterFileWriter(path)
    writer.setOutputProviderKey("gdal")
    writer.setOutputFormat(driver)
    if driver == "GTiff":
        options = ["COMPRESS=DEFLATE", "TILED=YES", "BIGTIFF=IF_SAFER",
                   "INTERLEAVE=PIXEL"]
        if rgb and data_type == Qgis.DataType.Byte:
            options.append("PHOTOMETRIC=RGB")
            if alpha is not None:
                options.append("ALPHA=YES")
        setter = getattr(writer, "setCreationOptions", None) or \
            getattr(writer, "setCreateOptions")
        setter(options)
    provider = writer.createMultiBandRaster(
        data_type, cols, rows, extent,
        crs if crs is not None else QgsCoordinateReferenceSystem(),
        len(arrays))
    if provider is None or not provider.isValid():
        raise QgsProcessingException(
            "Could not create output raster '{}' (driver {}).".format(
                path, driver))
    if not provider.isEditable():
        provider.setEditable(True)
    is_float = np.issubdtype(np.dtype(np_type), np.floating)
    for i, arr in enumerate(arrays, start=1):
        out = np.ascontiguousarray(arr.astype(np_type))
        block = QgsRasterBlock(data_type, cols, rows)
        block.setData(QByteArray(out.tobytes()))
        if not provider.writeBlock(block, i, 0, 0):
            raise QgsProcessingException(
                "Could not write data to '{}'.".format(path))
        if is_float:
            provider.setNoDataValue(i, float("nan"))
    provider.setEditable(False)
    del provider
    return path


def write_grid(path, grid, crs, nodata=None, data_type=None, feedback=None):
    return write_raster(path, np.asarray(grid.z if hasattr(grid, "z")
                                         else grid),
                        grid.transform, crs, nodata=nodata,
                        data_type=data_type, feedback=feedback)


# ---------------------------------------------------------------------------
# Pixel <-> map coordinates
# ---------------------------------------------------------------------------

def pixel_centers(grid, rows, cols):
    """Map coordinates of the centres of the given pixels."""
    t = grid.transform
    rows = np.asarray(rows, dtype=np.float64)
    cols = np.asarray(cols, dtype=np.float64)
    x = t.c + (cols + 0.5) * t.a + (rows + 0.5) * t.b
    y = t.f + (cols + 0.5) * t.d + (rows + 0.5) * t.e
    return x, y


def apply_inverse(transform, x, y):
    """Apply the inverse of an affine transform to map coordinates.

    Returns (cols, rows) as float arrays.  Written out explicitly because
    ``Affine * tuple`` is deprecated in recent versions of ``affine``.
    """
    inv = ~transform
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    cols = inv.a * x + inv.b * y + inv.c
    rows = inv.d * x + inv.e * y + inv.f
    return cols, rows


def map_to_pixel(grid, x, y):
    """Row/column (integers, may be out of range) of map coordinates."""
    cols, rows = apply_inverse(grid.transform, x, y)
    return (np.floor(np.asarray(rows)).astype(np.int64),
            np.floor(np.asarray(cols)).astype(np.int64))


def map_to_pixel_float(grid, x, y):
    """Fractional pixel coordinates; pixel centres are integers."""
    cols, rows = apply_inverse(grid.transform, x, y)
    return np.asarray(rows) - 0.5, np.asarray(cols) - 0.5


def inside(grid, rows, cols):
    rows = np.asarray(rows)
    cols = np.asarray(cols)
    return ((rows >= 0) & (rows < grid.z.shape[0]) &
            (cols >= 0) & (cols < grid.z.shape[1]))


def linear_index(grid_or_flow_shape, rows, cols, order="C"):
    return np.ravel_multi_index((np.asarray(rows, dtype=np.int64),
                                 np.asarray(cols, dtype=np.int64)),
                                grid_or_flow_shape, order=order)


# ---------------------------------------------------------------------------
# Vector helpers
# ---------------------------------------------------------------------------

def _transform_for(source, dest_crs, context):
    src_crs = source.sourceCrs()
    if (src_crs.isValid() and dest_crs is not None and dest_crs.isValid()
            and src_crs != dest_crs):
        return QgsCoordinateTransform(src_crs, dest_crs,
                                      context.transformContext())
    return None


def _iter_geometries(source, dest_crs, context, feedback=None):
    xform = _transform_for(source, dest_crs, context)
    for feat in source.getFeatures():
        if feedback is not None and feedback.isCanceled():
            break
        geom = feat.geometry()
        if geom is None or geom.isNull() or geom.isEmpty():
            continue
        geom = QgsGeometry(geom)
        if xform is not None:
            geom.transform(xform)
        yield feat, geom


def points_from_source(source, dest_crs, context, feedback=None):
    """Return (xs, ys, feature_ids) of all point vertices of a source."""
    xs, ys, fids = [], [], []
    for feat, geom in _iter_geometries(source, dest_crs, context, feedback):
        for v in geom.vertices():
            xs.append(v.x())
            ys.append(v.y())
            fids.append(feat.id())
    return np.asarray(xs, float), np.asarray(ys, float), fids


def lines_from_source(source, dest_crs, context, feedback=None):
    """Return a list of (feature, [(x, y), ...]) for every line part."""
    result = []
    for feat, geom in _iter_geometries(source, dest_crs, context, feedback):
        if geom.type() != Qgis.GeometryType.Line:
            continue
        if geom.isMultipart():
            parts = geom.asMultiPolyline()
        else:
            parts = [geom.asPolyline()]
        for part in parts:
            pts = [(p.x(), p.y()) for p in part]
            if len(pts) >= 2:
                result.append((feat, pts))
    return result


def rasterize_source(source, grid, dest_crs, context, feedback=None,
                     all_touched_lines=True):
    """Boolean mask on the DEM grid of any vector source.

    Points mark the pixel they fall in, lines every pixel they cross and
    polygons every pixel whose centre is inside.
    """
    from matplotlib.path import Path

    rows_n, cols_n = grid.z.shape
    mask = np.zeros((rows_n, cols_n), dtype=bool)
    step = grid.cellsize / 4.0
    for feat, geom in _iter_geometries(source, dest_crs, context, feedback):
        gtype = geom.type()
        if gtype == Qgis.GeometryType.Point:
            pts = [(v.x(), v.y()) for v in geom.vertices()]
            if pts:
                xs, ys = zip(*pts)
                r, c = map_to_pixel(grid, xs, ys)
                ok = inside(grid, r, c)
                mask[r[ok], c[ok]] = True
        elif gtype == Qgis.GeometryType.Line:
            dens = geom.densifyByDistance(step) if all_touched_lines else geom
            pts = [(v.x(), v.y()) for v in dens.vertices()]
            if pts:
                xs, ys = zip(*pts)
                r, c = map_to_pixel(grid, xs, ys)
                ok = inside(grid, r, c)
                mask[r[ok], c[ok]] = True
        elif gtype == Qgis.GeometryType.Polygon:
            polys = (geom.asMultiPolygon() if geom.isMultipart()
                     else [geom.asPolygon()])
            for poly in polys:
                if not poly:
                    continue
                ext = [(p.x(), p.y()) for p in poly[0]]
                if len(ext) < 3:
                    continue
                exa = np.asarray(ext)
                r0, c0 = map_to_pixel(grid, [exa[:, 0].min(), exa[:, 0].max()],
                                      [exa[:, 1].max(), exa[:, 1].min()])
                rmin = max(int(min(r0)), 0)
                rmax = min(int(max(r0)), rows_n - 1)
                cmin = max(int(min(c0)), 0)
                cmax = min(int(max(c0)), cols_n - 1)
                if rmin > rmax or cmin > cmax:
                    continue
                rr, cc = np.mgrid[rmin:rmax + 1, cmin:cmax + 1]
                px, py = pixel_centers(grid, rr.ravel(), cc.ravel())
                pts = np.column_stack([px, py])
                inside_poly = Path(exa).contains_points(pts)
                for hole in poly[1:]:
                    if len(hole) >= 3:
                        inside_poly &= ~Path(
                            np.asarray([(p.x(), p.y()) for p in hole])
                        ).contains_points(pts)
                sub = inside_poly.reshape(rr.shape)
                mask[rmin:rmax + 1, cmin:cmax + 1] |= sub
                # tiny polygons: mark at least the pixel of their centroid
                if not sub.any():
                    cen = QgsGeometry.fromPolygonXY(
                        [[QgsPointXY(x, y) for x, y in ext]]).centroid()
                    if not cen.isNull():
                        p = cen.asPoint()
                        r, c = map_to_pixel(grid, [p.x()], [p.y()])
                        if inside(grid, r, c)[0]:
                            mask[r[0], c[0]] = True
    return mask


def make_fields(spec):
    """spec: list of (name, 'int'|'double'|'string'|'long')."""
    fields = QgsFields()
    types = {
        "int": QMetaType.Type.Int,
        "long": QMetaType.Type.LongLong,
        "double": QMetaType.Type.Double,
        "string": QMetaType.Type.QString,
    }
    for name, kind in spec:
        fields.append(QgsField(name, types[kind]))
    return fields


def py_value(value, kind):
    """Convert numpy scalars to python values suitable for QgsFeature."""
    if value is None:
        return None
    if kind == "string":
        return str(value)
    try:
        if kind in ("int", "long"):
            if isinstance(value, (float, np.floating)) and not np.isfinite(value):
                return None
            return int(value)
        v = float(value)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def point_feature(fields, x, y, values):
    f = QgsFeature(fields)
    f.setGeometry(QgsGeometry.fromPointXY(QgsPointXY(float(x), float(y))))
    f.setAttributes(values)
    return f


def line_feature(fields, xs, ys, values):
    f = QgsFeature(fields)
    f.setGeometry(QgsGeometry.fromPolylineXY(
        [QgsPointXY(float(x), float(y)) for x, y in zip(xs, ys)]))
    f.setAttributes(values)
    return f


def table_feature(fields, values):
    f = QgsFeature(fields)
    f.setAttributes(values)
    return f
