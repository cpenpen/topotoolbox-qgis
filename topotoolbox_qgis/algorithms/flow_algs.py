# -*- coding: utf-8 -*-
"""Algorithms wrapping FlowObject methods."""

import numpy as np

from qgis.core import (
    Qgis,
    QgsProcessingException,
)

from .base import (TopoToolboxAlgorithm, SRC_POINT, SRC_ANY_GEOM,
                   SRC_POLYGON)
from ..io_utils import (ttb, make_fields, py_value, point_feature,
                        line_feature, pixel_centers, points_from_source,
                        map_to_pixel, inside)

ACC_UNITS = ["pixels (number of cells)", "square map units (cells x "
             "cellsize²)", "square kilometres (cells x cellsize² / 1e6)"]


def _acc_factor(index, cellsize):
    return [1.0, cellsize ** 2, cellsize ** 2 / 1e6][index]


class FlowAccumulation(TopoToolboxAlgorithm):
    NAME = "flowaccumulation"
    DISPLAY = "Flow accumulation"
    GROUP_ID = "flow"
    TAGS = "flow accumulation,upslope area,contributing area,d8"
    HELP = ("<p>Computes D8 flow directions (<code>FlowObject</code>) and "
            "the flow accumulation (<code>FlowObject.flow_accumulation</code>)."
            "</p><p>Sinks do not need to be filled beforehand: the "
            "FlowObject resolves them (carving or lcat).</p><p>An optional "
            "weight raster (e.g. precipitation, runoff coefficient) gives a "
            "weighted accumulation; NoData weights count as 0.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_raster("WEIGHTS", "Weights raster (optional)",
                        optional=True)
        self.add_enum("ACC_UNITS", "Output units", ACC_UNITS, 0)
        self.add_bool("LOG", "Output natural logarithm (log(acc))", False,
                      advanced=True)
        self.add_flow_params()
        self.add_raster_out("OUTPUT", "Flow accumulation")

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        self.check(feedback, 60, "Computing flow accumulation...")
        w = self.aux("WEIGHTS", parameters, context, feedback, grid, crs)
        if w is None:
            acc = fd.flow_accumulation()
        else:
            acc = fd.flow_accumulation(
                np.nan_to_num(w, nan=0.0).astype(np.float32))
        z = np.asarray(acc.z, dtype=np.float64) * _acc_factor(
            self.parameterAsEnum(parameters, "ACC_UNITS", context),
            grid.cellsize)
        if self.parameterAsBool(parameters, "LOG", context):
            with np.errstate(divide="ignore", invalid="ignore"):
                z = np.log(z)
            z[~np.isfinite(z)] = np.nan
        z[np.isnan(grid.z)] = np.nan
        results = {}
        self.write(results, parameters, context, "OUTPUT",
                   z.astype(np.float32), grid, crs)
        return results


def _snap_to_max_acc(acc, rows, cols, radius):
    """Move pixels to the cell with the highest accumulation in a window."""
    if radius <= 0:
        return rows, cols
    nr, nc = acc.shape
    out_r, out_c = rows.copy(), cols.copy()
    for i, (r, c) in enumerate(zip(rows, cols)):
        r0, r1 = max(r - radius, 0), min(r + radius + 1, nr)
        c0, c1 = max(c - radius, 0), min(c + radius + 1, nc)
        win = acc[r0:r1, c0:c1]
        k = int(np.nanargmax(win))
        out_r[i] = r0 + k // win.shape[1]
        out_c[i] = c0 + k % win.shape[1]
    return out_r, out_c


class DrainageBasins(TopoToolboxAlgorithm):
    NAME = "drainagebasins"
    DISPLAY = "Drainage basins"
    GROUP_ID = "flow"
    TAGS = "watershed,catchment,basin,outlet"
    HELP = ("<p>Delineates drainage basins (<code>FlowObject.drainagebasins"
            "</code>).</p><p>Without outlet points every outlet of the DEM "
            "(edges, NoData) gets its own basin. With outlet points one basin "
            "per point is delineated; points can be snapped to the cell with "
            "the highest flow accumulation within a radius.</p><p>Outputs a "
            "label raster (0 = no basin) and, optionally, polygons.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_source("OUTLETS", "Outlet points (optional)", [SRC_POINT],
                        optional=True)
        self.add_number("SNAP_RADIUS", "Snap outlets to the highest flow "
                        "accumulation within (cells, 0 = no snapping)", 0, 0,
                        integer=True)
        self.add_bool("SHUFFLE", "Shuffle labels (for colouring)", False,
                      advanced=True)
        self.add_flow_params()
        self.add_raster_out("OUTPUT", "Drainage basins")
        self.add_sink("POLYGONS", "Drainage basins (polygons)", SRC_POLYGON,
                      optional=True, default_on=False)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        source = self.parameterAsSource(parameters, "OUTLETS", context)
        outlets = None
        if source is not None:
            xs, ys, _ = points_from_source(source, crs, context, feedback)
            r, c = map_to_pixel(grid, xs, ys)
            ok = inside(grid, r, c)
            if not ok.any():
                raise QgsProcessingException(
                    "None of the outlet points lies inside the DEM.")
            if (~ok).any():
                feedback.pushWarning("{} outlet(s) outside the DEM are "
                                     "ignored.".format(int((~ok).sum())))
            r, c = r[ok], c[ok]
            radius = self.parameterAsInt(parameters, "SNAP_RADIUS", context)
            if radius > 0:
                acc = np.asarray(fd.flow_accumulation().z, dtype=np.float64)
                acc[np.isnan(grid.z)] = -1
                r, c = _snap_to_max_acc(acc, r, c, radius)
            outlets = np.ravel_multi_index((r, c), fd.shape, order=fd.order)
            # duplicate outlets would get the same label twice
            outlets = np.asarray(list(dict.fromkeys(outlets.tolist())),
                                 dtype=np.int64)
        self.check(feedback, 60, "Delineating drainage basins...")
        basins = fd.drainagebasins(outlets)
        z = np.asarray(basins.z, dtype=np.int64)
        z[np.isnan(grid.z)] = 0
        if self.parameterAsBool(parameters, "SHUFFLE", context):
            labels = np.unique(z[z > 0])
            perm = np.random.default_rng().permutation(labels)
            lut = np.zeros(int(z.max()) + 1, dtype=np.int64)
            lut[labels] = perm
            z = lut[z]
        feedback.pushInfo("{} basin(s).".format(int((np.unique(z) > 0).sum())))
        results = {}
        self.write(results, parameters, context, "OUTPUT",
                   z.astype(np.int32), grid, crs, nodata=0)
        if parameters.get("POLYGONS"):
            self.check(feedback, 80, "Vectorising basins...")
            dest = _polygonize(self, parameters, context, feedback, z, grid,
                               crs, "POLYGONS", "basin")
            if dest:
                results["POLYGONS"] = dest
        return results


def _polygonize(alg, parameters, context, feedback, labels, grid, crs,
                sink_name, field_name):
    """Vectorise a label raster with GDAL (connected regions)."""
    fields = make_fields([(field_name, "long"), ("area", "double"),
                          ("cells", "long")])
    sink, dest = alg.sink(parameters, sink_name, context, fields,
                          Qgis.WkbType.MultiPolygon, crs)
    if sink is None:
        return None
    try:
        _polygonize_gdal(labels, grid, crs, sink, fields, feedback)
    except ImportError:
        feedback.pushInfo("GDAL python bindings not available, using the "
                          "(slower) python vectoriser.")
        _polygonize_python(labels, grid, sink, fields, feedback)
    return dest


def _polygonize_gdal(labels, grid, crs, sink, fields, feedback):
    from osgeo import gdal, ogr
    from qgis.core import QgsFeature, QgsGeometry
    rows, cols = labels.shape
    drv = gdal.GetDriverByName("MEM")
    ds = drv.Create("", cols, rows, 1, gdal.GDT_Int32)
    t = grid.transform
    ds.SetGeoTransform((t.c, t.a, t.b, t.f, t.d, t.e))
    band = ds.GetRasterBand(1)
    band.WriteRaster(0, 0, cols, rows,
                     np.ascontiguousarray(labels, dtype=np.int32).tobytes())
    band.SetNoDataValue(0)
    vds = ogr.GetDriverByName("Memory").CreateDataSource("") \
        if ogr.GetDriverByName("Memory") is not None else \
        ogr.GetDriverByName("MEM").CreateDataSource("")
    lyr = vds.CreateLayer("p", geom_type=ogr.wkbPolygon)
    lyr.CreateField(ogr.FieldDefn("v", ogr.OFTInteger64))
    gdal.Polygonize(band, band, lyr, 0, [])
    merged = {}
    for f in lyr:
        v = f.GetField(0)
        if v is None or v == 0:
            continue
        g = QgsGeometry()
        g.fromWkb(bytes(f.GetGeometryRef().ExportToWkb()))
        merged.setdefault(int(v), []).append(g)
    cell_area = grid.cellsize ** 2
    counts = np.bincount(labels.ravel()[labels.ravel() > 0])
    for v in sorted(merged):
        if feedback.isCanceled():
            break
        geom = QgsGeometry.unaryUnion(merged[v]) if len(merged[v]) > 1 \
            else merged[v][0]
        geom.convertToMultiType()
        feat = QgsFeature(fields)
        feat.setGeometry(geom)
        n = int(counts[v]) if v < counts.size else 0
        feat.setAttributes([v, n * cell_area, n])
        sink.addFeature(feat)


def _polygonize_python(labels, grid, sink, fields, feedback):
    """Fallback without GDAL bindings: union of cell squares per label."""
    from qgis.core import QgsFeature, QgsGeometry, QgsRectangle
    t = grid.transform
    cell_area = grid.cellsize ** 2
    for v in np.unique(labels[labels > 0]):
        if feedback.isCanceled():
            break
        rr, cc = np.nonzero(labels == v)
        geoms = []
        for r, c in zip(rr, cc):
            x0 = t.c + c * t.a
            y0 = t.f + r * t.e
            geoms.append(QgsGeometry.fromRect(
                QgsRectangle(x0, y0 + t.e, x0 + t.a, y0)))
        geom = QgsGeometry.unaryUnion(geoms)
        geom.convertToMultiType()
        feat = QgsFeature(fields)
        feat.setGeometry(geom)
        feat.setAttributes([int(v), len(rr) * cell_area, len(rr)])
        sink.addFeature(feat)


class Outlets(TopoToolboxAlgorithm):
    NAME = "outlets"
    DISPLAY = "Outlets of the flow network"
    GROUP_ID = "flow"
    TAGS = "outlets,pour points,sinks"
    HELP = ("<p>Returns all outlets of the flow network, i.e. cells that "
            "receive flow but do not pass it on (<code>FlowObject.getoutlets"
            "</code>), with their upstream area.</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_number("MIN_AREA", "Only outlets with at least this many "
                        "upstream cells", 1, 0, integer=True)
        self.add_flow_params()
        self.add_sink("OUTPUT", "Outlets", SRC_POINT)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        self.check(feedback, 60, "Finding outlets...")
        idx = fd.getoutlets()
        acc = np.asarray(fd.flow_accumulation().z)
        rows, cols = fd.unravel_index(idx)
        rows, cols = np.asarray(rows), np.asarray(cols)
        a = acc[rows, cols]
        keep = a >= self.parameterAsInt(parameters, "MIN_AREA", context)
        rows, cols, a = rows[keep], cols[keep], a[keep]
        xs, ys = pixel_centers(grid, rows, cols)
        fields = make_fields([("outlet_id", "long"), ("row", "int"),
                              ("col", "int"), ("acc_cells", "double"),
                              ("area", "double"), ("elevation", "double")])
        sink, dest = self.sink(parameters, "OUTPUT", context, fields,
                               Qgis.WkbType.Point, crs)
        for i in range(rows.size):
            sink.addFeature(point_feature(fields, xs[i], ys[i], [
                i + 1, int(rows[i]), int(cols[i]), float(a[i]),
                float(a[i]) * grid.cellsize ** 2,
                py_value(grid.z[rows[i], cols[i]], "double")]))
        feedback.pushInfo("{} outlet(s).".format(rows.size))
        return {"OUTPUT": dest}


class FlowPath(TopoToolboxAlgorithm):
    NAME = "flowpathextract"
    DISPLAY = "Flow path from points"
    GROUP_ID = "flow"
    TAGS = "flow path,downstream path,trace"
    HELP = ("<p>Traces the D8 flow path downstream from each start point "
            "to the outlet (<code>FlowObject.flowpathextract</code>).</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_source("POINTS", "Start points", [SRC_POINT],
                        optional=False)
        self.add_flow_params()
        self.add_sink("OUTPUT", "Flow paths", Qgis.ProcessingSourceType.
                      VectorLine)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        source = self.parameterAsSource(parameters, "POINTS", context)
        if source is None:
            raise QgsProcessingException(
                self.invalidSourceError(parameters, "POINTS"))
        xs, ys, fids = points_from_source(source, crs, context, feedback)
        r, c = map_to_pixel(grid, xs, ys)
        ok = inside(grid, r, c)
        fd = self.flow(parameters, context, feedback, grid, crs)
        self.check(feedback, 60, "Tracing flow paths...")
        dist = np.asarray(fd.upstream_distance().z)
        fields = make_fields([("start_fid", "long"), ("length", "double"),
                              ("z_start", "double"), ("z_end", "double"),
                              ("cells", "long")])
        sink, dest = self.sink(parameters, "OUTPUT", context, fields,
                               Qgis.WkbType.LineString, crs)
        n_ok = 0
        for i in range(len(xs)):
            if feedback.isCanceled():
                break
            if not ok[i] or np.isnan(grid.z[r[i], c[i]]):
                feedback.pushWarning("Point {} is outside the DEM or on "
                                     "NoData.".format(fids[i]))
                continue
            start = int(np.ravel_multi_index((r[i], c[i]), fd.shape,
                                             order=fd.order))
            path = np.asarray(fd.flowpathextract(start)).ravel()
            pr, pc = fd.unravel_index(path)
            pr, pc = np.asarray(pr), np.asarray(pc)
            order = np.argsort(-dist[pr, pc], kind="stable")
            pr, pc = pr[order], pc[order]
            if pr.size < 2:
                feedback.pushWarning("Point {} is an outlet: no path.".format(
                    fids[i]))
                continue
            px, py = pixel_centers(grid, pr, pc)
            length = float(dist[pr[0], pc[0]] - dist[pr[-1], pc[-1]])
            sink.addFeature(line_feature(fields, px, py, [
                fids[i], length, py_value(grid.z[pr[0], pc[0]], "double"),
                py_value(grid.z[pr[-1], pc[-1]], "double"), int(pr.size)]))
            n_ok += 1
        feedback.pushInfo("{} flow path(s).".format(n_ok))
        return {"OUTPUT": dest}


class FlowDistance(TopoToolboxAlgorithm):
    NAME = "flowdistance"
    DISPLAY = "Flow distance"
    GROUP_ID = "flow"
    TAGS = "flow length,distance to outlet,flow path length"
    HELP = ("<p>Distance along the flow network "
            "(<code>FlowObject.upstream_distance</code> / "
            "<code>downstream_distance</code>):</p><ul>"
            "<li><b>distance to the outlet</b>: flow path length from each "
            "cell down to its outlet,</li><li><b>maximum upstream flow "
            "length</b>: length of the longest flow path from the divide "
            "down to each cell.</li></ul>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_enum("DIRECTION", "Distance", [
            "distance to the outlet (downstream)",
            "maximum upstream flow length (from the divide)"], 0)
        self.add_flow_params()
        self.add_raster_out("OUTPUT", "Flow distance")

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        self.check(feedback, 60, "Computing flow distance...")
        if self.parameterAsEnum(parameters, "DIRECTION", context) == 0:
            out = fd.upstream_distance()
        else:
            out = fd.downstream_distance()
        z = np.asarray(out.z, dtype=np.float32)
        z[np.isnan(grid.z)] = np.nan
        results = {}
        self.write(results, parameters, context, "OUTPUT", z, grid, crs)
        return results


class VerticalDistanceToStream(TopoToolboxAlgorithm):
    NAME = "vertdistance2stream"
    DISPLAY = "Height above nearest drainage (vertical distance to stream)"
    GROUP_ID = "flow"
    TAGS = "hand,height above nearest drainage,relative elevation,floodplain"
    HELP = ("<p>Vertical distance of each cell above the stream cell it "
            "drains to (HAND, <code>FlowObject.vertdistance2stream</code>)."
            "</p><p>The streams are defined by an upstream area threshold "
            "(or stream pixels / channel heads).</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_stream_params(advanced_modifiers=True)
        self.add_flow_params()
        self.add_raster_out("OUTPUT", "Height above nearest drainage")
        self.add_raster_out("STREAMS", "Stream pixels", optional=True,
                            default_on=False)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        s, _ = self.stream(parameters, context, feedback, grid, crs, fd)
        self.check(feedback, 70, "Computing vertical distance...")
        out = fd.vertdistance2stream(s, grid)
        z = np.asarray(out.z, dtype=np.float32)
        z[np.isnan(grid.z)] = np.nan
        results = {}
        self.write(results, parameters, context, "OUTPUT", z, grid, crs)
        self.write(results, parameters, context, "STREAMS",
                   np.asarray(s.gridmask, dtype=np.uint8), grid, crs)
        return results


class _SeedMap(TopoToolboxAlgorithm):
    GROUP_ID = "flow"
    METHOD = "dependencemap"

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_raster("SEED_RASTER", "Seed raster (non-zero cells)",
                        optional=True)
        self.add_source("SEED_VECTOR", "Seed features (points, lines or "
                        "polygons)", [SRC_ANY_GEOM], optional=True)
        self.add_flow_params()
        self.add_raster_out("OUTPUT", self.DISPLAY)

    def _execute(self, parameters, context, feedback):
        grid, crs = self.dem(parameters, context, feedback)
        seed = self.mask_from("SEED_RASTER", "SEED_VECTOR", parameters,
                              context, feedback, grid, crs)
        if seed is None or not seed.any():
            raise QgsProcessingException(
                "Give a seed raster or seed features that overlap the DEM.")
        fd = self.flow(parameters, context, feedback, grid, crs)
        self.check(feedback, 60, "Computing {}...".format(self.METHOD))
        out = getattr(fd, self.METHOD)(seed.astype(np.uint8))
        z = np.asarray(out.z, dtype=np.uint8)
        z = np.where(np.isnan(grid.z), 255, z).astype(np.uint8)
        results = {}
        self.write(results, parameters, context, "OUTPUT", z, grid, crs,
                   nodata=255)
        return results


class DependenceMap(_SeedMap):
    NAME = "dependencemap"
    DISPLAY = "Upslope area of features (dependence map)"
    METHOD = "dependencemap"
    TAGS = "upslope,contributing area,dependence"
    HELP = ("<p>All cells that drain into the seed cells "
            "(<code>FlowObject.dependencemap</code>). Seeds come from a "
            "raster (non-zero) and/or vector features.</p>")


class InfluenceMap(_SeedMap):
    NAME = "influencemap"
    DISPLAY = "Downslope area of features (influence map)"
    METHOD = "influencemap"
    TAGS = "downslope,influence,flow path"
    HELP = ("<p>All cells that are downstream of the seed cells "
            "(<code>FlowObject.influencemap</code>). Seeds come from a "
            "raster (non-zero) and/or vector features.</p>")


class ImposeMinFlow(TopoToolboxAlgorithm):
    NAME = "imposemin_flow"
    DISPLAY = "Impose minimum downstream gradient (DEM carving)"
    GROUP_ID = "flow"
    TAGS = "imposemin,carve,hydrological conditioning,burn"
    HELP = ("<p>Carves the DEM so that elevations decrease (by at least the "
            "minimum gradient) along all flow paths "
            "(<code>imposemin</code> applied to the FlowObject).</p>")

    def initAlgorithm(self, config=None):
        self.add_dem()
        self.add_number("MIN_GRADIENT", "Minimum downward gradient "
                        "(dimensionless slope)", 0.0, 0.0)
        self.add_flow_params()
        self.add_raster_out("OUTPUT", "Carved DEM")
        self.add_raster_out("DIFFERENCE", "Carving depth (DEM - carved)",
                            optional=True, default_on=False)

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        grid, crs = self.dem(parameters, context, feedback)
        fd = self.flow(parameters, context, feedback, grid, crs)
        self.check(feedback, 60, "Imposing minimum gradient...")
        out = tt.imposemin(fd, grid, self.parameterAsDouble(
            parameters, "MIN_GRADIENT", context))
        z = np.asarray(out.z if hasattr(out, "z") else out, dtype=np.float32)
        z[np.isnan(grid.z)] = np.nan
        results = {}
        self.write(results, parameters, context, "OUTPUT", z, grid, crs)
        self.write(results, parameters, context, "DIFFERENCE",
                   np.asarray(grid.z, dtype=np.float32) - z, grid, crs)
        return results


ALGORITHMS = [FlowAccumulation, DrainageBasins, Outlets, FlowPath,
              FlowDistance, VerticalDistanceToStream, DependenceMap,
              InfluenceMap, ImposeMinFlow]
