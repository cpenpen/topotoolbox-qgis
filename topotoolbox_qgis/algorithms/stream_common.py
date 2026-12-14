# -*- coding: utf-8 -*-
"""Node attributes of stream networks and their vector/raster output."""

from collections import OrderedDict

import numpy as np

from qgis.core import Qgis

from ..io_utils import (make_fields, py_value, point_feature,
                        line_feature)
from .. import flow_utils

# key: (label, field kind, link aggregation)
#   aggregation: "first" value at the upstream node of the link,
#                "ends"  two fields <key>_up and <key>_down,
#                "mean"/"max"/"min" over the nodes of the link
ATTRS = OrderedDict([
    ("strahler", ("Strahler stream order", "int", "first")),
    ("shreve", ("Shreve stream order (magnitude)", "int", "first")),
    ("dist", ("Distance from the outlet", "double", "ends")),
    ("dist_chmax", ("Maximum distance from a channel head", "double",
                    "max")),
    ("dist_chmin", ("Minimum distance from a channel head", "double",
                    "min")),
    ("z", ("Elevation", "double", "ends")),
    ("area", ("Upstream area (map units²)", "double", "max")),
    ("gradient", ("Stream gradient (tangent)", "double", "mean")),
    ("ksn", ("Normalized steepness index ksn", "double", "mean")),
    ("chi", ("Chi (integral of the upstream area)", "double", "mean")),
    ("network", ("Connected network id (conncomps)", "long", "first")),
])
ATTR_KEYS = list(ATTRS.keys())
ATTR_LABELS = [ATTRS[k][0] for k in ATTR_KEYS]


def compute_attrs(keys, s, grid, acc, theta=0.45, a0=1e6, mn=0.45,
                  impose=True, k_grid=None, z_override=None):
    """Return an OrderedDict key -> node attribute list (float64)."""
    out = OrderedDict()
    z = None

    def elevation():
        nonlocal z
        if z is None:
            if z_override is not None:
                z = np.asarray(z_override, dtype=np.float64)
            else:
                z = np.asarray(s.ezgetnal(grid), dtype=np.float64)
        return z

    for key in keys:
        if key == "strahler":
            out[key] = np.asarray(s.streamorder("strahler"), np.float64)
        elif key == "shreve":
            out[key] = np.asarray(s.streamorder("shreve"), np.float64)
        elif key == "dist":
            out[key] = np.asarray(s.distance("from_outlet"), np.float64)
        elif key == "dist_chmax":
            out[key] = np.asarray(s.distance("max_from_ch"), np.float64)
        elif key == "dist_chmin":
            out[key] = np.asarray(s.distance("min_from_ch"), np.float64)
        elif key == "z":
            out[key] = elevation()
        elif key == "area":
            out[key] = np.asarray(s.ezgetnal(acc), np.float64) * \
                grid.cellsize ** 2
        elif key == "gradient":
            zz = elevation().astype(np.float32)
            out[key] = np.asarray(s.gradient(zz, impose=impose), np.float64)
        elif key == "ksn":
            zz = elevation().astype(np.float32)
            with np.errstate(divide="ignore", invalid="ignore"):
                out[key] = np.asarray(s.ksn(zz, acc, impose=impose,
                                            theta=theta), np.float64)
        elif key == "chi":
            with np.errstate(divide="ignore", invalid="ignore"):
                out[key] = np.asarray(s.chitransform(
                    acc, a0=a0, mn=mn, k=k_grid, correctcellsize=True),
                    np.float64)
        elif key == "network":
            out[key] = np.asarray(s.conncomps(), np.float64)
        else:
            raise ValueError(key)
    return out


def _spec_for(key, kind=None):
    if key in ATTRS:
        label, kind_, agg = ATTRS[key]
        return kind or kind_, agg
    return kind or "double", "mean"


def node_fields(nals):
    spec = [("node", "long"), ("row", "int"), ("col", "int")]
    for key in nals:
        kind, _ = _spec_for(key)
        spec.append((key, kind))
    return spec


def line_fields(nals, mode):
    spec = [("link_id", "long"), ("to_link", "long"), ("length", "double"),
            ("n_nodes", "long")] if mode == "links" else \
        [("edge_id", "long"), ("from_node", "long"), ("to_node", "long"),
         ("length", "double")]
    for key in nals:
        kind, agg = _spec_for(key)
        if agg == "ends":
            spec.append((key + "_up", kind))
            spec.append((key + "_down", kind))
        else:
            spec.append((key, kind))
    return spec


def write_nodes(sink, s, grid, nals, feedback, mask=None):
    spec = node_fields(nals)
    fields = make_fields(spec)
    rows, cols = flow_utils.node_rows_cols(s)
    xs, ys = flow_utils.node_xy(s, grid)
    kinds = [k for _, k in spec]
    arrays = list(nals.values())
    idx = np.arange(s.stream.size) if mask is None else np.flatnonzero(mask)
    n = 0
    for i in idx:
        if n % 5000 == 0 and feedback.isCanceled():
            break
        vals = [int(i), int(rows[i]), int(cols[i])]
        vals += [py_value(a[i], kinds[3 + j]) for j, a in enumerate(arrays)]
        sink.addFeature(point_feature(fields, xs[i], ys[i], vals))
        n += 1
    return n


def write_lines(sink, s, grid, nals, mode, feedback):
    spec = line_fields(nals, mode)
    fields = make_fields(spec)
    xs, ys = flow_utils.node_xy(s, grid)
    dnode = flow_utils.node_to_node_distance_nal(s)
    keys = list(nals.keys())
    aggs = [_spec_for(k) for k in keys]
    count = 0
    if mode == "links":
        links = flow_utils.stream_links(s)
        start_of = {int(l[0]): i + 1 for i, l in enumerate(links)}
        for i, path in enumerate(links):
            if i % 2000 == 0 and feedback.isCanceled():
                break
            src_nodes = path[:-1]
            vals = [i + 1, start_of.get(int(path[-1]), -1),
                    float(dnode[src_nodes].sum()), int(path.size)]
            for key, (kind, agg) in zip(keys, aggs):
                a = nals[key]
                if agg == "ends":
                    vals.append(py_value(a[path[0]], kind))
                    vals.append(py_value(a[path[-1]], kind))
                    continue
                v = a[src_nodes]
                v = v[np.isfinite(v)]
                if v.size == 0:
                    vals.append(None)
                elif agg == "first":
                    vals.append(py_value(a[path[0]], kind))
                elif agg == "max":
                    vals.append(py_value(v.max(), kind))
                elif agg == "min":
                    vals.append(py_value(v.min(), kind))
                else:
                    vals.append(py_value(v.mean(), kind))
            sink.addFeature(line_feature(fields, xs[path], ys[path], vals))
            count += 1
    else:
        src = np.asarray(s.source)
        tgt = np.asarray(s.target)
        for e in range(src.size):
            if e % 5000 == 0 and feedback.isCanceled():
                break
            u, v = int(src[e]), int(tgt[e])
            vals = [e + 1, u, v, float(dnode[u])]
            for key, (kind, agg) in zip(keys, aggs):
                a = nals[key]
                if agg == "ends":
                    vals.append(py_value(a[u], kind))
                    vals.append(py_value(a[v], kind))
                else:
                    vals.append(py_value(a[u], kind))
            sink.addFeature(line_feature(fields, xs[[u, v]], ys[[u, v]],
                                         vals))
            count += 1
    return count


def node_sink_type():
    return Qgis.WkbType.Point


def line_sink_type():
    return Qgis.WkbType.LineString
