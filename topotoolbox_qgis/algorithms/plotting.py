# -*- coding: utf-8 -*-
"""Thread safe matplotlib helpers (no pyplot, Agg canvas)."""

import os


def new_figure(width=9.0, height=5.0, nrows=1, ncols=1):
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    fig = Figure(figsize=(width, height), dpi=120)
    FigureCanvasAgg(fig)
    axes = fig.subplots(nrows, ncols)
    return fig, axes


def save_figure(fig, path):
    folder = os.path.dirname(path)
    if folder and not os.path.isdir(folder):
        os.makedirs(folder, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path)
    return path


def write_csv(path, columns):
    """Write equally long columns ({name: sequence}) to a CSV file.

    Comma separated, UTF-8 with a header row; NaN/None become empty cells.
    Returns the path.
    """
    import csv
    import math

    folder = os.path.dirname(path)
    if folder and not os.path.isdir(folder):
        os.makedirs(folder, exist_ok=True)
    names = list(columns.keys())
    data = [list(columns[n]) for n in names]
    n_rows = len(data[0]) if data else 0
    if any(len(d) != n_rows for d in data):
        raise ValueError("CSV columns have different lengths")

    def cell(v):
        if v is None:
            return ""
        try:
            f = float(v)
        except (TypeError, ValueError):
            return str(v)
        if math.isnan(f) or math.isinf(f):
            return ""
        if f == int(f) and abs(f) < 1e15 and not isinstance(v, float):
            return str(int(f))
        return repr(f)

    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(names)
        for i in range(n_rows):
            w.writerow([cell(d[i]) for d in data])
    return path


def node_columns(s, grid, nals, order_keys=("network", "dist")):
    """Columns of a per-node CSV: node, x, y, receiver and the given NALs.

    Rows are sorted by the ``order_keys`` present in ``nals`` (by default
    network, then distance from the outlet), so each profile is contiguous.
    """
    from collections import OrderedDict
    import numpy as np
    from .. import flow_utils

    xs, ys = flow_utils.node_xy(s, grid)
    recv = flow_utils.receivers(s)
    keys = [k for k in reversed(order_keys) if k in nals]
    order = np.lexsort([np.asarray(nals[k]) for k in keys]) if keys else \
        np.arange(s.stream.size)
    cols = OrderedDict()
    cols["node"] = order.astype(np.int64)
    cols["x"] = np.asarray(xs)[order]
    cols["y"] = np.asarray(ys)[order]
    cols["receiver"] = recv[order]
    for k, v in nals.items():
        v = np.asarray(v)[order]
        if k == "network":
            v = v.astype(np.int64)
        cols[k] = v
    return cols
