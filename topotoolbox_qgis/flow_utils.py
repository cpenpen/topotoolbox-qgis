# -*- coding: utf-8 -*-
"""Helpers around FlowObject / StreamObject construction and stream output."""

import numpy as np

from qgis.core import QgsProcessingException

from .io_utils import ttb, pixel_centers

_BC_GRID_CLASS = None


def _nan_aware_auxiliary_topography(grid, bc, hybrid=True):
    """Same as GridObject.auxiliary_topography but NaN-aware with a custom bc.

    topotoolbox only treats NoData (NaN) pixels as boundary pixels when no
    boundary condition array is supplied.  This replicates the library code
    so that user supplied boundary conditions are combined with the NoData
    handling of the library.
    """
    from topotoolbox import _grid  # pylint: disable=import-outside-toplevel

    dims = grid.dims
    dem = np.array(np.asarray(grid.z), dtype=np.float32, copy=True,
                   order="K")
    bc = np.array(np.asarray(bc), dtype=np.uint8, copy=True, order="K")
    filled_dem = np.zeros_like(dem)
    nans = np.isnan(dem)
    dem[nans] = -np.inf
    bc[nans] = 1
    queue = np.zeros(np.prod(dem.shape), dtype=np.int64)
    if hybrid:
        _grid.fillsinks_hybrid(filled_dem, queue, dem, bc, dims)
    else:
        _grid.fillsinks(filled_dem, dem, bc, dims)
    dem[nans] = np.nan
    filled_dem[nans] = np.nan
    flats = np.zeros_like(dem, dtype=np.int32)
    _grid.identifyflats(flats, filled_dem, dims)
    costs = np.zeros_like(dem, dtype=np.float32)
    conncomps = np.zeros_like(dem, dtype=np.int64)
    _grid.gwdt_computecosts(costs, conncomps, flats, dem, filled_dem, dims)
    aux = np.zeros_like(flats, dtype=np.float32)
    prev = conncomps
    heap = queue
    back = np.zeros_like(flats, dtype=np.int64)
    _grid.gwdt(aux, prev, costs, flats, heap, back, dims)
    return (aux, filled_dem, flats)


def _bc_grid_class():
    global _BC_GRID_CLASS
    if _BC_GRID_CLASS is None:
        tt = ttb()

        class BCGridObject(tt.GridObject):
            """GridObject whose auxiliary topography is NaN aware with bc."""

            def auxiliary_topography(self, bc=None, hybrid=True):
                if bc is None or not np.isnan(self.z).any():
                    return super().auxiliary_topography(bc, hybrid)
                try:
                    return _nan_aware_auxiliary_topography(self, bc, hybrid)
                except ImportError:
                    return super().auxiliary_topography(bc, hybrid)

        _BC_GRID_CLASS = BCGridObject
    return _BC_GRID_CLASS


def default_bc(grid):
    """The boundary conditions topotoolbox uses by default (edges + NoData)."""
    z = np.asarray(grid.z)
    bc = np.ones(z.shape, dtype=np.uint8)
    bc[1:-1, 1:-1] = 0
    bc[np.isnan(z)] = 1
    return bc


def combined_bc(grid, extra_mask):
    """Default boundary conditions plus user given outlet pixels."""
    bc = default_bc(grid)
    if extra_mask is not None:
        bc[np.asarray(extra_mask, dtype=bool)] = 1
    return bc


def fillsinks(grid, extra_bc_mask=None, hybrid=True):
    if extra_bc_mask is None:
        return grid.fillsinks(hybrid=hybrid)
    bc = combined_bc(grid, extra_bc_mask)
    work = grid.duplicate_with_new_data(np.asarray(grid.z, dtype=np.float32))
    nans = np.isnan(work.z)
    work.z[nans] = -np.inf
    out = work.fillsinks(bc=bc, hybrid=hybrid)
    out.z[nans] = np.nan
    return out


def make_flow(grid, extra_bc_mask=None, sink_resolution="carve", hybrid=True):
    tt = ttb()
    if sink_resolution not in ("carve", "lcat"):
        raise QgsProcessingException(
            "Unknown sink resolution method {}".format(sink_resolution))
    kwargs = {"hybrid": hybrid} if sink_resolution == "carve" else {}
    if extra_bc_mask is None:
        return tt.FlowObject(grid, sink_resolution=sink_resolution, **kwargs)
    cls = _bc_grid_class()
    g = cls()
    g.__dict__.update(grid.__dict__)
    bc = combined_bc(grid, extra_bc_mask)
    return tt.FlowObject(g, bc=bc, sink_resolution=sink_resolution, **kwargs)


# ---------------------------------------------------------------------------
# Stream network geometry
# ---------------------------------------------------------------------------

def node_rows_cols(s):
    rows, cols = s.node_indices
    return np.asarray(rows), np.asarray(cols)


def node_xy(s, grid):
    rows, cols = node_rows_cols(s)
    return pixel_centers(grid, rows, cols)


def receivers(s):
    n = s.stream.size
    recv = np.full(n, -1, dtype=np.int64)
    recv[np.asarray(s.source)] = np.asarray(s.target)
    return recv


def indegree(s):
    return np.bincount(np.asarray(s.target, dtype=np.int64),
                       minlength=s.stream.size)


def stream_links(s):
    """Split the network into links (channel head/confluence -> confluence/outlet).

    Returns a list of int arrays of node indices, ordered downstream.  The
    last node of a link is the first node of its downstream link (or an
    outlet).
    """
    recv = receivers(s)
    indeg = indegree(s)
    starts = np.flatnonzero((indeg != 1) & (recv >= 0))
    links = []
    for u in starts:
        path = [int(u)]
        v = int(recv[u])
        guard = 0
        while v >= 0:
            path.append(v)
            if indeg[v] != 1:
                break
            v = int(recv[v])
            guard += 1
            if guard > s.stream.size:
                raise QgsProcessingException("Cycle in stream network")
        links.append(np.asarray(path, dtype=np.int64))
    return links


def node_to_node_distance_nal(s):
    """Distance from each node to its receiver (0 at outlets)."""
    d = np.zeros(s.stream.size, dtype=np.float64)
    d[np.asarray(s.source)] = np.asarray(s.node_to_node_distance())
    return d


def snap_to_nodes(s, grid, xs, ys, max_distance):
    """Indices of the stream nodes nearest to the given points.

    Returns (node_indices, distances, ok_mask).  Points farther than
    ``max_distance`` (map units, <=0 means unlimited) are flagged False.
    """
    from scipy.spatial import cKDTree

    nx, ny = node_xy(s, grid)
    if nx.size == 0:
        raise QgsProcessingException("The stream network is empty.")
    tree = cKDTree(np.column_stack([nx, ny]))
    dist, idx = tree.query(np.column_stack([xs, ys]), k=1)
    dist = np.atleast_1d(dist)
    idx = np.atleast_1d(idx)
    if max_distance and max_distance > 0:
        ok = dist <= max_distance
    else:
        ok = np.ones(dist.shape, dtype=bool)
    return idx.astype(np.int64), dist, ok


def nal_to_grid(s, nal, fill=np.nan, dtype=np.float32):
    """Map a node attribute list onto a full raster."""
    out = np.full(s.shape, fill, dtype=dtype)
    rows, cols = node_rows_cols(s)
    out[rows, cols] = np.asarray(nal).astype(dtype)
    return out
