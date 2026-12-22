# -*- coding: utf-8 -*-
"""Doline (closed depression) detection and morphometry.

Pure numpy/scipy, independent of QGIS, so that it can be tested on synthetic
surfaces.  Conventions used throughout:

* grids are north-up; a crop is described by the map coordinates of the
  centre of its first cell (``x0``, ``y0``) and the cell size ``cs``; rows
  go south (``y = y0 - row * cs``), columns go east (``x = x0 + col * cs``);
* azimuths are in degrees clockwise from north; axis azimuths are given in
  [0, 180), direction azimuths in [0, 360);
* a polygon is a list of rings (``N x 2`` arrays, first = exterior, then the
  holes); a shape is a list of polygons.
"""

import heapq
import math

import numpy as np

EIGHT = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0),
         (1, 1)]
# A cell belongs to a depression when the filled surface is at least this
# much (z units) above it: removes float32 round-off of the filling.
DEPTH_EPS = 1e-3


# ---------------------------------------------------------------------------
# Detection
# ---------------------------------------------------------------------------

def find_depressions(z, filled, min_depth, min_cells=1, max_cells=0,
                     exclude_edge=True, tolerance=0.0):
    """Label the closed depressions of a DEM.

    ``filled`` is the sink-filled DEM.  A depression is an 8-connected set of
    cells lying more than ``tolerance`` (at least DEPTH_EPS) below the filled
    surface, at one and the same fill (spill) level.  The tolerance keeps
    DEM noise around the rim (tiny pits on flat ground) from joining the
    depression.  Depressions shallower than ``min_depth``, smaller than
    ``min_cells`` or (if ``max_cells`` > 0) larger than ``max_cells`` are
    dropped; with ``exclude_edge`` also those touching the DEM border or
    NoData (they are incomplete).

    Returns (labels, records); labels are 1..n (0 = none) and records a list
    of dicts with ``label``, ``cells``, ``depth``, ``spill`` and ``zmin``.
    """
    from scipy import ndimage
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    z = np.asarray(z, dtype=np.float64)
    filled = np.asarray(filled, dtype=np.float64)
    valid = np.isfinite(z) & np.isfinite(filled)
    depth = np.where(valid, filled - z, 0.0)
    region = depth > max(float(tolerance), DEPTH_EPS)
    ids = np.full(z.shape, -1, np.int64)
    cells_idx = np.flatnonzero(region.ravel())
    if cells_idx.size == 0:
        return np.zeros(z.shape, np.int32), []
    ids.ravel()[cells_idx] = np.arange(cells_idx.size)
    src, dst = [], []
    for dr, dc in ((0, 1), (1, -1), (1, 0), (1, 1)):
        b = _shift(ids, dr, dc, -1)
        fb = _shift(filled, dr, dc, np.nan)
        ok = (ids >= 0) & (b >= 0) & (filled == fb)
        src.append(ids[ok])
        dst.append(b[ok])
    src = np.concatenate(src)
    dst = np.concatenate(dst)
    m = cells_idx.size
    graph = coo_matrix((np.ones(src.size, np.int8), (src, dst)),
                       shape=(m, m))
    n, comp = connected_components(graph, directed=False)
    lab = np.zeros(z.shape, np.int64)
    lab.ravel()[cells_idx] = comp + 1
    idx = np.arange(1, n + 1)
    cells = np.bincount(lab.ravel(), minlength=n + 1)[1:]
    spill = np.asarray(ndimage.maximum(np.where(region, filled, -np.inf),
                                       lab, idx), float)
    zmin = np.asarray(ndimage.minimum(np.where(region, z, np.inf), lab, idx),
                      float)
    maxd = spill - zmin
    keep = (maxd >= min_depth) & (cells >= max(int(min_cells), 1))
    if max_cells and max_cells > 0:
        keep &= cells <= max_cells
    if exclude_edge:
        border = ~valid
        border[0, :] = border[-1, :] = True
        border[:, 0] = border[:, -1] = True
        near = ndimage.binary_dilation(border, structure=np.ones((3, 3),
                                                                 bool))
        touches = np.asarray(ndimage.maximum(near, lab, idx), bool)
        keep &= ~touches
    new_id = np.zeros(n + 1, np.int32)
    new_id[1:][keep] = np.arange(1, int(keep.sum()) + 1, dtype=np.int32)
    out = new_id[lab]
    records = []
    for old in np.flatnonzero(keep):
        records.append({"label": int(new_id[old + 1]),
                        "cells": int(cells[old]), "depth": float(maxd[old]),
                        "spill": float(spill[old]),
                        "zmin": float(zmin[old])})
    return out, records


def smooth_dem(z, sigma_cells):
    """Gaussian smoothing that ignores NoData (normalised convolution)."""
    from scipy import ndimage

    if not sigma_cells or sigma_cells <= 0:
        return z
    valid = np.isfinite(z)
    num = ndimage.gaussian_filter(np.where(valid, z, 0.0), sigma_cells,
                                  mode="nearest")
    den = ndimage.gaussian_filter(valid.astype(float), sigma_cells,
                                  mode="nearest")
    with np.errstate(invalid="ignore", divide="ignore"):
        out = num / den
    return np.where(valid, out, np.nan)


def _shift(a, dr, dc, fill):
    """Array whose [r, c] is a[r + dr, c + dc] (``fill`` outside)."""
    out = np.full(a.shape, fill, dtype=a.dtype)
    rows, cols = a.shape
    rs, re = max(0, -dr), rows - max(0, dr)
    cs_, ce = max(0, -dc), cols - max(0, dc)
    out[rs:re, cs_:ce] = a[rs + dr:re + dr, cs_ + dc:ce + dc]
    return out


def hminima_markers(z, inside, h):
    """Markers of the minima of ``z`` (within ``inside``) deeper than ``h``.

    h-minima transform (morphological reconstruction by erosion of z + h
    over z, Soille 2003) followed by the detection of its regional minima.
    Cells outside ``inside`` act as infinitely high walls.  Returns
    (markers, n) with markers 1..n.
    """
    from scipy import ndimage

    big = np.inf
    zc = np.where(inside, z, big)
    m = np.where(inside, z + h, big)
    foot = np.ones((3, 3), bool)
    while True:
        er = ndimage.grey_erosion(m, footprint=foot, mode="constant",
                                  cval=big)
        new = np.where(inside, np.maximum(er, zc), big)
        if np.array_equal(new, m):
            break
        m = new
    er = ndimage.grey_erosion(m, footprint=foot, mode="constant", cval=big)
    cand = inside & (m <= er)
    # a plateau is a regional minimum only if none of its cells has an
    # equally high neighbour that does have a lower neighbour
    bad = np.zeros(m.shape, bool)
    for dr, dc in EIGHT:
        mn = _shift(m, dr, dc, big)
        cn = _shift(cand, dr, dc, True)
        bad |= cand & ~cn & (mn == m)
    comp, n = ndimage.label(cand, structure=foot)
    if n == 0:
        return np.zeros(m.shape, np.int32), 0
    comp_bad = np.asarray(ndimage.maximum(bad, comp, np.arange(1, n + 1)),
                          bool)
    new_id = np.zeros(n + 1, np.int32)
    good = ~comp_bad
    new_id[1:][good] = np.arange(1, int(good.sum()) + 1, dtype=np.int32)
    return new_id[comp], int(good.sum())


def watershed(z, inside, markers):
    """Marker-controlled watershed (priority flood, 8-connected).

    Every cell of ``inside`` gets the label of the marker whose flood
    reaches it first when the surface is flooded from the markers upwards.
    """
    rows, cols = z.shape
    lab = np.where(inside, markers, 0).astype(np.int32)
    done = lab > 0
    heap = []
    counter = 0
    zf = z.ravel()
    for i in np.flatnonzero(done.ravel()):
        heapq.heappush(heap, (zf[i], counter, int(i)))
        counter += 1
    inside_f = inside.ravel()
    lab_f = lab.ravel()
    done_f = done.ravel()
    while heap:
        _, _, i = heapq.heappop(heap)
        r, c = divmod(i, cols)
        li = lab_f[i]
        for dr, dc in EIGHT:
            rr, cc = r + dr, c + dc
            if 0 <= rr < rows and 0 <= cc < cols:
                j = rr * cols + cc
                if inside_f[j] and not done_f[j]:
                    done_f[j] = True
                    lab_f[j] = li
                    heapq.heappush(heap, (zf[j], counter, j))
                    counter += 1
    return lab_f.reshape(rows, cols)


def split_compound(z, inside, spill, h):
    """Split a compound depression into its nested closed depressions.

    ``z`` is a crop (NaN allowed outside), ``inside`` the cells of the
    compound depression and ``spill`` its spill level.  Minima deeper than
    ``h`` (h-minima) seed a watershed; every basin is then reduced to the
    closed depression around its lowest cell, i.e. the cells lower than the
    basin's own pour level (lowest saddle towards another basin, or the
    spill level of the compound).

    Returns None when the depression has a single minimum deeper than h,
    otherwise a list of (mask, pour_level) for each nested depression.
    """
    from scipy import ndimage

    zz = np.where(inside, z, np.inf)
    markers, n = hminima_markers(zz, inside, h)
    if n <= 1:
        return None
    basins = watershed(zz, inside, markers)
    pour = np.full(n + 1, float(spill))
    for dr, dc in EIGHT:
        bn = _shift(basins, dr, dc, 0)
        zn = _shift(zz, dr, dc, np.inf)
        edge = inside & (bn != basins) & (bn > 0)
        if not edge.any():
            continue
        lev = np.maximum(zz[edge], zn[edge])
        np.minimum.at(pour, basins[edge], lev)
    out = []
    foot = np.ones((3, 3), bool)
    for b in range(1, n + 1):
        cells = basins == b
        if not cells.any():
            continue
        low = cells & (zz < pour[b] - DEPTH_EPS)
        if not low.any():
            continue
        comp, k = ndimage.label(low, structure=foot)
        zb = np.where(cells, zz, np.inf)
        r, c = np.unravel_index(np.argmin(zb), zb.shape)
        keep = comp == comp[r, c] if comp[r, c] > 0 else low
        out.append((keep, float(pour[b])))
    return out if len(out) > 1 else None


# ---------------------------------------------------------------------------
# Outlines
# ---------------------------------------------------------------------------

def ring_area(ring):
    x, y = ring[:, 0], ring[:, 1]
    return 0.5 * float(np.sum(x[:-1] * y[1:] - x[1:] * y[:-1]))


def _point_in_ring(px, py, ring):
    x, y = ring[:, 0], ring[:, 1]
    x0, y0, x1, y1 = x[:-1], y[:-1], x[1:], y[1:]
    cond = (y0 > py) != (y1 > py)
    with np.errstate(divide="ignore", invalid="ignore"):
        xi = x0 + (py - y0) * (x1 - x0) / (y1 - y0)
    return bool(np.count_nonzero(cond & (px < xi)) % 2)


def nest_rings(rings):
    """Group closed rings into polygons (exterior + holes) by nesting depth."""
    rings = [np.asarray(r, float) for r in rings if len(r) >= 4]
    rings = [r if np.allclose(r[0], r[-1]) else np.vstack([r, r[:1]])
             for r in rings]
    rings = [r for r in rings if abs(ring_area(r)) > 0]
    order = sorted(range(len(rings)), key=lambda i: -abs(ring_area(rings[i])))
    rings = [rings[i] for i in order]
    parents = []
    depth = []
    for i, r in enumerate(rings):
        px, py = r[0]
        containers = [j for j in range(i) if _point_in_ring(px, py,
                                                             rings[j])]
        depth.append(len(containers))
        parents.append(containers[-1] if containers else None)
    polys = {}
    for i, r in enumerate(rings):
        if depth[i] % 2 == 0:
            polys[i] = [r]
    for i, r in enumerate(rings):
        if depth[i] % 2 == 1 and parents[i] in polys:
            polys[parents[i]].append(r)
    return [polys[k] for k in sorted(polys)]


def contour_outline(f, x0, y0, cs, level):
    """Closed contour(s) of ``f`` at ``level`` as a shape (list of polygons).

    ``f`` must be below ``level`` on its whole border.  Coordinates are map
    coordinates of the cell centres of the crop.
    """
    import contourpy

    rows, cols = f.shape
    xs = x0 + np.arange(cols) * cs
    ys = y0 - np.arange(rows) * cs
    gen = contourpy.contour_generator(xs, ys, np.asarray(f, np.float64),
                                      line_type="Separate")
    lines = gen.lines(level)
    return nest_rings(lines)


def doline_field(z, member, level):
    """Field whose contour at DEPTH_EPS / 2 outlines ``member`` at ``level``.

    Inside: depth below the level; outside: never above zero, so that the
    contour does not include lower neighbouring cells.
    """
    d = level - z
    out = np.where(member, d, np.minimum(d, 0.0))
    out = np.where(np.isfinite(out), out, -1.0)
    return np.pad(out, 1, mode="constant", constant_values=-1.0)


# ---------------------------------------------------------------------------
# Geometry of a shape
# ---------------------------------------------------------------------------

def shape_moments(shape):
    """Area, centroid and central second moments of a shape (Green)."""
    # use a local origin for numerical precision
    ox, oy = shape[0][0][0]
    a = sx = sy = sxx = syy = sxy = 0.0
    for poly in shape:
        for k, ring in enumerate(poly):
            x = ring[:, 0] - ox
            y = ring[:, 1] - oy
            x0, y0, x1, y1 = x[:-1], y[:-1], x[1:], y[1:]
            c = x0 * y1 - x1 * y0
            ra = 0.5 * c.sum()
            if ra == 0:
                continue
            sign = (1.0 if k == 0 else -1.0) * math.copysign(1.0, ra)
            a += sign * ra
            sx += sign * ((x0 + x1) * c).sum() / 6.0
            sy += sign * ((y0 + y1) * c).sum() / 6.0
            sxx += sign * ((x0 * x0 + x0 * x1 + x1 * x1) * c).sum() / 12.0
            syy += sign * ((y0 * y0 + y0 * y1 + y1 * y1) * c).sum() / 12.0
            sxy += sign * ((x0 * y1 + 2 * x0 * y0 + 2 * x1 * y1 + x1 * y0)
                           * c).sum() / 24.0
    if a <= 0:
        return None
    cx, cy = sx / a, sy / a
    mxx = sxx / a - cx * cx
    myy = syy / a - cy * cy
    mxy = sxy / a - cx * cy
    return {"area": a, "cx": cx + ox, "cy": cy + oy, "mxx": mxx,
            "myy": myy, "mxy": mxy}


def perimeter(shape):
    return float(sum(np.hypot(*np.diff(r, axis=0).T).sum()
                     for poly in shape for r in poly))


def azimuth(dx, dy):
    """Direction azimuth in [0, 360) of a vector (east, north)."""
    return math.degrees(math.atan2(dx, dy)) % 360.0


def axis_azimuth(dx, dy):
    """Axis azimuth in [0, 180)."""
    a = azimuth(dx, dy) % 180.0
    return 0.0 if abs(a - 180.0) < 1e-9 else a


def equivalent_ellipse(mom):
    """Ellipse with the same second moments: (major, minor, azimuth).

    Lengths are full axis lengths (2a, 2b); for a uniform ellipse the
    variance along an axis is (semi-axis)^2 / 4.
    """
    cov = np.array([[mom["mxx"], mom["mxy"]], [mom["mxy"], mom["myy"]]])
    w, v = np.linalg.eigh(cov)
    w = np.clip(w, 0.0, None)
    major = 4.0 * math.sqrt(w[1])
    minor = 4.0 * math.sqrt(w[0])
    vx, vy = v[0, 1], v[1, 1]
    return major, minor, axis_azimuth(vx, vy), (vx, vy)


def _edges(shape):
    segs = [np.column_stack([r[:-1], r[1:]]) for poly in shape for r in poly]
    return np.vstack(segs)  # x0, y0, x1, y1


def feret(shape):
    """Maximum Feret diameter: (length, p1, p2)."""
    pts = np.vstack([poly[0][:-1] for poly in shape])
    if len(pts) > 3:
        try:
            from scipy.spatial import ConvexHull
            pts = pts[ConvexHull(pts).vertices]
        except Exception:  # degenerate (collinear) shapes
            pass
    d = np.hypot(pts[:, None, 0] - pts[None, :, 0],
                 pts[:, None, 1] - pts[None, :, 1])
    i, j = np.unravel_index(np.argmax(d), d.shape)
    p1, p2 = pts[i], pts[j]
    # orient p1 -> p2 so that the azimuth is in [0, 180)
    if azimuth(p2[0] - p1[0], p2[1] - p1[1]) >= 180.0:
        p1, p2 = p2, p1
    return float(d[i, j]), p1, p2


def widest_perpendicular_chord(shape, p1, p2, step):
    """Longest straight segment inside the shape perpendicular to p1-p2.

    Chords are sampled every ``step`` along the p1-p2 axis.  Returns
    (length, q1, q2) or (0, None, None).
    """
    p1 = np.asarray(p1, float)
    u = np.asarray(p2, float) - p1
    length = float(np.hypot(*u))
    if length == 0:
        return 0.0, None, None
    u /= length
    v = np.array([-u[1], u[0]])
    e = _edges(shape)
    a = np.column_stack([e[:, 0] - p1[0], e[:, 1] - p1[1]])
    b = np.column_stack([e[:, 2] - p1[0], e[:, 3] - p1[1]])
    sa, ta = a @ u, a @ v
    sb, tb = b @ u, b @ v
    n = int(min(max(length / max(step, 1e-12), 50), 4000))
    # offset the samples by an irrational fraction to avoid vertices
    samples = (np.arange(n) + 0.5 + 1e-7 * math.pi) * (length / n)
    best = (0.0, None, None)
    chunk = max(1, int(2_000_000 // max(len(e), 1)))
    for k in range(0, n, chunk):
        s = samples[k:k + chunk][:, None]
        cross = (sa[None, :] - s) * (sb[None, :] - s) < 0
        with np.errstate(divide="ignore", invalid="ignore"):
            t = ta[None, :] + (s - sa[None, :]) * (tb - ta)[None, :] / \
                (sb - sa)[None, :]
        t = np.where(cross, t, np.nan)
        t.sort(axis=1)
        cnt = cross.sum(axis=1)
        for row in range(t.shape[0]):
            m = int(cnt[row]) // 2 * 2
            if m < 2:
                continue
            tt = t[row, :m]
            seg = tt[1::2] - tt[0::2]
            j = int(np.argmax(seg))
            if seg[j] > best[0]:
                s0 = float(s[row, 0])
                q1 = p1 + s0 * u + tt[2 * j] * v
                q2 = p1 + s0 * u + tt[2 * j + 1] * v
                best = (float(seg[j]), q1, q2)
    return best


def ray_length(shape, x, y, az):
    """Distance from (x, y) to the first boundary crossing towards az."""
    d = np.array([math.sin(math.radians(az)), math.cos(math.radians(az))])
    e = _edges(shape)
    px, py = e[:, 0], e[:, 1]
    ex, ey = e[:, 2] - px, e[:, 3] - py
    den = d[0] * ey - d[1] * ex
    wx, wy = px - x, py - y
    with np.errstate(divide="ignore", invalid="ignore"):
        t = (wx * ey - wy * ex) / den
        s = (wx * d[1] - wy * d[0]) / den
    ok = (den != 0) & (t > 1e-9) & (s >= 0) & (s <= 1)
    return float(t[ok].min()) if ok.any() else float("nan")


# ---------------------------------------------------------------------------
# Terrain inside a doline
# ---------------------------------------------------------------------------

def horn_gradient(z, cs):
    """dz/dx (east) and dz/dy (north) with Horn's 3x3 operator.

    NaN neighbours are replaced by the centre value; border cells use the
    nearest values.
    """
    z = np.asarray(z, np.float64)
    zp = np.pad(z, 1, mode="edge")
    centre = zp[1:-1, 1:-1]

    def nb(dr, dc):
        a = zp[1 + dr:zp.shape[0] - 1 + dr, 1 + dc:zp.shape[1] - 1 + dc]
        return np.where(np.isfinite(a), a, centre)

    gx = ((nb(-1, 1) + 2 * nb(0, 1) + nb(1, 1)) -
          (nb(-1, -1) + 2 * nb(0, -1) + nb(1, -1))) / (8.0 * cs)
    gy = ((nb(-1, -1) + 2 * nb(-1, 0) + nb(-1, 1)) -
          (nb(1, -1) + 2 * nb(1, 0) + nb(1, 1))) / (8.0 * cs)
    return gx, gy


def find_nadir(z, member, x0, y0, cs, tolerance=0.0):
    """Lowest point: centre of the connected lowest cells (within tolerance).

    Returns (x, y, zmin, n_cells).
    """
    from scipy import ndimage

    zz = np.where(member & np.isfinite(z), z, np.inf)
    r, c = np.unravel_index(np.argmin(zz), zz.shape)
    zmin = float(zz[r, c])
    low = zz <= zmin + max(tolerance, 0.0)
    comp, _ = ndimage.label(low, structure=np.ones((3, 3), bool))
    rr, cc = np.nonzero(comp == comp[r, c])
    return (x0 + cc.mean() * cs, y0 - rr.mean() * cs, zmin, int(rr.size))


def sector_slopes(z, member, x0, y0, cs, xn, yn, width, min_radius,
                  gx=None, gy=None):
    """Radial slope statistics in azimuth sectors around the nadir.

    The radial slope of a cell is the inclination of the terrain along the
    line from the nadir through the cell (positive = rising away from the
    nadir), i.e. along the diameter in that azimuth.  Sector k is centred on
    azimuth k * width.  Returns dict of arrays: az, n, mean, std, plus
    ``all`` (all radial slopes used).
    """
    if gx is None:
        gx, gy = horn_gradient(z, cs)
    rr, cc = np.nonzero(member & np.isfinite(z))
    x = x0 + cc * cs
    y = y0 - rr * cs
    dx, dy = x - xn, y - yn
    r = np.hypot(dx, dy)
    ok = r >= max(min_radius, 1e-9)
    dx, dy, r = dx[ok], dy[ok], r[ok]
    g = (gx[rr[ok], cc[ok]] * dx + gy[rr[ok], cc[ok]] * dy) / r
    slope = np.degrees(np.arctan(g))
    az = np.degrees(np.arctan2(dx, dy)) % 360.0
    k_n = int(round(360.0 / width))
    k = np.floor((az + width / 2.0) / width).astype(int) % k_n
    n = np.bincount(k, minlength=k_n)
    s1 = np.bincount(k, weights=slope, minlength=k_n)
    s2 = np.bincount(k, weights=slope * slope, minlength=k_n)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean = s1 / n
        var = (s2 - n * mean * mean) / (n - 1)
    std = np.sqrt(np.clip(var, 0.0, None))
    mean = np.where(n > 0, mean, np.nan)
    std = np.where(n > 1, std, np.nan)
    return {"az": np.arange(k_n) * width, "n": n, "mean": mean, "std": std,
            "all": slope}


def opposite_tests(sec, min_n, rel_threshold, k_sigma, use_se=True):
    """Compare every sector with the diametrically opposite one.

    For sectors i and i + 180 deg: D = S_i - S_opp, relative difference
    |D| / mean(S_i, S_opp) * 100 and the uncertainty of D,
    sigma_D = sqrt(s_i^2/n_i + s_opp^2/n_opp) (standard errors, default) or
    sqrt(s_i^2 + s_opp^2) (standard deviations).  The difference is
    significant when the relative difference >= rel_threshold (%) AND
    |D| >= k_sigma * sigma_D.  Returns a dict of per-sector arrays (each
    sector carries the test of its pair).
    """
    mean, std, n = sec["mean"], sec["std"], sec["n"]
    k_n = len(mean)
    opp = (np.arange(k_n) + k_n // 2) % k_n
    so, do, no = mean[opp], std[opp], n[opp]
    valid = (n >= min_n) & (no >= min_n) & np.isfinite(mean) & \
        np.isfinite(so)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        diff = mean - so
        avg = 0.5 * (mean + so)
        rel = np.where(avg > 0, np.abs(diff) / avg * 100.0, np.nan)
        if use_se:
            sig_d = np.sqrt(std ** 2 / n + do ** 2 / no)
        else:
            sig_d = np.sqrt(std ** 2 + do ** 2)
        zsc = np.where(sig_d > 0, np.abs(diff) / sig_d,
                       np.where(diff != 0, np.inf, 0.0))
    sig = valid & np.isfinite(rel) & (rel >= rel_threshold) & \
        (zsc >= k_sigma)
    diff = np.where(valid, diff, np.nan)
    rel = np.where(valid, rel, np.nan)
    sig_d = np.where(valid, sig_d, np.nan)
    zsc = np.where(valid, zsc, np.nan)
    return {"opp_az": sec["az"][opp], "opp_mean": so, "diff": diff,
            "rel": rel, "sigma": sig_d, "z": zsc, "sig": sig,
            "valid": valid}


def north_south(sec, tst, min_n):
    """North wall versus south wall (sectors centred on 0 and 180 deg).

    ns_valid = 1 when both walls have at least ``min_n`` cells;
    ns_steeper = 'N' or 'S' (the steeper wall) or '=' (identical);
    d_ns = slope(N) - slope(S) in degrees; ns_sig = 1 when the difference
    passes the relative and sigma tests of :func:`opposite_tests`.
    """
    nan = float("nan")
    out = {"slp_n": nan, "slp_s": nan, "sd_n": nan, "sd_s": nan,
           "cells_n": int(sec["n"][0]), "cells_s": 0, "d_ns": nan,
           "rel_ns_pct": nan, "z_ns": nan, "ns_valid": 0, "ns_steeper": "",
           "ns_sig": 0}
    half = len(sec["az"]) // 2
    out["cells_s"] = int(sec["n"][half])
    out["slp_n"] = float(sec["mean"][0])
    out["slp_s"] = float(sec["mean"][half])
    out["sd_n"] = float(sec["std"][0])
    out["sd_s"] = float(sec["std"][half])
    if not tst["valid"][0]:
        return out
    d = out["slp_n"] - out["slp_s"]
    out.update({"d_ns": d, "rel_ns_pct": float(tst["rel"][0]),
                "z_ns": float(tst["z"][0]), "ns_valid": 1,
                "ns_steeper": "N" if d > 0 else ("S" if d < 0 else "="),
                "ns_sig": int(bool(tst["sig"][0]))})
    return out


def band_index(values, edges):
    """Band number (1..n) of every value for ascending band ``edges``."""
    idx = np.searchsorted(edges, values, side="right")
    idx = np.clip(idx, 1, len(edges) - 1)
    return idx


def wilson_interval(k, n, zval=1.959964):
    """95 % Wilson score interval of a proportion k/n (in %)."""
    if n <= 0:
        return float("nan"), float("nan")
    p = k / n
    den = 1.0 + zval * zval / n
    centre = (p + zval * zval / (2 * n)) / den
    half = zval * math.sqrt(p * (1 - p) / n + zval * zval / (4 * n * n)) / den
    return 100.0 * (centre - half), 100.0 * (centre + half)


def circular_stats(az, axial=False):
    """Mean direction, mean resultant length and Rayleigh test of azimuths.

    ``az``: azimuths in degrees (clockwise from north); NaN values are
    ignored. With ``axial`` the values are axes (an azimuth and its
    opposite are the same, e.g. 0–180 for doline axes): the angles are
    doubled, the statistics computed and the mean halved (Mardia and Jupp
    2000, section 9.2). Returns a dict with ``n``, ``mean`` (0–360, or
    0–180 for axes), ``r`` (mean resultant length, 0–1, of the doubled
    angles for axes), ``circ_sd`` (circular standard deviation in degrees,
    √(−2 ln r), halved for axes), ``z`` (Rayleigh Z = n·r²) and ``p``
    (probability of a uniform distribution, Rayleigh test; Zar 2010,
    chapter 27; the approximation used by CircStat, Berens 2009).
    """
    a = np.asarray([v for v in np.ravel(az) if v is not None],
                   dtype=np.float64)
    a = a[np.isfinite(a)]
    n = int(a.size)
    nan = float("nan")
    out = {"n": n, "mean": nan, "r": nan, "circ_sd": nan, "z": nan,
           "p": nan}
    if n == 0:
        return out
    t = np.radians(a * (2.0 if axial else 1.0))
    s, c = float(np.sin(t).sum()), float(np.cos(t).sum())
    rn = math.hypot(s, c)
    r = min(rn / n, 1.0)
    out["r"] = r
    if rn > 1e-12 * n:
        mean = math.degrees(math.atan2(s, c)) % 360.0
        out["mean"] = (mean / 2.0) % 180.0 if axial else mean
    if r > 0:
        sd = math.degrees(math.sqrt(abs(-2.0 * math.log(r))))
        out["circ_sd"] = sd / 2.0 if axial else sd
    out["z"] = n * r * r
    if n < 2:
        return out
    p = math.exp(math.sqrt(1.0 + 4.0 * n + 4.0 * (n * n - rn * rn)) -
                 (1.0 + 2.0 * n))
    out["p"] = min(max(p, 0.0), 1.0)
    return out


def split_groups(n_items, n_groups):
    """Split 1..n_items into at most ``n_groups`` consecutive groups."""
    n_groups = max(1, min(int(n_groups), int(n_items)))
    return [[int(i) + 1 for i in g] for g in np.array_split(np.arange(n_items),
                                                 n_groups)]


# ---------------------------------------------------------------------------
# Complete morphometry of one doline
# ---------------------------------------------------------------------------

def morphometry(shape, z, member, x0, y0, cs, z_ref, params):
    """All morphometric parameters of one doline.

    ``shape``: outline; ``z``: DEM crop (NaN = NoData) with at least one cell
    of margin around the doline; ``member``: cells of the doline in the
    crop; ``z_ref``: rim (spill) level used for depth and volume.
    ``params``: dict with sector_width, min_cells, rel_threshold, k_sigma,
    use_se, nadir_tolerance, min_radius.

    Returns (attributes, geometry) dicts.
    """
    mom = shape_moments(shape)
    if mom is None:
        return None, None
    area = mom["area"]
    per = perimeter(shape)
    att = {"area": area, "perimeter": per,
           "circ": 4.0 * math.pi * area / per ** 2 if per > 0 else
           float("nan"),
           "dia_eq": 2.0 * math.sqrt(area / math.pi)}
    geo = {"centroid": (mom["cx"], mom["cy"])}

    # axes
    flen, f1, f2 = feret(shape)
    wlen, q1, q2 = widest_perpendicular_chord(shape, f1, f2, cs / 4.0)
    att.update({"fer_len": flen,
                "fer_az": axis_azimuth(f2[0] - f1[0], f2[1] - f1[1]),
                "fer_wid": wlen})
    att["fer_waz"] = (att["fer_az"] + 90.0) % 180.0
    att["elong"] = flen / wlen if wlen > 0 else float("nan")
    geo["feret_major"] = (tuple(f1), tuple(f2))
    geo["feret_minor"] = (tuple(q1), tuple(q2)) if q1 is not None else None
    emaj, emin, eaz, (vx, vy) = equivalent_ellipse(mom)
    att.update({"ell_maj": emaj, "ell_min": emin, "ell_az": eaz,
                "ell_ratio": emaj / emin if emin > 0 else float("nan")})
    cx, cy = mom["cx"], mom["cy"]
    geo["ellipse_major"] = ((cx - vx * emaj / 2, cy - vy * emaj / 2),
                            (cx + vx * emaj / 2, cy + vy * emaj / 2))
    geo["ellipse_minor"] = ((cx + vy * emin / 2, cy - vx * emin / 2),
                            (cx - vy * emin / 2, cy + vx * emin / 2))

    # elevation, depth, volume
    zin = np.where(member & np.isfinite(z), z, np.nan)
    xn, yn, zmin, n_low = find_nadir(z, member, x0, y0, cs,
                                     params.get("nadir_tolerance", 0.0))
    below = np.clip(z_ref - zin, 0.0, None)
    att.update({"z_rim": z_ref, "z_nadir": zmin, "depth": z_ref - zmin,
                "volume": float(np.nansum(below)) * cs * cs,
                "n_cells": int(np.count_nonzero(member))})
    att["mean_depth"] = att["volume"] / area if area > 0 else float("nan")

    # nadir offset from the geometric centre
    dx, dy = xn - cx, yn - cy
    dist = math.hypot(dx, dy)
    ux = math.sin(math.radians(att["fer_az"]))
    uy = math.cos(math.radians(att["fer_az"]))
    att.update({"nadir_x": xn, "nadir_y": yn, "cent_x": cx, "cent_y": cy,
                "off_dist": dist,
                "off_az": azimuth(dx, dy) if dist > 0 else float("nan"),
                "off_rel": dist / (att["dia_eq"] / 2.0),
                "off_major": dx * ux + dy * uy,
                "off_minor": -dx * uy + dy * ux})
    geo["nadir"] = (xn, yn)

    # slope asymmetry of opposite walls
    width = params["sector_width"]
    gx, gy = horn_gradient(z, cs)
    sec = sector_slopes(z, member, x0, y0, cs, xn, yn, width,
                        params.get("min_radius", cs), gx, gy)
    tst = opposite_tests(sec, params["min_cells"], params["rel_threshold"],
                         params["k_sigma"], params.get("use_se", True))
    half = len(sec["az"]) // 2
    pairs = np.arange(half)
    pv = tst["valid"][pairs]
    att["slp_mean"] = float(np.mean(sec["all"])) if sec["all"].size else \
        float("nan")
    att["n_pairs"] = int(pv.sum())
    att["n_sig"] = int((tst["sig"][pairs]).sum())
    att.update({"asym_az": float("nan"), "steep_slp": float("nan"),
                "gentle_slp": float("nan"), "d_slp": float("nan"),
                "rel_d_pct": float("nan"), "z_score": float("nan"),
                "asym_sig": 0})
    if pv.any():
        # the most asymmetric pair: the significant one with the largest
        # relative difference, else the largest relative difference
        rel = np.where(pv, tst["rel"][pairs], -1.0)
        sigp = tst["sig"][pairs]
        cand = np.where(sigp, rel, -1.0) if sigp.any() else rel
        i = int(np.argmax(cand))
        a, b = sec["mean"][i], tst["opp_mean"][i]
        steep_az = sec["az"][i] if a >= b else tst["opp_az"][i]
        att.update({"asym_az": float(steep_az),
                    "steep_slp": float(max(a, b)),
                    "gentle_slp": float(min(a, b)),
                    "d_slp": float(abs(a - b)),
                    "rel_d_pct": float(tst["rel"][i]),
                    "z_score": float(tst["z"][i]),
                    "asym_sig": int(bool(sigp[i]))})
    # north wall (sector centred on 0 deg) against south wall (180 deg)
    att.update(north_south(sec, tst, params["min_cells"]))
    # resultant vector of the sector mean slopes (all sectors with data)
    okm = (sec["n"] >= params["min_cells"]) & np.isfinite(sec["mean"])
    if okm.any():
        th = np.radians(sec["az"][okm])
        s = sec["mean"][okm]
        vx_, vy_ = (s * np.sin(th)).sum(), (s * np.cos(th)).sum()
        tot = np.abs(s).sum()
        att["vec_az"] = azimuth(vx_, vy_) if tot > 0 else float("nan")
        att["vec_r"] = math.hypot(vx_, vy_) / tot if tot > 0 else \
            float("nan")
    else:
        att["vec_az"] = att["vec_r"] = float("nan")

    rays = []
    for k in range(len(sec["az"])):
        ln = ray_length(shape, xn, yn, sec["az"][k])
        rays.append(ln)
    geo["sectors"] = {"az": sec["az"], "n": sec["n"], "mean": sec["mean"],
                      "std": sec["std"], "ray": np.asarray(rays),
                      **{k: tst[k] for k in ("opp_az", "opp_mean", "diff",
                                             "rel", "sigma", "z", "sig",
                                             "valid")}}
    return att, geo


# ---------------------------------------------------------------------------
# Helpers for given (e.g. hand-mapped) outlines
# ---------------------------------------------------------------------------

def shape_mask(shape, x0, y0, cs, rows, cols):
    """Cells of a crop whose centre lies inside the shape (holes excluded)."""
    from matplotlib.path import Path

    xs = x0 + np.arange(cols) * cs
    ys = y0 - np.arange(rows) * cs
    xx, yy = np.meshgrid(xs, ys)
    pts = np.column_stack([xx.ravel(), yy.ravel()])
    mask = np.zeros(rows * cols, bool)
    for poly in shape:
        inside = Path(poly[0]).contains_points(pts)
        for hole in poly[1:]:
            inside &= ~Path(hole).contains_points(pts)
        mask |= inside
    return mask.reshape(rows, cols)


def sample_bilinear(z, x0, y0, cs, xs, ys):
    """Bilinear interpolation of a crop at map coordinates (NaN outside)."""
    from scipy import ndimage

    cols = (np.asarray(xs, float) - x0) / cs
    rows = (y0 - np.asarray(ys, float)) / cs
    zz = np.where(np.isfinite(z), z, np.nan)
    return ndimage.map_coordinates(zz, [rows, cols], order=1, cval=np.nan,
                                   prefilter=False)


def boundary_points(shape, step):
    """Points every ``step`` along all rings of a shape."""
    out = []
    for poly in shape:
        for ring in poly:
            seg = np.diff(ring, axis=0)
            lens = np.hypot(seg[:, 0], seg[:, 1])
            for (px, py), (dx, dy), ln in zip(ring[:-1], seg, lens):
                k = max(int(math.ceil(ln / step)), 1)
                t = np.arange(k) / k
                out.append(np.column_stack([px + t * dx, py + t * dy]))
    return np.vstack(out) if out else np.zeros((0, 2))


def pixel_outline(member, x0, y0, cs):
    """Outline of a cell mask through the mid-points of the cell edges."""
    f = np.pad(member.astype(float), 1, mode="constant", constant_values=0.0)
    return contour_outline(f, x0 - cs, y0 + cs, cs, 0.5)


def trim_member(z, member, level, tolerance):
    """Cells of ``member`` deeper than ``tolerance`` below ``level``, keeping
    the connected part (8-connected) that contains the lowest cell."""
    from scipy import ndimage

    keep = member & np.isfinite(z) & (level - z > max(tolerance, DEPTH_EPS))
    if not keep.any():
        return keep
    zz = np.where(keep, z, np.inf)
    r, c = np.unravel_index(np.argmin(zz), zz.shape)
    comp, _ = ndimage.label(keep, structure=np.ones((3, 3), bool))
    return comp == comp[r, c]
