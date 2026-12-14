# -*- coding: utf-8 -*-
"""Knickzone detection in chi-elevation space with Total Variation Denoising.

The stream network is split into rivers (from every channel head downstream
until the river joins a river with a larger drainage area). Along each river
the elevation is resampled at regular chi intervals; the channel steepness
ksn = dz/dchi of every interval is denoised with 1-D Total Variation
Denoising (Condat 2013), which gives a piecewise-constant ksn with sharp
breaks. A knickzone is a continuous reach whose denoised ksn is higher than
the background ksn (a running median over a long window along the river).
Its magnitude is the excess height: the elevation drop beyond what the
background steepness would produce, integral of (ksn - ksn_bg) dchi.

References: Condat, L. (2013) A direct algorithm for 1D total variation
denoising, IEEE Signal Processing Letters 20(11); Gailleton, B. et al. (2019)
A segmentation approach for the reproducible extraction and quantification
of knickpoints from river long profiles, Earth Surface Dynamics 7, 211-230;
Perron, J. T. and Royden, L. (2013) An integral approach to bedrock river
profile analysis, Earth Surface Processes and Landforms 38.
"""

import numpy as np


def tvd(y, lam):
    """Exact 1-D Total Variation Denoising (Condat 2013).

    Returns x minimising 1/2 * sum((y - x)**2) + lam * sum(|x[i+1] - x[i]|).
    """
    y = np.asarray(y, dtype=np.float64)
    n = y.size
    x = np.empty(n)
    if n == 0:
        return x
    if lam <= 0 or n == 1:
        x[:] = y
        return x
    yl = y.tolist()
    k = k0 = kmin = kplus = 0
    vmin = yl[0] - lam
    vmax = yl[0] + lam
    umin = lam
    umax = -lam
    last = n - 1
    while True:
        if k == last:
            if umin < 0.0:
                x[k0:kmin + 1] = vmin
                k = k0 = kmin = kmin + 1
                vmin = yl[k]
                umin = lam
                umax = yl[k] + lam - vmax
            elif umax > 0.0:
                x[k0:kplus + 1] = vmax
                k = k0 = kplus = kplus + 1
                vmax = yl[k]
                umax = -lam
                umin = yl[k] - lam - vmin
            else:
                x[k0:n] = vmin + umin / (k - k0 + 1)
                return x
            continue
        k += 1
        yk = yl[k]
        umin += yk - vmin
        umax += yk - vmax
        if umin < -lam:
            x[k0:kmin + 1] = vmin
            k = k0 = kmin = kplus = kmin + 1
            vmin = yl[k]
            vmax = vmin + 2.0 * lam
            umin = lam
            umax = -lam
        elif umax > lam:
            x[k0:kplus + 1] = vmax
            k = k0 = kmin = kplus = kplus + 1
            vmax = yl[k]
            vmin = vmax - 2.0 * lam
            umin = lam
            umax = -lam
        else:
            if umin >= lam:
                vmin += (umin - lam) / (k - k0 + 1)
                umin = lam
                kmin = k
            if umax <= -lam:
                vmax += (umax + lam) / (k - k0 + 1)
                umax = -lam
                kplus = k


def split_rivers(source, target, n_nodes, area):
    """Split a stream network into rivers.

    Each river starts at a channel head and follows the flow downstream
    until it joins a river with a larger upstream area; the junction node is
    included as its last node. Returns a list of node index arrays ordered
    downstream (head first).
    """
    source = np.asarray(source, dtype=np.int64)
    target = np.asarray(target, dtype=np.int64)
    area = np.asarray(area, dtype=np.float64)
    recv = np.full(n_nodes, -1, dtype=np.int64)
    recv[source] = target
    # main donor of every node = donor with the largest upstream area
    main = np.full(n_nodes, -1, dtype=np.int64)
    if source.size:
        order = np.lexsort((area[source], target))   # by target, then area
        t_sorted = target[order]
        last = np.flatnonzero(np.concatenate((t_sorted[1:] != t_sorted[:-1],
                                              [True])))
        main[t_sorted[last]] = source[order][last]
    indeg = np.bincount(target, minlength=n_nodes)
    heads = np.flatnonzero(indeg == 0)
    rivers = []
    recv_l = recv.tolist()
    main_l = main.tolist()
    for h in heads.tolist():
        path = [h]
        v = h
        while recv_l[v] >= 0:
            r = recv_l[v]
            path.append(r)
            if main_l[r] != v:
                break
            v = r
        rivers.append(np.asarray(path, dtype=np.int64))
    return rivers


def noise_level(rivers, chi, z, dchi):
    """Robust noise (MAD) of the interval ksn of all rivers."""
    diffs = []
    for path in rivers:
        c = chi[path][::-1]
        zz = z[path][::-1]
        if c[-1] - c[0] < 5 * dchi:
            continue
        g = np.arange(c[0], c[-1], dchi)
        y = np.diff(np.interp(g, c, zz)) / dchi
        diffs.append(np.diff(y))
    if not diffs:
        return 0.0
    d = np.concatenate(diffs)
    return float(1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2))


def median_spacing(source, target, chi):
    d = np.abs(np.asarray(chi)[source] - np.asarray(chi)[target])
    d = d[d > 0]
    return float(np.median(d)) if d.size else 0.0


def detect(rivers, chi, z, dist, dchi, lam, window_m, min_height,
           head_buffer, cellsize, check=None):
    """Knickzones of all rivers.

    Returns (zones, ksn_node, bg_node): ``zones`` is a list of dicts with
    the river index, the base and lip node, the node path of the zone
    (downstream first) and its attributes; ``ksn_node`` and ``bg_node`` are
    node attribute lists with the denoised and background ksn of the
    interval below every node (NaN for river outlets).
    """
    from scipy.ndimage import median_filter

    n_nodes = chi.size
    ksn_node = np.full(n_nodes, np.nan)
    bg_node = np.full(n_nodes, np.nan)
    zones = []
    for rid, path in enumerate(rivers):
        if check is not None and rid % 50 == 0:
            check(rid / float(max(len(rivers), 1)))
        nodes = path[::-1]                        # outlet/junction first
        c = chi[nodes]
        zz = z[nodes]
        keep = np.concatenate(([True], np.diff(c) > 0))
        nodes, c, zz = nodes[keep], c[keep], zz[keep]
        if nodes.size < 3 or c[-1] - c[0] < 5 * dchi:
            continue
        m = int(np.floor((c[-1] - c[0]) / dchi))
        grid = c[0] + dchi * np.arange(m + 1)
        zg = np.interp(grid, c, zz)
        k = tvd(np.diff(zg) / dchi, lam)
        # mean denoised ksn over every node interval
        cum = np.concatenate(([0.0], np.cumsum(k) * dchi))
        dc = np.diff(c)
        kint = (np.interp(c[1:], grid, cum) - np.interp(c[:-1], grid, cum)) \
            / dc
        d = dist[nodes]
        step = np.mean(np.abs(np.diff(d))) if nodes.size > 1 else cellsize
        w = max(3, int(round(window_m / max(step, 1e-9))))
        bg = median_filter(kint, size=w, mode="nearest")
        # interval i lies between nodes[i] (downstream) and nodes[i+1]:
        # store it at the upstream node.
        ksn_node[nodes[1:]] = np.where(np.isnan(ksn_node[nodes[1:]]), kint,
                                       ksn_node[nodes[1:]])
        bg_node[nodes[1:]] = np.where(np.isnan(bg_node[nodes[1:]]), bg,
                                      bg_node[nodes[1:]])
        steep = kint > bg
        e = np.concatenate(([0], steep.astype(np.int8), [0]))
        starts = np.flatnonzero(np.diff(e) == 1)
        ends = np.flatnonzero(np.diff(e) == -1)
        d_head = d[-1]
        for a, b in zip(starts, ends):
            # intervals a .. b-1 -> nodes a (base) .. b (lip)
            excess = float(np.sum((kint[a:b] - bg[a:b]) * dc[a:b]))
            if excess < min_height:
                continue
            if d_head - d[b] < head_buffer:
                continue
            zones.append({
                "river": rid,
                "base": int(nodes[a]),
                "lip": int(nodes[b]),
                "nodes": nodes[a:b + 1],
                "excess_h": excess,
                "drop": float(zz[b] - zz[a]),
                "length": float(d[b] - d[a]),
                "ksn": float(np.sum(kint[a:b] * dc[a:b]) / (c[b] - c[a])),
                "ksn_bg": float(np.sum(bg[a:b] * dc[a:b]) / (c[b] - c[a])),
                "dist_head": float(d_head - d[b]),
            })
    return zones, ksn_node, bg_node
