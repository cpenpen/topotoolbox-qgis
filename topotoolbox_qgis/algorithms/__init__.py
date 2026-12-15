# -*- coding: utf-8 -*-
"""All algorithms of the TopoToolbox provider."""


def all_algorithms():
    from . import (grid_algs, flow_algs, stream_algs, profile_algs,
                   pps_algs, graphflood_algs, swath_algs, data_algs,
                   visual_algs, karst_algs)
    algs = []
    for module in (grid_algs, flow_algs, stream_algs, profile_algs,
                   pps_algs, graphflood_algs, swath_algs, data_algs,
                   visual_algs, karst_algs):
        algs.extend(module.ALGORITHMS)
    return algs
