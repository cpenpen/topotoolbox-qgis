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
