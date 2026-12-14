# -*- coding: utf-8 -*-
"""GraphFlood: steady-state shallow water flow (GFObject)."""

import numpy as np

from qgis.core import QgsProcessingException

from .base import TopoToolboxAlgorithm
from ..io_utils import ttb

MMH_TO_MS = 1e-3 / 3600.0

BCS_HELP = ("<p>Boundary codes (BCs): 0 = NoData (inactive), 1 = normal "
            "cell, 3 = open boundary (water can leave), 4/5 = outlet only, "
            "8 = gives but does not receive. Without a BC raster cells on "
            "the DEM edges and next to NoData are open boundaries (3), "
            "NoData cells are 0 and all others are 1.</p>")


def default_graphflood_bcs(z):
    """Edges and cells next to NoData are open boundaries, NoData is 0."""
    nan = np.isnan(z)
    bcs = np.ones(z.shape, dtype=np.uint8)
    pad = np.pad(nan, 1, constant_values=True)
    near = np.zeros_like(nan)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            if dr == 0 and dc == 0:
                continue
            near |= pad[1 + dr:1 + dr + z.shape[0], 1 + dc:1 + dc + z.shape[1]]
    bcs[near] = 3
    bcs[nan] = 0
    return bcs


class _GraphFloodBase(TopoToolboxAlgorithm):
    GROUP_ID = "graphflood"

    def add_common(self):
        self.add_dem()
        self.add_number("P", "Precipitation rate (mm/h)", 10.0, 0.0)
        self.add_raster("P_RASTER", "Precipitation rate raster (mm/h, "
                        "overrides the value)", optional=True)
        self.add_raster("BCS_RASTER", "Boundary condition codes raster "
                        "(optional)", optional=True, advanced=True)
        self.add_bool("D8", "Use D8 topology (diagonals)", True,
                      advanced=True)

    def common_inputs(self, parameters, context, feedback, grid, crs):
        p = self.aux("P_RASTER", parameters, context, feedback, grid, crs)
        if p is None:
            p = float(self.parameterAsDouble(parameters, "P", context)) * \
                MMH_TO_MS
        else:
            p = np.nan_to_num(p, nan=0.0).astype(np.float64) * MMH_TO_MS
        bcs = self.aux("BCS_RASTER", parameters, context, feedback, grid, crs)
        nan = np.isnan(grid.z)
        if bcs is None:
            bcs = default_graphflood_bcs(np.asarray(grid.z))
        else:
            bcs = np.nan_to_num(bcs, nan=0.0).astype(np.uint8)
            bcs[nan] = 0
        work = grid.duplicate_with_new_data(np.asarray(grid.z))
        if nan.any():
            work.z = np.where(nan, np.nanmax(grid.z), grid.z).astype(
                np.float32)
        return work, p, bcs


class GraphFlood(_GraphFloodBase):
    NAME = "graphflood"
    DISPLAY = "GraphFlood (flow depth and hydraulics)"
    TAGS = ("graphflood,flood,water depth,hydrodynamics,inundation,shear "
            "stress,discharge,velocity")
    HELP = (
        "<p>Computes the steady-state water depth and hydraulic fields with "
        "GraphFlood (Gailleton et al. 2024, <code>GFObject</code>).</p>"
        "<ul><li><b>static graph</b>: precipitation driven "
        "(<code>run_n_iterations</code>, multiple or single flow "
        "direction),</li><li><b>dynamic graph</b>: driven by input discharge "
        "(<code>run_n_iterations_dynamic_graph</code>). The input discharge "
        "raster (m³/s) can be given or derived from a drainage area threshold"
        " (<code>compute_input_qvol_from_area_threshold</code>).</li></ul>"
        "<p>The iterations are run in chunks so that the progress bar moves "
        "and the computation can be canceled. More iterations converge "
        "closer to steady state: check the convergence map (Qout/Qin, "
        "1 = converged).</p><p>Outputs: water depth hw (m), discharge in "
        "Qin / out Qout (m³/s), unit discharge q (m²/s), velocity u (m/s), "
        "hydraulic (water surface) slope Sw, bed shear stress tau (Pa) and "
        "convergence.</p>" + BCS_HELP)

    def initAlgorithm(self, config=None):
        self.add_common()
        self.add_enum("MODE", "Graph mode", [
            "static graph (precipitation driven)",
            "dynamic graph (input discharge driven)"], 0)
        self.add_number("MANNING", "Manning friction coefficient", 0.033,
                        0.0)
        self.add_raster("MANNING_RASTER", "Manning coefficient raster "
                        "(overrides the value)", optional=True)
        self.add_raster("HW_RASTER", "Initial water depth raster (m)",
                        optional=True, advanced=True)
        self.add_number("N_ITERATIONS", "Number of iterations", 1000, 1,
                        integer=True)
        self.add_number("DT", "Time step dt (s)", 1e-3, 0.0)
        self.add_bool("SFD", "Single flow direction (static graph only)",
                      False, advanced=True)
        self.add_raster("QVOL_RASTER", "Input discharge raster (m³/s, "
                        "dynamic graph)", optional=True)
        self.add_number("AREA_THRESHOLD", "Drainage area threshold for "
                        "input discharge (m², dynamic graph without input "
                        "raster)", 1e6, 0.0)
        self.add_number("STEP", "Minimum elevation step for priority "
                        "flooding (m)", 1e-3, 0.0, advanced=True)
        self.add_number("GRAVITY", "Gravity (m/s²)", 9.81, 0.0,
                        advanced=True)
        self.add_number("DENSITY", "Water density (kg/m³)", 1000.0, 0.0,
                        advanced=True)
        self.add_raster_out("HW", "Water depth hw (m)")
        self.add_raster_out("QI", "Discharge in Qin (m³/s)", optional=True,
                            default_on=False)
        self.add_raster_out("QO", "Discharge out Qout (m³/s)", optional=True,
                            default_on=False)
        self.add_raster_out("Q", "Unit discharge q (m²/s)", optional=True,
                            default_on=False)
        self.add_raster_out("U", "Flow velocity u (m/s)", optional=True,
                            default_on=False)
        self.add_raster_out("SW", "Hydraulic slope Sw", optional=True,
                            default_on=False)
        self.add_raster_out("TAU", "Bed shear stress tau (Pa)",
                            optional=True, default_on=False)
        self.add_raster_out("CONVERGENCE", "Convergence Qout/Qin",
                            optional=True, default_on=False)
        self.add_raster_out("QVOL_USED", "Input discharge used (m³/s, "
                            "dynamic graph)", optional=True,
                            default_on=False)

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        grid, crs = self.dem(parameters, context, feedback)
        if crs.isValid() and crs.isGeographic():
            raise QgsProcessingException(
                "GraphFlood needs a DEM in a projected CRS (metres).")
        work, p, bcs = self.common_inputs(parameters, context, feedback,
                                          grid, crs)
        nan = np.isnan(grid.z)
        manning = self.aux("MANNING_RASTER", parameters, context, feedback,
                           grid, crs)
        if manning is None:
            manning = float(self.parameterAsDouble(parameters, "MANNING",
                                                   context))
        else:
            manning = np.where(np.isfinite(manning), manning,
                               np.nanmean(manning)).astype(np.float64)
        dynamic = self.parameterAsEnum(parameters, "MODE", context) == 1
        d8 = self.parameterAsBool(parameters, "D8", context)
        dt = self.parameterAsDouble(parameters, "DT", context)
        n_it = self.parameterAsInt(parameters, "N_ITERATIONS", context)
        sfd = self.parameterAsBool(parameters, "SFD", context)

        gf = tt.GFObject(work, bcs=bcs, p=p, manning=manning)
        hw0 = self.aux("HW_RASTER", parameters, context, feedback, grid, crs)
        if hw0 is not None:
            gf.hw = np.nan_to_num(hw0, nan=0.0).astype(np.float64)

        qvol = None
        if dynamic:
            qvol = self.aux("QVOL_RASTER", parameters, context, feedback,
                            grid, crs)
            if qvol is None:
                thr = self.parameterAsDouble(parameters, "AREA_THRESHOLD",
                                             context)
                self.check(feedback, 5, "Computing input discharge from the "
                           "area threshold...")
                q = gf.compute_input_qvol_from_area_threshold(
                    thr, d8=d8,
                    step=self.parameterAsDouble(parameters, "STEP", context))
                qvol = np.asarray(q.z, dtype=np.float64)
            else:
                qvol = np.nan_to_num(qvol, nan=0.0).astype(np.float64)
            if not np.any(qvol > 0):
                raise QgsProcessingException(
                    "The input discharge is zero everywhere (lower the area "
                    "threshold).")

        chunks = min(n_it, 50)
        done = 0
        for c in range(chunks):
            todo = n_it * (c + 1) // chunks - done
            if todo <= 0:
                continue
            self.check(feedback, 10 + 80.0 * done / n_it)
            if dynamic:
                gf.run_n_iterations_dynamic_graph(qvol, dt=dt, d8=d8,
                                                  n_iterations=todo)
            else:
                gf.run_n_iterations(dt=dt, sfd=sfd, d8=d8,
                                    n_iterations=todo)
            done += todo
        feedback.pushInfo("{} iterations done.".format(done))
        self.check(feedback, 92, "Writing outputs...")

        def masked(a):
            a = np.asarray(a, dtype=np.float32).copy()
            a[nan] = np.nan
            return a

        results = {}
        self.write(results, parameters, context, "HW", masked(gf.hw.z), grid,
                   crs)
        for name, attr in (("QI", "qvol_i"), ("QO", "qvol_o"), ("Q", "q"),
                           ("U", "u"), ("SW", "sw")):
            if self.out_path(parameters, name, context):
                self.write(results, parameters, context, name,
                           masked(getattr(gf, attr).z), grid, crs)
        if self.out_path(parameters, "TAU", context):
            tau = gf.compute_tau(
                gravity=self.parameterAsDouble(parameters, "GRAVITY",
                                               context),
                flow_density=self.parameterAsDouble(parameters, "DENSITY",
                                                    context))
            self.write(results, parameters, context, "TAU", masked(tau.z),
                       grid, crs)
        if self.out_path(parameters, "CONVERGENCE", context):
            cmap, _ = gf.get_convergence_metrics()
            self.write(results, parameters, context, "CONVERGENCE",
                       masked(cmap.z), grid, crs)
        if dynamic and self.out_path(parameters, "QVOL_USED", context):
            self.write(results, parameters, context, "QVOL_USED",
                       masked(qvol), grid, crs)
        return results


class InputDischarge(_GraphFloodBase):
    NAME = "graphflood_qvol"
    DISPLAY = "GraphFlood input discharge from area threshold"
    TAGS = "graphflood,discharge,entry points,qvol"
    HELP = ("<p>Computes the input discharge (m³/s) entering the domain at "
            "the cells where the drainage area first exceeds a threshold "
            "(<code>compute_input_qvol_from_area_threshold</code>). Use it as"
            " input of the dynamic graph mode of GraphFlood.</p>" + BCS_HELP)

    def initAlgorithm(self, config=None):
        self.add_common()
        self.add_number("AREA_THRESHOLD", "Drainage area threshold (m²)",
                        1e6, 0.0)
        self.add_raster("HW_RASTER", "Water depth raster (m)",
                        optional=True, advanced=True)
        self.add_number("STEP", "Minimum elevation step for priority "
                        "flooding (m)", 1e-3, 0.0, advanced=True)
        self.add_raster_out("OUTPUT", "Input discharge (m³/s)")

    def _execute(self, parameters, context, feedback):
        tt = ttb()
        grid, crs = self.dem(parameters, context, feedback)
        work, p, bcs = self.common_inputs(parameters, context, feedback,
                                          grid, crs)
        hw = self.aux("HW_RASTER", parameters, context, feedback, grid, crs)
        if hw is not None:
            hw = np.nan_to_num(hw, nan=0.0).astype(np.float64)
        self.check(feedback, 30, "Computing input discharge...")
        q = tt.compute_input_qvol_from_area_threshold(
            work, self.parameterAsDouble(parameters, "AREA_THRESHOLD",
                                         context),
            hw=hw, bcs=bcs, p=p,
            d8=self.parameterAsBool(parameters, "D8", context),
            step=self.parameterAsDouble(parameters, "STEP", context))
        z = np.asarray(q.z, dtype=np.float32)
        z[np.isnan(grid.z)] = np.nan
        results = {}
        self.write(results, parameters, context, "OUTPUT", z, grid, crs)
        return results


ALGORITHMS = [GraphFlood, InputDischarge]
