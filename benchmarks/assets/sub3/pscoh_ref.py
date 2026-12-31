"""Translate completed SI results to the external PSCOH audit's columns and arrays."""

import numpy as np


def export_reference(run, result, *, case, step, face, front, snapshots, mesh, nodes):
    """Export the original node order, full accepted clock and sampled interface."""
    X, cells = mesh
    motion = step.state
    bulk = step.residual.internal
    stations = face.stations
    histories = result.histories
    t = histories["strain"].abscissa
    n = len(t) - 1
    if n < 1 or t[0] != 0 or not np.array_equal(t[1:], result.metadata["accepted_times"]):
        raise ValueError(f"{case}: PSCOH requires the initial and every accepted station.")

    def column(name, unit):
        h = histories[name]
        if (h.unit != unit or h.abscissa_name != "time" or h.abscissa_unit != "s"
                or not np.array_equal(h.abscissa, t) or h.values.shape != t.shape):
            raise ValueError(f"{case}: expected scalar {name} [{unit}] on the same clock [s].")
        return h.values

    strain, traction = column("strain", "1"), column("traction", "Pa")
    connected, farthest = column("connected", "m"), column("farthest", "m")
    travel = column("travel", "m")
    steps = np.arange(n + 1)

    # Interface midpoints include the notch; onset records only bonded segments.
    stride = step.save_every
    if not snapshots or type(stride) is not int or stride < 1:
        raise ValueError(f"{case}: require interface samples and a positive frame stride.")
    indices, vn, stress = zip(*snapshots)
    expected = np.r_[np.arange(stride, n, stride), n]
    if np.asarray(indices).dtype.kind not in "iu" or not np.array_equal(indices, expected):
        raise ValueError(f"{case}: expected periodic interface samples and one terminal sample.")
    x = np.asarray(stations)
    interface = {
        "step": np.asarray(indices), "x": (x[:-1] + x[1:]) / 2,
        "VN": np.stack(vn), "traction": np.stack(stress) * 1.e-6,
    }
    shape = (len(indices), len(x) - 1)
    if interface["VN"].shape != shape or interface["traction"].shape != shape:
        raise ValueError(f"{case}: expected one opening and traction per interface segment.")

    # PSCOH's E22 stores (F22² - 1)/2, not the full Green strain component.
    F = bulk.deformation_gradient(nodes.dof_values(motion.u))
    terminal = {
        "X": X, "cells": cells, "U": nodes.values(motion.u),
        "V": nodes.values(motion.v), "A": nodes.values(motion.a),
        "S": bulk.state[:, :3] * 1.e-6, "E22": (F[:, 1, 1]**2 - 1) / 2,
        "F21": F[:, 1, 0], "F12": F[:, 0, 1],
    }
    archives = {"interface": interface, "terminal": terminal}
    for name, data in archives.items():
        if not all(np.isfinite(a).all() for a in data.values()):
            raise ValueError(f"{case}: non-finite {name} data.")

    # Both historical PSCOH thresholds are identical; neither means connectivity.
    result.add_table("history_csv", run.artifact("history.csv"),
                     np.column_stack((steps, t, strain, traction * 1.e-6, farthest, farthest, travel)),
                     columns="step,time_s,PLG,TRAC_MPa,CRA_m,CRA1_m,top_m", required=True)
    result.add_table("connected_csv", run.artifact("connected.csv"),
                     np.column_stack((steps, t, connected, farthest)),
                     columns="step,time_s,connected_m,farthest_m", required=True)
    result.add_table("onset_csv", run.artifact("onset.csv"),
                     np.column_stack((front.stations[:-1], front.stations[1:], front.first_step)),
                     columns="left_m,right_m,first_step_or_minus_one", required=True)
    for name, data in archives.items():
        path = run.artifact(name + ".npz")
        np.savez_compressed(path, **data)
        result.add_artifact(name + "_npz", path, required=True)
