"""Replay the native unpolarized Thomson collision operator and a skew basis drift."""
import argparse
import json
from pathlib import Path

import numpy as np

from bianchi.matter.collision import collision_term
from polyalgorithm import evolve

# State contains intensity, two equatorial dipole components, and axial quadrupole amplitude.
INITIAL = np.array([1.7, .8, -.4, -.2])
INTERVALS = [(1.0, .2, .7), (.75, 18., -.4), (.8, .05, 1.3)]


def operator(rate, omega):
    def rhs(t, y):
        moments = {(0, 0): y[0], (1, 0): y[1:3], (2, 0): y[3]}
        dipole = collision_term(moments, 1, 0, rate)
        return np.array([collision_term(moments, 0, 0, rate),
                         dipole[0] - omega * y[2], dipole[1] + omega * y[1],
                         collision_term(moments, 2, 0, rate)])
    return rhs


def reference(y, dt, nu, omega):
    angle = omega * dt
    rot = np.array([[np.cos(angle), -np.sin(angle)], [np.sin(angle), np.cos(angle)]])
    return np.r_[y[0], np.exp(-nu * dt) * (rot @ y[1:3]), y[3] * np.exp(-.9 * nu * dt)]


def measure(policy, rtol, samples=25):
    segments = evolve(INTERVALS, INITIAL, operator, policy, rtol, samples=samples)
    y0 = INITIAL.copy()
    max_error = budget = drift = 0.0
    nfev = njev = nlu = 0
    for (dt, nu, omega), (_, sol) in zip(INTERVALS, segments):
        exact = np.stack([reference(y0, t-sol.t[0], nu, omega) for t in sol.t], axis=1)
        max_error = max(max_error, np.linalg.norm(sol.y - exact, axis=0).max())
        drift = max(drift, np.max(np.abs(sol.y[0] - INITIAL[0])))
        # Between samples the linear reconstruction has an affine residual.
        # Its norm is bounded by its larger endpoint value by convexity.
        f = operator(nu, omega)
        for j, h in enumerate(np.diff(sol.t)):
            left, right = sol.y[:, j], sol.y[:, j+1]
            derivative = (right-left)/h
            budget += h * max(np.linalg.norm(derivative-f(sol.t[j],left)),
                              np.linalg.norm(derivative-f(sol.t[j+1],right)))
        y0 = reference(y0, dt, nu, omega)
        nfev += sol.nfev
        njev += sol.njev
        nlu += sol.nlu
    return dict(policy=policy, rtol=rtol, selected=[m for m,s in segments],
                max_sample_error=float(max_error), residual_envelope=float(budget),
                monopole_drift=float(drift), nfev=nfev, njev=njev, nlu=nlu)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    path = parser.parse_args().output
    rows = [measure(method, tol) for tol in (1e-5, 1e-7, 1e-9)
            for method in ("DOP853", "Radau", "auto")]
    for row in rows:
        assert row["max_sample_error"] < row["residual_envelope"]
        assert row["max_sample_error"] < 15 * row["rtol"]
        assert row["monopole_drift"] < 1e-13
        if row["policy"] == "auto":
            assert row["selected"] == ["DOP853","Radau","DOP853"]
    path.write_text(json.dumps({"clock":"dimensionless test clock",
        "physical_scope":"finite electron-rest-frame unpolarized Thomson block with prescribed skew dipole drift",
        "rows":rows},indent=2)+"\n")
