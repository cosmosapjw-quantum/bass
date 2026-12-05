"""Opt-in full-RHS temporal routing for the finite collision experiment."""
from math import isfinite

import numpy as np
from scipy.integrate import solve_ivp


def route(previous, optical_depth):
    """Declared stiffness proxy for a constant-rate interval of this experiment."""
    if previous not in ("DOP853", "Radau"):
        raise ValueError("unknown method")
    if not isfinite(optical_depth) or optical_depth < 0:
        raise ValueError("optical depth must be finite and nonnegative")
    if optical_depth >= 8.0:
        return "Radau"
    if optical_depth <= 3.0:
        return "DOP853"
    return previous


def evolve(intervals, y0, operator, policy, rtol, samples=25):
    """Restart at specified physical discontinuities, retaining all components."""
    if policy not in ("auto", "DOP853", "Radau") or not isfinite(rtol) or rtol <= 0:
        raise ValueError("invalid route or tolerance")
    if not isinstance(samples, int) or samples < 2:
        raise ValueError("at least two samples per interval required")
    state = np.array(y0, dtype=float, copy=True)
    previous = "DOP853"
    rows = []
    t = 0.0
    for width, rate, omega in intervals:
        if not (isfinite(width) and width > 0 and isfinite(omega)):
            raise ValueError("invalid interval or rotation")
        selected = route(previous, width * rate)
        method = selected if policy == "auto" else policy
        rhs = operator(rate, omega)
        grid = np.linspace(t, t + width, samples)
        solution = solve_ivp(rhs, (t, t + width), state, method=method,
                             rtol=rtol, atol=rtol * 1e-3, t_eval=grid)
        if not solution.success or not np.isfinite(solution.y).all():
            raise ArithmeticError(solution.message)
        rows.append((method, solution))
        state = solution.y[:, -1]
        previous = method
        t += width
    return rows
