"""Adaptive step doubling on the native BASS full-equation Q evolution.

The input state is preserved, including on failure. The return is the accepted
state and step counts. Tolerances apply to the dimensionless packed geometry
and log-distribution; angular/radial convergence must be checked separately.
"""
from copy import copy

import numpy as np

from bianchi.q import fast, modeb
from bianchi.q.coupled import QState


class _StepRates:
    """Sample the existing RateSchedule at absolute trial times."""
    def __init__(self, schedule, start):
        self.schedule = schedule
        self.start = start

    def sample(self, step, count):
        times = self.start + step*np.arange(count+1, dtype=float)
        values, anchor = self.schedule.sample_at(times)
        if not np.all(np.isfinite(values)) or np.any(values < 0):
            raise ValueError("nonfinite or negative collision rates")
        return values, anchor


def evolve(state, tau_span, initial_step, *, atol=1e-8, rtol=1e-6, nu=0.,
           kernel="thomson", schedule=None, max_trials=10000, max_step=None, v_b=None, backward_path_damping=False):
    """Advance a QState or ModeBState using native Strang/RK4 trials.

    tau is the project's e-fold time, and nu is dimensionless per e-fold.
    A RateSchedule keeps its absolute time origin and model-frame H normalization.
    Set backward_path_damping=True only for a backward path diagnostic that
    accumulates positive optical depth per |dtau|. The inverse dissipative
    initial-value problem requires a different collision evolution.
    """
    start, end = map(float, tau_span)
    if not all(np.isfinite(x) for x in (start,end,initial_step,atol,rtol,nu)):
        raise ValueError("time, step, tolerances and rate must be finite")
    if initial_step <= 0 or atol <= 0 or rtol < 0 or nu < 0 or max_trials < 1:
        raise ValueError("invalid step, tolerance, rate or trial budget")
    spectral = isinstance(state, modeb.ModeBState)
    if not spectral and not isinstance(state, QState):
        raise TypeError("native QState or ModeBState required")
    if schedule is not None and nu != 0:
        raise ValueError("supply a schedule or a constant collision rate")
    if end < start and (nu > 0. or schedule is not None) and not backward_path_damping:
        raise ValueError("backward collision evolution needs explicit backward_path_damping=True")
    if max_step is None:
        max_step = np.inf
    elif not np.isfinite(max_step) or max_step <= 0:
        raise ValueError("max_step must be positive and finite")
    if v_b is not None:
        v_b = np.asarray(v_b, dtype=float)
        if v_b.shape != (3,) or not np.all(np.isfinite(v_b)) or np.linalg.norm(v_b) >= 1:
            raise ValueError("electron velocity must be a finite subluminal three-vector")
    advance = modeb.evolve if spectral else fast.evolve
    kwargs = dict(nu=nu, kernel=kernel)
    current = copy(state)
    # Both native wrappers pack into a new buffer and replace fields on return.
    # Detach the initial vector too, including for a zero-duration span.
    if spectral:
        current.set_from(state.pack())
        if v_b is not None:
            current.v_b = np.asarray(v_b, dtype=float).copy()
    else:
        current = state.unpack(state.pack())
        kwargs["v_b"] = v_b
    t = start
    step = np.copysign(min(max_step,initial_step), end-start)
    accepted = rejected = 0
    while t != end:
        if accepted+rejected >= max_trials:
            raise RuntimeError(f"trial budget exhausted at tau={t}")
        if abs(step) > abs(end-t):
            step = end-t
        if t+step == t or step/2 == 0:
            raise FloatingPointError(f"time step underflow at tau={t}")
        rates = None if schedule is None else _StepRates(schedule, t)
        coarse, _ = advance(copy(current), step, 1, sched=rates, **kwargs)
        fine, _ = advance(copy(current), step/2, 2, sched=rates, **kwargs)
        a, b = coarse.pack(), fine.pack()
        scale = atol + rtol*np.maximum(np.abs(current.pack()), np.abs(b))
        err = np.max(np.abs(b-a)/scale)
        if np.isfinite(err) and err <= 1.:
            current = fine
            t = end if step == end-t else t+step
            accepted += 1
        else:
            rejected += 1
        factor = .25 if not np.isfinite(err) else np.clip(.85/max(err,1e-30)**(1/3),.25,2.)
        step = np.copysign(min(max_step, abs(step)*factor), step)
    return current, {"accepted":accepted, "rejected":rejected}
