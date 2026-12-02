"""Finite-shear Bianchi I massless tracer test of the BASS PSTF and native Q solvers.

Run from the repository root with its Python dependencies and RF01 native wheel:
PYTHONPATH=. python research/bass_spin_c2f_20261202/dual/paired_transport.py
All variables use e-fold time; nu = c sigma_T n_e / H, and shear = sigma/H.
Observables are a^4 rho/rho_initial and a^4 pi_zz/rho_initial.
"""
import hashlib
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.special import roots_legendre

from bianchi.matter import coupled_class_a, pstf_coeff
from bianchi.matter.hierarchy_coeff import hierarchy_rhs_coeff
from bianchi.q import sphere
from bianchi.q.comoving import ComovingState

ZERO3 = np.zeros(3)
SHEAR = pstf_coeff.to_ccoef(np.diag([1., 1., -2.]), 2)


@lru_cache(None)
def shear_matrix(lmax):
    """Restrict the original massless coefficient RHS to the even m=0 invariant subspace."""
    orders = range(0, lmax + 1, 2)
    matrix = np.empty((len(orders), len(orders)))
    for j, source_l in enumerate(orders):
        moments = {(l, 0): np.zeros(2*l + 1) for l in orders}
        moments[(source_l, 0)][source_l] = 1
        aliases = coupled_class_a._AliasJ(moments, lmax)
        for i, l in enumerate(orders):
            # Factoring out a^-4 removes the isotropic H term for all massless moments.
            v = hierarchy_rhs_coeff(aliases, 0., SHEAR, l, 0)
            matrix[i, j] = v[l]
            if np.max(np.abs(np.delete(v, l)), initial=0.) > 1e-14:
                raise ArithmeticError("azimuthal subspace leakage")
    return matrix


def hierarchy(s, nu, lmax, tol=1e-10):
    orders = np.arange(0, lmax+1, 2)
    gain = np.where(orders == 0, 1., np.where(orders == 2, .1, 0.))
    generator = s*shear_matrix(lmax) + np.diag(nu*(gain-1))
    initial = np.zeros(len(orders))
    initial[0] = 1.
    sol = solve_ivp(lambda t,y: generator @ y, (0,1), initial, method="Radau",
                    jac=generator, rtol=tol, atol=tol/100)
    if not sol.success:
        raise RuntimeError(sol.message)
    y = sol.y[:, -1]
    pi2 = np.zeros(5)
    pi2[2] = y[1]
    obs = [float(y[0]), float(pstf_coeff.from_ccoef(pi2, 2)[2,2])]
    diff = float(np.max(np.abs(y-expm(generator)@initial)))
    return {"obs":obs, "nstep":len(sol.t)-1, "nlu":sol.nlu, "expm_defect":diff}


def q_step(old, shear5, nu, h):
    # Native frame.step() returns a fresh frame and collide() replaces its log array.
    # Rejected candidates consequently have no effect on old.
    trial = ComovingState(old.sph, lG=old.lG.copy(), fr=old.fr)
    if nu:
        trial.collide(nu*h/2)
    trial.free_stream(shear5, ZERO3, shear5, ZERO3, h)
    if nu:
        trial.collide(nu*h/2)
    return trial


def qsolve(s, nu, ntheta, tol):
    """Transactional step doubling. Compare log intensity at fixed q labels and the frame."""
    st = ComovingState(sphere.sphere(ntheta, 8))
    shear5 = np.array([-s/2, np.sqrt(3.)*s/2, 0., 0., 0.])
    t, h, accepted, rejected = 0., .25, 0, 0
    while t < 1:
        h = min(h, 1-t)
        if h < 1e-12 or accepted+rejected > 100000:
            raise RuntimeError("step exhaustion")
        coarse = q_step(st, shear5, nu, h)
        fine = q_step(q_step(st, shear5, nu, h/2), shear5, nu, h/2)
        logdef = np.max(np.abs(fine.lG-coarse.lG))
        framedef = np.max(np.abs(np.array(fine.fr.matrix())-coarse.fr.matrix()))
        defect = max(logdef, framedef)
        if not np.isfinite(defect):
            raise FloatingPointError("invalid step")
        if defect <= tol:
            st = fine
            t += h
            accepted += 1
        else:
            rejected += 1
        h *= np.clip(.85*(tol/max(defect, 1e-30))**(1/3), .25, 2.)
    logrho, _, pi = st.moments()
    rho = float(np.exp(logrho + 4)/(4*np.pi))
    return {"obs":[rho, float(rho*pi[2,2])], "accepted":accepted, "rejected":rejected}


def analytic(s):
    # Fixed observer tetrad quadrature, independent of the comoving-grid Jacobian.
    mu, weights = roots_legendre(160)
    g = (np.exp(2*s)*(1-mu**2) + np.exp(-4*s)*mu**2)**(-.5)
    return [float(np.dot(weights/2, g**4)), float(np.dot(weights/2, (mu**2-1/3)*g**4))]


def study():
    data = {"finite":[], "tangent":[], "grid":[], "tolerance":[]}
    for s, nu in [(0., 20.), (.08, 0.), (.25, 0.), (.25, 2.), (.25, 20.)]:
        q = qsolve(s, nu, 24, 2e-7)
        hs = {str(l):hierarchy(s, nu, l) for l in [2,4,6,8,10]}
        data["finite"].append(dict(s=s, nu=nu, Q=q, PSTF=hs, exact=analytic(s) if nu == 0 or s == 0 else None))
    for nu in [0.,2.,20.]:
        for amplitude in [.04,.02,.01]:
            plus = hierarchy(amplitude, nu, 8)["obs"][1]
            minus = hierarchy(-amplitude, nu, 8)["obs"][1]
            qplus = qsolve(amplitude, nu, 16, 2e-7)["obs"][1]
            qminus = qsolve(-amplitude, nu, 16, 2e-7)["obs"][1]
            exact = 16/15*(-np.expm1(-.9*nu)/(.9*nu) if nu else 1.)
            data["tangent"].append(dict(nu=nu, s=amplitude, exact=exact, PSTF=(plus-minus)/(2*amplitude), Q=(qplus-qminus)/(2*amplitude)))
    for n in [8,16,32]:
        data["grid"].append(dict(ntheta=n, **qsolve(.25, 2., n, 2e-7)))
    for tol in [2e-5,2e-6,2e-7,2e-8]:
        data["tolerance"].append(dict(tol=tol, **qsolve(.25, 2., 24, tol)))
    ref = data["finite"][3]["PSTF"]["10"]["obs"]
    data["tolerance_gap_to_L10"] = [float(np.max(np.abs(np.subtract(r["obs"],ref)))) for r in data["tolerance"]]
    data["software"] = {"numpy":np.__version__, "scipy":scipy.__version__}
    import bianchi_rustcore
    so = next(Path(bianchi_rustcore.__file__).parent.glob("*.so"))
    data["software"]["Q_native_sha256"] = hashlib.sha256(so.read_bytes()).hexdigest()
    return data


if __name__ == "__main__":
    print(json.dumps(study(), indent=2, allow_nan=False))
