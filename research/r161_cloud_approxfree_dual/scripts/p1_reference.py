"""Independent reference model for R161 P1 and the T6 integrator comparison.

Axisymmetric, flat Bianchi I with Sigma = diag(s, s, -2s), photons only, cold
electrons at rest in the frame, Thomson rate nu(eta) = nu0 exp(-eta) per e-fold.
Intensity and Stokes Q (meridian basis) are expanded as
f(mu) = sum_l (2l+1) c_l P_l(mu); they share the transport
d f/d eta = -3 s mu (1 - mu^2) d f/d mu + 8 s P_2(mu) f.
Thomson scattering in the Ma-Bertschinger form, translated to real
coefficients: Pi = -I_2 + Q_0 - Q_2,
  dI_l += -nu (I_l - delta_l0 I_0 + delta_l2 Pi/10),
  dQ_l += -nu (Q_l - delta_l0 Pi/2 + delta_l2 Pi/10).
The shear obeys s' = -(2 - q) s - Omega I_2/I_0 with Omega = 1 - s^2 and
q = 1 + s^2 (Gauss constraint, radiation only). Nothing here imports BASS.

Usage: python3 p1_reference.py reference   (P1 part 2, stiff reference solver)
       python3 p1_reference.py schemes     (T6, fixed-step integrator classes)
"""
import json
import sys
from pathlib import Path

import numpy as np
from numpy.polynomial import legendre as leg
from scipy.integrate import solve_ivp
from scipy.linalg import expm

LMAX = 16


def operators(lmax=LMAX, nq=128):
    x, w = leg.leggauss(nq)
    eye = np.eye(lmax + 1)
    p = np.array([leg.legval(x, eye[l]) for l in range(lmax + 1)])
    dp = np.array([leg.legval(x, leg.legder(eye[l])) for l in range(lmax + 1)])
    norm = (2 * np.arange(lmax + 1) + 1)[None, :]
    drift = 0.5 * np.einsum('lq,q,mq->lm', p, w * x * (1 - x**2), dp) * norm
    p2 = 0.5 * (3 * x**2 - 1)
    mult = 0.5 * np.einsum('lq,q,mq->lm', p, w * p2, p) * norm
    return drift, mult


DRIFT, MULT = operators()
N = LMAX + 1


def collision_matrix(model):
    """Generator per unit nu acting on (I_0..I_L, Q_0..Q_L)."""
    c = -np.eye(2 * N)
    if model == "isotropic":
        c[0, 0] = 0.0
        return c
    # Pi as a row vector over the state
    pi = np.zeros(2 * N)
    pi[2] = -1.0
    if model == "polarized":
        pi[N + 0] = 1.0
        pi[N + 2] = -1.0
    c[0, 0] = 0.0                      # I_0 conserved
    c[2, :] -= pi / 10.0               # -nu * (+Pi/10)
    if model == "polarized":
        c[N + 0, :] += pi / 2.0
        c[N + 2, :] -= pi / 10.0
    return c


def nu_of(eta, nu0):
    return nu0 * np.exp(-eta)


def transport(eta, y):
    """Explicit part: geometry and radiation transport (no collisions).
    State y = (s, int s^2, int Omega/nu, I[0:N], Q[0:N])."""
    s = y[0]
    i_c = y[3:3 + N]
    q_c = y[3 + N:3 + 2 * N]
    om = 1.0 - s * s
    q = 1.0 + s * s
    gen = -3.0 * s * DRIFT + 8.0 * s * MULT
    dy = np.empty_like(y)
    dy[0] = -(2.0 - q) * s - om * i_c[2] / i_c[0]
    dy[1] = s * s
    dy[2] = 0.0                       # filled by caller (needs nu)
    dy[3:3 + N] = gen @ i_c
    dy[3 + N:] = gen @ q_c
    return dy


def full_rhs(model, nu0):
    cm = collision_matrix(model)

    def f(eta, y):
        nu = nu_of(eta, nu0)
        dy = transport(eta, y)
        dy[2] = (1.0 - y[0] ** 2) / nu
        dy[3:] += nu * (cm @ y[3:])
        return dy
    return f


def initial(s0):
    y = np.zeros(3 + 2 * N)
    y[0] = s0
    y[3] = 1.0
    return y


F2 = {"polarized": 0.75, "unpolarized": 0.9, "isotropic": 1.0}


def diagnostics(y, s0, eta, model):
    v = np.log(y[0]) + eta - np.log(s0) - y[1]
    v_ce = -(8.0 / (5.0 * F2[model])) * y[2]
    return v, v_ce


def reference(model, nu0, s0, eta_end):
    sol = solve_ivp(full_rhs(model, nu0), (0.0, eta_end), initial(s0),
                    method="Radau", rtol=1e-11, atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    y = sol.y[:, -1]
    v, v_ce = diagnostics(y, s0, eta_end, model)
    return dict(model=model, nu0=nu0, s0=s0, eta_end=eta_end, f2=F2[model],
                V=v, V_CE=v_ce, ratio=v / v_ce, nfev=int(sol.nfev))


# ---------- fixed-step integrator classes for T6 ----------

def strang_step(y, eta, h, cm, nu0):
    """Exact collision half steps around an RK4 transport step."""
    def collide(y, a, b):
        tau = nu0 * (np.exp(-a) - np.exp(-b))     # int_a^b nu
        z = y.copy()
        z[3:] = expm(tau * cm) @ y[3:]
        return z

    def tr(eta, y):
        d = transport(eta, y)
        d[2] = (1.0 - y[0] ** 2) / nu_of(eta, nu0)
        return d
    y = collide(y, eta, eta + h / 2)
    k1 = tr(eta, y)
    k2 = tr(eta + h / 2, y + h / 2 * k1)
    k3 = tr(eta + h / 2, y + h / 2 * k2)
    k4 = tr(eta + h, y + h * k3)
    y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return collide(y, eta + h / 2, eta + h)


def tableau(name):
    if name == "ars222":
        g = 1.0 - np.sqrt(2.0) / 2.0
        d = 1.0 - 1.0 / (2.0 * g)
        ai = np.array([[0, 0, 0], [0, g, 0], [0, 1 - g, g]])
        ae = np.array([[0, 0, 0], [g, 0, 0], [d, 1 - d, 0]])
        return ae, ai, ae[-1], ai[-1]
    if name == "ars443":
        ai = np.array([[0, 0, 0, 0, 0],
                       [0, 1 / 2, 0, 0, 0],
                       [0, 1 / 6, 1 / 2, 0, 0],
                       [0, -1 / 2, 1 / 2, 1 / 2, 0],
                       [0, 3 / 2, -3 / 2, 1 / 2, 1 / 2]])
        ae = np.array([[0, 0, 0, 0, 0],
                       [1 / 2, 0, 0, 0, 0],
                       [11 / 18, 1 / 18, 0, 0, 0],
                       [5 / 6, -5 / 6, 1 / 2, 0, 0],
                       [1 / 4, 7 / 4, 3 / 4, -7 / 4, 0]])
        return ae, ai, ae[-1], ai[-1]
    if name == "ark324":
        g = 1767732205903 / 4055673282236
        ae = np.zeros((4, 4))
        ae[1, 0] = 1767732205903 / 2027836641118
        ae[2, :2] = [5535828885825 / 10492691773637, 788022342437 / 10882634858940]
        ae[3, :3] = [6485989280629 / 16251701735622, -4246266847089 / 9704473918619,
                     10755448449292 / 10357097424841]
        ai = np.zeros((4, 4))
        ai[1, :2] = [g, g]
        ai[2, :3] = [2746238789719 / 10658868560708, -640167445237 / 6845629431997, g]
        b = np.array([1471266399579 / 7840856788654, -4482444167858 / 7529755066697,
                      11266239266428 / 11593286722821, g])
        ai[3, :] = b
        return ae, ai, b, b
    raise ValueError(name)


def imex_step(y, eta, h, cm, nu0, tab):
    ae, ai, be, bi = tab
    s = len(be)
    ce = ae.sum(axis=1)
    ci = ai.sum(axis=1)
    fe, fi = [], []
    for i in range(s):
        rhs = y.copy()
        for j in range(i):
            rhs += h * (ae[i, j] * fe[j] + ai[i, j] * fi[j])
        nu = nu_of(eta + ci[i] * h, nu0)
        yi = rhs.copy()
        if ai[i, i] != 0.0:
            m = np.eye(2 * N) - h * ai[i, i] * nu * cm
            yi[3:] = np.linalg.solve(m, rhs[3:])
        d = transport(eta + ce[i] * h, yi)
        d[2] = (1.0 - yi[0] ** 2) / nu_of(eta + ce[i] * h, nu0)
        fe.append(d)
        g = np.zeros_like(y)
        g[3:] = nu * (cm @ yi[3:])
        fi.append(g)
    out = y.copy()
    for j in range(s):
        out += h * (be[j] * fe[j] + bi[j] * fi[j])
    return out


def fixed(scheme, model, nu0, s0, eta_end, h):
    cm = collision_matrix(model)
    n = int(round(eta_end / h))
    h = eta_end / n
    y = initial(s0)
    eta = 0.0
    tab = None if scheme == "strang" else tableau(scheme)
    for _ in range(n):
        if scheme == "strang":
            y = strang_step(y, eta, h, cm, nu0)
        else:
            y = imex_step(y, eta, h, cm, nu0, tab)
        eta += h
    return y


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "reference"
    out = Path(__file__).resolve().parent.parent / "RESULTS"
    out.mkdir(exist_ok=True)
    rows = []
    if mode == "reference":
        for model in ("polarized", "unpolarized", "isotropic"):
            for nu0 in (1e2, 1e3, 1e4, 1e5):
                r = reference(model, nu0, 0.02, 3.0)
                rows.append(r)
                print(f"{model:11s} nu0={nu0:8.0e} V={r['V']:+.6e} "
                      f"V_CE={r['V_CE']:+.6e} ratio={r['ratio']:.6f} nfev={r['nfev']}")
        (out / "p1_reference.json").write_text(json.dumps(rows, indent=1))
    elif mode == "schemes":
        model, s0, eta_end = "polarized", 0.02, 3.0
        for nu0 in (1e2, 1e3, 1e4):
            ref = reference(model, nu0, s0, eta_end)
            for scheme in ("strang", "ark324", "ars222", "ars443"):
                for h in (0.1, 0.05, 0.025, 0.0125):
                    y = fixed(scheme, model, nu0, s0, eta_end, h)
                    v, _ = diagnostics(y, s0, eta_end, model)
                    err = v - ref["V"]
                    row = dict(scheme=scheme, nu0=nu0, h=h, V=v, V_ref=ref["V"],
                               err=err, rel=err / abs(ref["V"]))
                    rows.append(row)
                    print(f"nu0={nu0:6.0e} {scheme:7s} h={h:7.4f} V={v:+.6e} "
                          f"ref={ref['V']:+.6e} rel_err={row['rel']:+.3e}")
        (out / "t6_schemes.json").write_text(json.dumps(rows, indent=1))
    else:
        raise SystemExit("mode must be reference or schemes")


if __name__ == "__main__":
    main()
