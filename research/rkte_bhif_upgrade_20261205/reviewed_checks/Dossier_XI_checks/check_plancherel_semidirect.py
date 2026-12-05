"""H6. Plancherel sum rule for every semidirect Bianchi family (I-VII), class A and class B,
in the p-picture of Volume VIII (Proposition viii:prop:ppic) and in the orbit form.

Claim (Volume XI, Proposition 7.1). For R^2 x_M R with orthonormal ideal frame and unit
generator, c_M = tr M/2 = |a| and H_q = -d_t^2 + c_M^2 + |exp(t M^T) q|^2,

  P(-Delta)(e, e) = int d^2q/(2 pi)^2 <0| P(H_q) |0>,

with no Duflo-Moore operator; on orbit coordinates q = exp(-u M^T) qbar the same integral is a
weighted trace tr(D^-1 P(H_qbar)), D^-1 = multiplication by exp(u tr M) times the orbit Jacobian,
which is the Duflo-Moore operator of the non-unimodular families.

Tests
 (a) every type: A0 = 1, A1 = R/6, A2 = |Ric|^2/60 + R^2/120 with R, Ric computed from M (the
     shift c_M enters through a);
 (b) V isotropic (hyperbolic space of curvature -a^2): exact value (4 pi s)^(-3/2) exp(-a^2 s);
     II: exact Landau form int dq/(2 pi)^2 |q| exp(-s q^2)/(2 sinh(s |q|));
 (c) orbit form for V: (a/2 pi) int du exp(2 a u) <u| exp(-s H_1) |u> equals (b).
Kernel diagonals use a sinc discrete variable representation on a uniform t-grid.
"""
import os
import sys
import numpy as np
from scipy.linalg import expm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r165_common import C_semidirect, heat_coeffs, fit_heat, gl  # noqa: E402

H_STEP = 0.04


def kinetic(N, h):
    i = np.arange(-N, N + 1)
    D = i[:, None] - i[None, :]
    with np.errstate(divide="ignore"):
        T = np.where(D == 0, np.pi ** 2 / 3, 2.0 * (-1.0) ** D / np.where(D == 0, 1, D) ** 2)
    return T / h ** 2, i * h


def p_picture_heat(M, ss, Nr=80, Nphi=24, L=3.5, h=H_STEP):
    """int d^2q/(2 pi)^2 <0| exp(-s H_q) |0> on a sinc grid t in [-L, L]."""
    M = np.asarray(M, float)
    cM2 = (np.trace(M) / 2) ** 2
    N = int(round(L / h))
    T, t = kinetic(N, h)
    Et = np.array([expm(tt * M.T) for tt in t])      # exp(t M^T) on the grid, once per type
    rmax = np.sqrt(42 / ss.min())
    rs, wr = gl(0.0, rmax, Nr)
    phis = np.pi * np.arange(Nphi) / Nphi            # W is even in q: half circle, doubled
    out = np.zeros(len(ss))
    for phi in phis:
        qhat = np.array([np.cos(phi), np.sin(phi)])
        What = np.sum((Et @ qhat) ** 2, axis=1)      # |exp(t M^T) qhat|^2
        for r, w in zip(rs, wr):
            E, U = np.linalg.eigh(T + np.diag(cM2 + r * r * What))
            out += w * r * (U[N] ** 2 * np.exp(-np.outer(ss, E))).sum(1) / h
    return out * (2 * np.pi / Nphi) / (2 * np.pi) ** 2


ok = True
ss = 0.02 * 1.25 ** np.arange(8)
types = {
    "I      M=0": np.zeros((2, 2)),
    "II     M=[[0,1],[0,0]]": np.array([[0.0, 1.0], [0.0, 0.0]]),
    "VI_0   M=[[.3,1.2],[.9,-.3]]": np.array([[0.3, 1.2], [0.9, -0.3]]),
    "VII_0  M=[[.2,-1.1],[.8,-.2]]": np.array([[0.2, -1.1], [0.8, -0.2]]),
    "III    M=[[1,.5],[0,0]]": np.array([[1.0, 0.5], [0.0, 0.0]]),
    "IV     M=[[1,1],[0,1]]": np.array([[1.0, 1.0], [0.0, 1.0]]),
    "V      M=I": np.eye(2),
    "VI_h   M=[[1.3,.4],[.2,-.5]]": np.array([[1.3, 0.4], [0.2, -0.5]]),
    "VI_h   M=[[1.3,.4],[.2,.5]]": np.array([[1.3, 0.4], [0.2, 0.5]]),
    "VII_h  M=[[.6,-1],[.7,.4]]": np.array([[0.6, -1.0], [0.7, 0.4]]),
}
results = {}
for name, M in types.items():
    a1, a2 = heat_coeffs(C_semidirect(M))
    h = p_picture_heat(M, ss)
    results[name] = h
    A = fit_heat(ss, h)
    eig = np.linalg.eigvals(M)
    print(f"(a) {name:30s} eig(M)={np.round(eig, 3)}  A0 {A[0]:.9f}  A1 {A[1]:+.7f} ({a1:+.7f})"
          f"  A2 {A[2]:+.5f} ({a2:+.5f})")
    ok &= abs(A[0] - 1) < 1e-7 and abs(A[1] - a1) < 2e-6 and abs(A[2] - a2) < 5e-4 * max(1, abs(a2))

# ---- (b) exact references
hV = results["V      M=I"]
eV = np.max(np.abs(hV * (4 * np.pi * ss) ** 1.5 * np.exp(ss) - 1))
qs, wq = gl(1e-9, np.sqrt(60 / ss.min()), 400)
hII = np.array([2 * np.sum(wq * qs * np.exp(-s * qs ** 2) / (2 * np.sinh(s * qs))) / (2 * np.pi) ** 2
                for s in ss])
eII = np.max(np.abs(results["II     M=[[0,1],[0,0]]"] / hII - 1))
print(f"(b) V against exp(-s)(4 pi s)^(-3/2): {eV:.1e};  II against the Landau form: {eII:.1e}")
ok &= eV < 1e-8 and eII < 1e-8

# ---- (c) orbit (Duflo-Moore) form for V, one fibre operator on a long u-grid
N = int(round(9.0 / H_STEP))
T, u = kinetic(N, H_STEP)
u = u - 5.0                                         # u in [-14, 4]
E, U = np.linalg.eigh(T + np.diag(1.0 + np.exp(2 * u)))
diag = (U ** 2) @ np.exp(-np.outer(E, ss)) / H_STEP
horb = (1 / (2 * np.pi)) * np.sum(H_STEP * np.exp(2 * u)[:, None] * diag, axis=0)
eorb = np.max(np.abs(horb / hV - 1))
print(f"(c) orbit form tr(D^-1 exp(-s H_1)) against the p-picture for V: {eorb:.1e}")
ok &= eorb < 1e-7
print("H6", "PASS" if ok else "FAIL")
if not (ok):
    raise SystemExit(1)
