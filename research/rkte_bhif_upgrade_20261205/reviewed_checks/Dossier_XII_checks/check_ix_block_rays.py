"""L4. Block propagator (H evaluator) against characteristics (Q evaluator) on Bianchi IX,
round and anisotropic (dossier Volume XII, Section 4).

On a fixed left-invariant metric on SU(2) (e_a = c_a L_a, spin-j block, dpi(e_a) = -i c_a J_a)
the free transport of f(g, e) = <pi(g) F(e), u> reads dF/deta = -S F with the block operator
    S = sum_a e^a dpi(e_a) + V.grad_S,   V^a = -Gamma^a_bc e^b e^c   (Volume XI, (4.1)),
on C^(2j+1) (x) span{Y_lm}. The characteristic through (identity, e_o) is the geodesic of the
left-invariant metric (Euler-Arnold), and the observed field is u^+ pi(g_*) F_0(e_*) at its
foot point. Claims
 (a) for sources of rank 0, 1 and 2 the sky multipoles of the two evaluators agree to the
     truncation and integration accuracy, round and anisotropic;
 (b) on round IX the drift vanishes and the observed content at l >= 2j + 3 is zero: the
     hierarchy of a rank-0 source closes below l = 2j + 1 (beta_(2j+1) = 0, Volume XI,
     Proposition 4.2), so sources of rank <= 2 reach at most l = 2j + 2; anisotropy fills it.
The time-dependent case only adds a time-ordered product of such steps.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import expm_multiply

from r166_common import C_milnor, Sphere, angles, koszul, sphere_grid, spin_matrices, ylm_all

J2 = 2
LOBS = 8
rng = np.random.default_rng(5)
u = rng.normal(size=2 * J2 + 1) + 1j * rng.normal(size=2 * J2 + 1)
psi = [rng.normal(size=2 * J2 + 1) + 1j * rng.normal(size=2 * J2 + 1) for _ in range(3)]
pattern = {0: (0, 1.0), 1: (3, 0.5), 2: (5, 0.3)}               # (index of Y_lm, amplitude): Y00, Y11, Y2,-1


def setup(c, L):
    c = np.asarray(c, float)
    C = C_milnor([c[1] * c[2] / c[0], c[2] * c[0] / c[1], c[0] * c[1] / c[2]])
    Gam = koszul(C)
    Jm = spin_matrices(J2)
    dpi = np.array([-1j * c[a] * Jm[a] for a in range(3)])
    S = Sphere(L)
    Vg = -np.einsum("abg,kb,kg->ka", Gam, S.e, S.e)
    Sop = sum(np.kron(dpi[a], S.mult(S.e[:, a])) for a in range(3)) + np.kron(np.eye(2 * J2 + 1), S.drift(Vg))
    return C, dpi, S, Sop, np.max(np.abs(np.einsum("ka,ka->k", Vg, S.e)))


def F0vec(S, ranks):
    F = np.zeros((2 * J2 + 1, S.n), complex)
    for r in ranks:
        idx, amp = pattern[r]
        F[:, idx] += amp * psi[r]
    return F


def H_eval(Sop, S, F0, eta):
    F = expm_multiply(-eta * Sop, F0.ravel()).reshape(2 * J2 + 1, S.n)
    return (np.conj(u) @ F)[:(LOBS + 1) ** 2]


def Q_eval(C, dpi, F0, eta, nt=20, nph=40):
    th, ph, w, eo, _, _ = sphere_grid(nt, nph)
    n, d = len(w), 2 * J2 + 1

    def rhs(s, y):
        xi = y[:3 * n].reshape(n, 3).real
        row = y[3 * n:].reshape(n, d)
        dxi = np.einsum("bad,na,nb->nd", C, xi, xi)
        X = np.einsum("na,aij->nij", xi, dpi)
        return np.concatenate([dxi.ravel().astype(complex), np.einsum("ni,nij->nj", row, X).ravel()])

    y0 = np.concatenate([(-eo).ravel().astype(complex), np.tile(np.conj(u), n)])
    sol = solve_ivp(rhs, (0, eta), y0, method="DOP853", rtol=1e-12, atol=1e-14)
    y = sol.y[:, -1]
    estar = -y[:3 * n].reshape(n, 3).real
    row = y[3 * n:].reshape(n, d)
    Y2 = ylm_all(2, *angles(estar))
    f = np.einsum("nm,mn->n", row, F0[:, :9] @ Y2)
    Yo = ylm_all(LOBS, th, ph)
    return (np.conj(Yo) * w[None, :]) @ f


ok = True
for label, c in [("round", (1.0, 1.0, 1.0)), ("anisotropic", (0.8, 1.1, 1.5))]:
    C, dpi, S, Sop, tang = setup(c, 18)
    for eta in (0.5, 1.2):
        for ranks in ([0], [1], [2], [0, 1, 2]):
            F0 = F0vec(S, ranks)
            aH = H_eval(Sop, S, F0, eta)
            aQ = Q_eval(C, dpi, F0, eta)
            err = np.max(np.abs(aH - aQ)) / np.max(np.abs(aQ))
            high = np.linalg.norm(aQ[(2 * J2 + 3) ** 2:]) / np.linalg.norm(aQ)
            tag = "+".join(str(r) for r in ranks)
            print(f"(a) {label:11s} eta = {eta}: source rank {tag:5s} H vs Q {err:.1e}; "
                  f"content at l >= {2 * J2 + 3} (Q): {high:.1e}")
            ok &= err < 1e-8
            if label == "round":
                ok &= high < 1e-10
            elif ranks == [0, 1, 2]:
                ok &= high > 1e-4
    print(f"    drift tangent to the sphere to {tang:.1e}")
print("L4", "PASS" if ok else "FAIL")
if not (ok):
    raise SystemExit(1)
