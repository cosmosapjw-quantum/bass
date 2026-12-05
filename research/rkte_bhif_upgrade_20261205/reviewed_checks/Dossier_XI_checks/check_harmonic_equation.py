"""H1. The generalized harmonic equation on the Bianchi groups (Volume XI, Proposition 3.1).

For a unitary representation pi and a smooth vector psi, the twisted matrix coefficient
Q(g) = Delta(g)^(-1/2) <pi(g) psi, u> obeys
    e_a Q = Q[(dpi(e_a) + a_a) psi],   -Delta_LB Q = Q[H_pi psi],   H_pi = |a|^2 - sum_a dpi(e_a)^2,
which generalizes D^2 Q = -k^2 Q: k^2 becomes the self-adjoint block operator H_pi >= |a|^2.

Tests
 (a) every semidirect family I-VII (ten matrices M, class A and B): in the p-picture
     Q = exp(c_M t) exp(i q.x) phi(t) and H_q = -d_t^2 + c_M^2 + |exp(t M^T) q|^2; the
     Laplace-Beltrami operator is computed independently from the coordinate metric
     dt^2 + |exp(-t M) dx|^2 by nested finite differences. The untwisted coefficient
     exp(i q.x) phi(t) fails by O(1) in class B;
 (b) Bianchi VIII K-type model (Volume VIII, Proposition viii:prop:VIII): truncated matrices of
     dpi(L_a) satisfy the algebra and the Casimir value on the interior, and
     -sum_a c_a^2 dpi(L_a)^2 equals the two tridiagonal chains used in H5 (principal and
     discrete series).
"""
import os
import sys
import numpy as np
from scipy.linalg import expm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r165_common import viii_chain  # noqa: E402

TYPES = {
    "I": np.zeros((2, 2)),
    "II": np.array([[0.0, 1.0], [0.0, 0.0]]),
    "VI_0": np.array([[0.3, 1.2], [0.9, -0.3]]),
    "VII_0": np.array([[0.2, -1.1], [0.8, -0.2]]),
    "III": np.array([[1.0, 0.5], [0.0, 0.0]]),
    "IV": np.array([[1.0, 1.0], [0.0, 1.0]]),
    "V": np.eye(2),
    "VI_h(opp)": np.array([[1.3, 0.4], [0.2, -0.5]]),
    "VI_h(same)": np.array([[1.3, 0.4], [0.2, 0.5]]),
    "VII_h": np.array([[0.6, -1.0], [0.7, 0.4]]),
}


def phi(t):
    u = t - 0.1
    g = np.exp(-u * u)
    g1, g2 = -2 * u * g, (4 * u * u - 2) * g
    p = 1 + 0.4 * t
    return g * p, g1 * p + 0.4 * g, g2 * p + 0.8 * g1


def laplace_beltrami(f, z, M, h=2e-3):
    """(1/sqrt g) d_mu (sqrt g g^{mu nu} d_nu f) at z = (x0, x1, t), coordinate metric."""
    def metric(zz):
        th = np.zeros((3, 3))
        th[:2, :2] = expm(-zz[2] * M)
        th[2, 2] = 1.0
        g = th.T @ th
        return np.sqrt(np.linalg.det(g)), np.linalg.inv(g)

    def d(F, zz, mu):
        e = np.zeros(3)
        e[mu] = h
        return (-F(zz + 2 * e) + 8 * F(zz + e) - 8 * F(zz - e) + F(zz - 2 * e)) / (12 * h)

    def flux(zz):
        sg, gi = metric(zz)
        grad = np.array([d(f, zz, mu) for mu in range(3)])
        return sg * gi @ grad

    div = sum(d(lambda zz, mu=mu: flux(zz)[mu], z, mu) for mu in range(3))
    return div / metric(z)[0]


ok = True
q = np.array([0.7, -0.4])
pts = [np.array([0.3, -0.2, -0.4]), np.array([-0.5, 0.4, 0.3]), np.array([0.1, 0.9, 0.8])]
for name, M in TYPES.items():
    cM = np.trace(M) / 2
    worst_tw, worst_untw = 0.0, 0.0
    for z in pts:
        x, t = z[:2], z[2]
        f0, f1, f2 = phi(t)
        W = np.sum((expm(t * M.T) @ q) ** 2)
        Hphi = -f2 + cM ** 2 * f0 + W * f0
        Q = lambda zz: np.exp(cM * zz[2]) * np.exp(1j * q @ zz[:2]) * phi(zz[2])[0]
        lhs = laplace_beltrami(Q, z, M)
        rhs = -np.exp(cM * t) * np.exp(1j * q @ x) * Hphi
        worst_tw = max(worst_tw, abs(lhs - rhs) / abs(rhs))
        Q0 = lambda zz: np.exp(1j * q @ zz[:2]) * phi(zz[2])[0]
        lhs0 = laplace_beltrami(Q0, z, M)
        worst_untw = max(worst_untw, abs(lhs0 + np.exp(1j * q @ x) * Hphi) / abs(Hphi))
    cls = "B" if abs(cM) > 0 else "A"
    print(f"(a) {name:11s} class {cls}: twisted residual {worst_tw:.1e}; untwisted {worst_untw:.1e}")
    ok &= worst_tw < 1e-8 and (cls == "A" or worst_untw > 1e-2)

# ---- (b) VIII K-type model against the chains of H5
c = np.array([0.8, 1.0, 1.3])


def ktype_matrices(ms, lam):
    n = len(ms)
    al = np.sqrt(np.clip(ms * (ms + 1) - lam, 0, None))        # dpi(E_-)|m> = al_m |m+1>
    Em = np.zeros((n, n), complex)
    for k in range(n - 1):
        Em[k + 1, k] = al[k]
    Ep = -Em.conj().T
    L1 = 1j * np.diag(ms)
    L2 = 0.5 * (Ep + Em)
    L3 = (Ep - Em) / 2j
    return L1, L2, L3


worst_alg, worst_cas, worst_chain = 0.0, 0.0, 0.0
for label, ms, lam in [("principal nu=0.7 tau=0.3", 0.3 + np.arange(-20, 21), -0.25 - 0.49),
                       ("discrete m0=1.4", 1.4 + np.arange(0, 41), 1.4 * 0.4)]:
    L1, L2, L3 = ktype_matrices(ms, lam)
    inner = slice(3, len(ms) - 3)
    comm = lambda A, B: A @ B - B @ A
    for A, B, Cc in [(L1, L2, L3), (L2, L3, -L1), (L3, L1, L2)]:
        worst_alg = max(worst_alg, np.max(np.abs((comm(A, B) - Cc)[inner, inner])))
    Cas = -L1 @ L1 + L2 @ L2 + L3 @ L3
    worst_cas = max(worst_cas, np.max(np.abs((Cas - lam * np.eye(len(ms)))[inner, inner])))
    H = -(c[0] ** 2 * L1 @ L1 + c[1] ** 2 * L2 @ L2 + c[2] ** 2 * L3 @ L3)
    for par in (0, 1):
        idx = np.arange(par, len(ms), 2)
        diag, off = viii_chain(ms[idx], lam, c)
        T = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
        sub = H[np.ix_(idx, idx)]
        # the first and last K-types of the window miss an intermediate state of E_+ E_- or
        # E_- E_+ (truncation); compare the chain rows that do not touch the window edge
        worst_chain = max(worst_chain, np.max(np.abs(sub[1:-1, 1:-1] - T[1:-1, 1:-1])))
    print(f"(b) {label}: algebra {worst_alg:.1e}, Casimir {worst_cas:.1e}, chains {worst_chain:.1e}")
ok &= worst_alg < 1e-12 and worst_cas < 1e-10 and worst_chain < 1e-10
print("H1", "PASS" if ok else "FAIL")
if not (ok):
    raise SystemExit(1)
