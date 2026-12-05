"""H7. Certified two-sided bounds for block matrix elements and block traces (Volume XI,
Section 8; FRG Volume I, Theorem XII.1 and the Markov-Krein extremal property of Gauss rules).

For a self-adjoint block H with spectrum in [a, oo) and a completely monotone f (exp(-s x),
x^(-3/2)), the depth-n Lanczos (Jacobi) matrix of H from a unit vector u gives
    Gauss_n <= <u| f(H) |u> <= Radau_n(a),
the Gauss and Gauss-Radau rules being the extremal measures with the first 2n (2n+1) moments
of the spectral measure of u, which is the truncated-moment (matrix Hausdorff) problem of FRG
Section XII with the completion interval realized by these two rules. For traces:
    sum exp(-s eig(P H P)) <= tr exp(-s H) <= sum exp(-s eig(P H P - E)) + sum_out exp(-s (L - E')),
from eigenvalue interlacing of the compression P H P and the operator inequality H >= (P H P - E)
(+) (Q L Q - E'), with L <= H diagonal and E, E' the edge terms of the tridiagonal coupling.
Tests
 (a) IX: brackets hold for every K-type diagonal element; the relative width of the trace
     bracket at s j^2 = 1, depth 3, against the Berezin-Lieb width of Volume X (C7);
 (b) VIII principal and discrete chains (anisotropic): brackets hold for exp(-s H) and H^(-3/2);
 (c) VIII block trace: interlacing bracket contains the exact trace and tightens with the window.
These replace the Berezin-Lieb route, which has no coherent states for the principal series.
"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r165_common import spin_matrices, viii_chain  # noqa: E402


def lanczos_jacobi(A, u, n):
    Q = [u / np.linalg.norm(u)]
    al, be = [], []
    for k in range(n):
        w = A @ Q[-1]
        al.append(np.real(Q[-1].conj() @ w))
        w = w - al[-1] * Q[-1] - (be[-1] * Q[-2] if k > 0 else 0)
        for qv in Q:
            w = w - (qv.conj() @ w) * qv
        be.append(np.linalg.norm(w))
        if be[-1] < 1e-14:
            break
        Q.append(w / be[-1])
    return np.array(al), np.array(be)


def gauss_radau(al, be, f, a):
    n = len(al)
    J = np.diag(al) + np.diag(be[:n - 1], 1) + np.diag(be[:n - 1], -1)
    th, U = np.linalg.eigh(J)
    gauss = np.sum(U[0] ** 2 * f(th))
    if be[n - 1] < 1e-14:
        return gauss, gauss
    rhs = np.zeros(n)
    rhs[-1] = be[n - 1] ** 2
    delta = np.linalg.solve(J - a * np.eye(n), rhs)
    Jt = np.zeros((n + 1, n + 1))
    Jt[:n, :n] = J
    Jt[n - 1, n] = Jt[n, n - 1] = be[n - 1]
    Jt[n, n] = a + delta[-1]
    th, U = np.linalg.eigh(Jt)
    return gauss, np.sum(U[0] ** 2 * f(np.maximum(th, a)))


def bracket_ok(lo, ex, hi, tol=1e-12):
    return lo <= ex * (1 + tol) + tol and ex <= hi * (1 + tol) + tol


ok = True
# ---- (a) IX asymmetric top
c = np.array([0.8, 1.1, 1.5])
bl_width = {5: 0.115, 10: 0.050, 20: 0.023}
for j in (5, 10, 20):
    J = spin_matrices(j)
    H = np.real(sum(c[b] ** 2 * J[b] @ J[b] for b in range(3)))
    a = c.min() ** 2 * j * (j + 1)
    s = 1.0 / j ** 2
    f = lambda x: np.exp(-s * x)
    ev, U = np.linalg.eigh(H)
    exact = np.exp(-s * ev).sum()
    lo = hi = 0.0
    good = True
    for m in range(H.shape[0]):
        u = np.eye(H.shape[0])[m]
        al, be = lanczos_jacobi(H, u, 3)
        g, r = gauss_radau(al, be, f, a)
        ex = np.sum(U[m] ** 2 * f(ev))
        good &= bracket_ok(g, ex, r)
        lo, hi = lo + g, hi + r
    width = (hi - lo) / exact
    print(f"(a) IX j={j:2d}, s j^2 = 1, depth 3: bracket holds {good}; relative width {width:.1e} "
          f"(Berezin-Lieb, Volume X C7: {bl_width[j]})")
    ok &= good and width < 0.1 * bl_width[j]

# ---- (b) VIII chains: matrix elements of exp(-s H) and H^(-3/2)
c = np.array([0.8, 1.0, 1.3])
cmin2 = min(c[1], c[2]) ** 2
for label, ms, lam, a in [("principal nu=0.9 tau=0.3", 0.3 + 2 * np.arange(-100, 101), -0.25 - 0.81,
                           cmin2 * (0.25 + 0.81)),
                          ("discrete m0=1.7", 1.7 + 2 * np.arange(0, 200), 1.7 * 0.7,
                           cmin2 * 1.7 + c[0] ** 2 * 1.7 ** 2)]:
    diag, off = viii_chain(ms, lam, c)
    H = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
    ev, U = np.linalg.eigh(H)
    good, widths = True, {}
    for f, fname in [(lambda x: np.exp(-0.05 * x), "exp(-0.05 H)"), (lambda x: x ** -1.5, "H^-3/2")]:
        for idx in (np.argmin(np.abs(ms)), np.argmin(np.abs(ms)) + 3):
            ex = np.sum(U[idx] ** 2 * f(ev))
            for depth in (2, 4, 6, 8):
                al, be = lanczos_jacobi(H, np.eye(len(ms))[idx], depth)
                g, r = gauss_radau(al, be, f, a)
                good &= bracket_ok(g, ex, r)
                widths.setdefault((fname, depth), []).append((r - g) / ex)
    w = {k: max(v) for k, v in widths.items()}
    print(f"(b) VIII {label}: brackets hold {good}; relative width exp(-sH) depth 4/8: "
          f"{w[('exp(-0.05 H)', 4)]:.1e}/{w[('exp(-0.05 H)', 8)]:.1e}; H^-3/2 depth 4/8: "
          f"{w[('H^-3/2', 4)]:.1e}/{w[('H^-3/2', 8)]:.1e}")
    ok &= good and w[("exp(-0.05 H)", 8)] < 1e-6 and w[("H^-3/2", 8)] < 1e-2

# ---- (c) VIII block trace by interlacing
s, nu, tau = 0.05, 0.9, 0.3
lam = -0.25 - nu * nu
exact, lo_all, hi_all = 0.0, {}, {}
for par in (0, 1):
    ms = tau + par + 2 * np.arange(-60, 61)          # exp(-s H) < 1e-130 beyond |m| = 120
    diag, off = viii_chain(ms, lam, c)
    exact += np.exp(-s * np.linalg.eigvalsh(np.diag(diag) + np.diag(off, 1) + np.diag(off, -1))).sum()
    Ldiag = c[0] ** 2 * ms ** 2 + cmin2 * (ms ** 2 - lam)        # L <= H
    for Wd in (6, 10, 16):
        inside = np.abs(ms) <= 2 * Wd
        i0, i1 = np.where(inside)[0][[0, -1]]
        D, O = diag[inside], off[i0:i1]
        Hin = np.diag(D) + np.diag(O, 1) + np.diag(O, -1)
        lo = np.exp(-s * np.linalg.eigvalsh(Hin)).sum()
        e_lo, e_hi = abs(off[i0 - 1]), abs(off[i1])
        Hm = Hin.copy()
        Hm[0, 0] -= e_lo
        Hm[-1, -1] -= e_hi
        Lout = Ldiag.copy()
        Lout[i0 - 1] -= e_lo
        Lout[i1 + 1] -= e_hi
        hi = np.exp(-s * np.linalg.eigvalsh(Hm)).sum() + np.exp(-s * Lout[~inside]).sum()
        lo_all[Wd] = lo_all.get(Wd, 0.0) + lo
        hi_all[Wd] = hi_all.get(Wd, 0.0) + hi
tol = 1e-12 * exact                                   # eigenvalue round-off of the reference trace
for Wd in (6, 10, 16):
    good = lo_all[Wd] <= exact + tol and exact <= hi_all[Wd] + tol
    print(f"(c) VIII principal trace, |m| <= {2 * Wd}: {lo_all[Wd]:.13f} <= {exact:.13f} <= {hi_all[Wd]:.13f} "
          f"({good}; width {(hi_all[Wd] - lo_all[Wd]) / exact:.1e})")
    ok &= good
ok &= (hi_all[6] - lo_all[6]) > (hi_all[10] - lo_all[10]) and (hi_all[16] - lo_all[16]) / exact < 1e-10
print("H7", "PASS" if ok else "FAIL")
if not (ok):
    raise SystemExit(1)
