"""H8. Analytic strip of the fibre symbol for Bianchi VI_h and VI_0 (Volume X open item;
R164 roadmap P4; Volume XI, Section 9).

For M = diag(l1, l2) (orthonormal eigenvectors), W_q(t) = q1^2 exp(2 l1 t) + q2^2 exp(2 l2 t), and the
leading Weyl symbol of P(H_q), P(x) = x^(-3/2), is singular where
    F(T) = xi^2 + c^2 + q1^2 exp(2 l1 T) + q2^2 exp(2 l2 T) = 0,   c = (l1 + l2)/2.
Claims
 (a) phase lemma: three terms with positive weights and phases 0, 2 l1 tau, 2 l2 tau cancel only if
     the phases leave no open half-plane, so every zero has |Im T| >= pi/(2 max(l1, l2)) for
     0 < l2 < l1, and |Im T| >= pi/(2 (l1 + |l2|)) for l2 < 0 < l1;
 (b) opposite signs: the smallest |Im T| approaches pi/(2 (l1 + |l2|)) when xi^2 + c^2 << min W and
     approaches pi/(2 max(l1, |l2|)) when xi^2 + c^2 >> min W; it never leaves this interval;
 (c) the windowed covariance (Volume X, C5 construction) decays at the local strip width: with the
     window on the right turning point the fitted rate is pi/(2 l1), on the left turning point
     pi/(2 |l2|), within the 5 % bias of the C5 fit.
"""
import numpy as np
from scipy.linalg import eigh_tridiagonal


def roots(l1, l2, A, q1, q2, re_range=(-12, 12), tau_max=4.0):
    """Zeros of F with 0 < Im T < tau_max from a grid of Newton starts."""
    F = lambda T: A + q1 ** 2 * np.exp(2 * l1 * T) + q2 ** 2 * np.exp(2 * l2 * T)
    dF = lambda T: 2 * l1 * q1 ** 2 * np.exp(2 * l1 * T) + 2 * l2 * q2 ** 2 * np.exp(2 * l2 * T)
    found = []
    with np.errstate(all="ignore"):                  # Newton starts that run off to Re T -> +-inf are dropped
        for x0 in np.linspace(*re_range, 97):
            for y0 in np.linspace(0.05, tau_max, 40):
                T = x0 + 1j * y0
                for _ in range(60):
                    step = F(T) / dF(T)
                    if not np.isfinite(step):
                        break
                    T = T - step
                    if abs(step) < 1e-14 * (1 + abs(T)):
                        break
                if np.isfinite(T) and abs(F(T)) < 1e-8 * A and 1e-6 < T.imag < tau_max \
                        and not any(abs(T - r) < 1e-6 for r in found):
                    found.append(T)
    return np.array(found)


ok = True
# ---- (a) phase lemma bounds over a parameter grid
for (l1, l2) in [(1.0, 0.4), (1.3, 0.2)]:
    lo = np.inf
    for A in (0.5, 5, 50, 500):
        for q1, q2 in [(1, 1), (5, 0.3), (0.3, 5)]:
            r = roots(l1, l2, A, q1, q2, tau_max=np.pi / (2 * l2) * 1.05)
            if len(r):
                lo = min(lo, r.imag.min())
    bound = np.pi / (2 * l1)
    print(f"(a) same sign l = ({l1}, {l2}): min Im T over the grid {lo:.5f} >= bound {bound:.5f}")
    ok &= lo >= bound * (1 - 1e-9)

# ---- (a), (b) opposite signs
for (l1, l2) in [(1.0, -1.0), (1.0, -0.6)]:
    q1, q2 = 1.0, 1.0
    Wmin = min(q1 ** 2 * np.exp(2 * l1 * t) + q2 ** 2 * np.exp(2 * l2 * t) for t in np.linspace(-5, 5, 20001))
    lower, upper = np.pi / (2 * (l1 + abs(l2))), np.pi / (2 * max(l1, abs(l2)))
    mins = []
    for ratio in (1e-4, 1e-2, 1.0, 1e2, 1e4):
        r = roots(l1, l2, ratio * Wmin, q1, q2, tau_max=upper * 1.2)
        mins.append(r.imag.min())
    mins = np.array(mins)
    print(f"(b) opposite l = ({l1}, {l2}): bounds [{lower:.4f}, {upper:.4f}]; min Im T for "
          f"(xi^2+c^2)/Wmin = 1e-4..1e4: {np.round(mins, 4)}")
    ok &= np.all(mins >= lower * (1 - 1e-9)) and np.all(mins <= upper * (1 + 1e-9))
    # the minimum is non-decreasing in (xi^2 + c^2)/Wmin and saturates at pi/(2 max) (exactly, for l2 = -l1)
    ok &= mins[0] - lower < 0.05 * lower and upper - mins[-1] < 0.05 * upper and np.all(np.diff(mins) > -1e-9)


# ---- (c) windowed covariance decay at the two turning points
def fibre_eigs(W, c, ta, tb, N):
    t = np.linspace(ta, tb, N + 2)[1:-1]
    h = t[1] - t[0]
    lam, U = eigh_tridiagonal(2.0 / h ** 2 + c ** 2 + W(t), -np.ones(N - 1) / h ** 2)
    return t, h, lam, U


def khat(t, h, lam, U, chi, ks, kps):
    B1 = U.T @ (np.exp(1j * np.outer(t, ks)) * chi[:, None])
    B2 = U.T @ (np.exp(1j * np.outer(t, kps)) * chi[:, None])
    return h * np.einsum("n,nk,nk->k", lam ** -1.5, np.conj(B1), B2)


l1, l2, q1, q2, xi = 1.0, -0.6, 1.0, 1.0, 20.0
c = (l1 + l2) / 2
W = lambda s: q1 ** 2 * np.exp(2 * l1 * s) + q2 ** 2 * np.exp(2 * l2 * s)
t, h, lam, U = fibre_eigs(W, c, -9.5, 5.5, 4000)
D = np.arange(0.0, 18.01, 0.25)
sel = (D >= 7) & (D <= 14)
for label, tstar, pred in [("right turning point (l1)", np.log(np.sqrt(xi ** 2 + c ** 2) / q1) / l1, np.pi / (2 * l1)),
                           ("left turning point (l2)", np.log(np.sqrt(xi ** 2 + c ** 2) / q2) / l2, np.pi / (2 * abs(l2)))]:
    chi = np.exp(-((t - tstar) ** 2) / 2)
    K = khat(t, h, lam, U, chi, xi + D / 2, xi - D / 2)
    rr = np.abs(K) / np.abs(K[0])
    rate = -np.polyfit(D[sel], np.log(rr[sel]) - 0.5 * np.log(D[sel]), 1)[0]
    print(f"(c) VI_h l = ({l1}, {l2}), window at the {label} t* = {tstar:+.3f}: fitted rate {rate:.4f}, "
          f"local strip pi/(2|l|) = {pred:.4f} ({100 * (rate / pred - 1):+.1f} %)")
    ok &= abs(rate / pred - 1) < 0.06
print("H8", "PASS" if ok else "FAIL")
if not (ok):
    raise SystemExit(1)
