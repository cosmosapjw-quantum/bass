"""H5. Plancherel constants of Bianchi VIII (universal cover of SL(2,R)) in the BASS
normalization, fixed by the heat-kernel sum rule SCI18 (Volume VIII, Section 3.4).

Claim (Volume XI, Proposition 7.3). With the Riemannian volume of the left-invariant metric
as Haar measure, frame e_a = c_a L_a (Volume VIII conventions, L1 compact) and
|n1 n2 n3| = c1 c2 c3, every bounded P obeys

  P(-Delta)(e, e) = c1 c2 c3/(4 pi^2) [ int_0^1 dtau int_0^oo dnu rho(nu, tau) tr P(H_{nu,tau})
                                       + sum_{+-} int_{1/2}^oo dm0 (m0 - 1/2) tr P(H_{D+-(m0)}) ],
  rho(nu, tau) = nu sinh(2 pi nu) / (cosh 2 pi nu + cos 2 pi tau),

principal series pi_{nu,tau} (K-types m in tau + Z, Casimir -1/4 - nu^2) and discrete series
D+-(m0) (lowest |m| = m0 > 1/2, Casimir m0(m0 - 1)). Derivation: Fourier transform along the
compact fibre (charge c1 m), then the density of states of the Landau problem on the
hyperbolic plane (Comtet 1987); continuum <-> principal, Landau levels <-> discrete.

Tests
 (a) the hyperbolic Landau density reproduces the 2D heat coefficients
     a1 = -1/3, a2 = 1/15 - b^2/6 (curvature -1, field b), b below and above 1/2;
 (b) the 3D formula reproduces (4 pi s)^(-3/2) (1 + a1 s + a2 s^2 + ...) with a1 = R/6,
     a2 = |Ric|^2/60 + R^2/120 for an LRS and an anisotropic VIII metric;
 (c) discrimination: principal series alone, discrete series alone, or the tau-blind density
     nu tanh(pi nu) miss the leading term or a1;
 (d) identifiability (FRG Theorem XVI.3): the map (kappa_P, kappa_D) -> (A0, A1) of the two
     contributions is invertible; solving it returns (1, 1), and A2 is then an independent test;
 (e) quadrature stability: doubling every node count changes A1 below 1e-6.
"""
import os
import sys
import numpy as np
from scipy.linalg import eigvalsh_tridiagonal
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r165_common import C_milnor, heat_coeffs, fit_heat, gl, viii_chain  # noqa: E402


def chain_eigs(ms, lam, c):
    diag, off = viii_chain(ms, lam, c)
    if abs(c[1] - c[2]) < 1e-15:
        return diag
    return eigvalsh_tridiagonal(diag, off)


def principal_trace(nu, tau, c, ss, M):
    lam = -0.25 - nu * nu
    out = np.zeros(len(ss))
    for start in (tau - 2 * M, tau - 2 * M + 1):
        E = chain_eigs(start + 2 * np.arange(2 * M), lam, c)
        out += np.exp(-np.outer(ss, E)).sum(1)
    return out


def discrete_trace(m0, c, ss, N):
    lam = m0 * (m0 - 1)
    out = np.zeros(len(ss))
    for start in (m0, m0 + 1):
        E = chain_eigs(start + 2 * np.arange(N), lam, c)
        out += np.exp(-np.outer(ss, E)).sum(1)
    return out


def viii_heat(c, ss, density="pukanszky", scale=1):
    """Principal and discrete parts of the heat-kernel diagonal from the Plancherel formula."""
    c1, c2, c3 = c
    smin, cmin = ss.min(), min(c2, c3)
    numax = np.sqrt(50 / (smin * cmin ** 2)) + 2
    M = int(np.sqrt(50 / (smin * (c1 ** 2 + cmin ** 2))) * 1.3) + 12
    taus, wt = gl(0.0, 0.5, 24 * scale)
    wt = 2 * wt                                   # spectrum(tau) = spectrum(1 - tau)
    x1, w1 = gl(0.0, 0.05, 60 * scale)
    x2, w2 = gl(0.05, numax, 220 * scale)
    nus, wn = np.concatenate([x1, x2]), np.concatenate([w1, w2])
    P = np.zeros(len(ss))
    for tau, wtau in zip(taus, wt):
        if density == "pukanszky":
            rho = nus * np.sinh(2 * np.pi * nus) / (np.cosh(2 * np.pi * nus) + np.cos(2 * np.pi * tau))
        else:                                     # tau-blind spherical density
            rho = nus * np.tanh(np.pi * nus)
        for nu, wnu, r in zip(nus, wn, rho):
            P += wtau * wnu * r * principal_trace(nu, tau, c, ss, M)
    m0max = np.sqrt(50 / (smin * c1 ** 2)) + 2
    y1, v1 = gl(0.5, 3.0, 40 * scale)
    y2, v2 = gl(3.0, m0max, 160 * scale)
    N = int(np.sqrt(50 / (smin * c1 ** 2))) + 12
    D = np.zeros(len(ss))
    for m0, w in zip(np.concatenate([y1, y2]), np.concatenate([v1, v2])):
        D += w * (m0 - 0.5) * 2 * discrete_trace(m0, c, ss, N)
    pref = c1 * c2 * c3 / (4 * np.pi ** 2)
    return pref * P, pref * D


def landau_2d(s, b):
    x1, w1 = gl(0.0, 0.05, 60)
    x2, w2 = gl(0.05, 60.0, 400)
    nu, w = np.concatenate([x1, x2]), np.concatenate([w1, w2])
    rho = nu * np.sinh(2 * np.pi * nu) / (np.cosh(2 * np.pi * nu) + np.cos(2 * np.pi * b)) / (2 * np.pi)
    Z = np.sum(w * rho * np.exp(-s * (b * b + 0.25 + nu * nu)))
    n = 0
    while n < b - 0.5:
        Z += (b - n - 0.5) / (2 * np.pi) * np.exp(-s * (b * (2 * n + 1) - n * (n + 1)))
        n += 1
    return Z


ok = True
# ---- (a) Landau problem on the hyperbolic plane
ss2 = np.array([0.02, 0.03, 0.04, 0.05, 0.065, 0.08])
worst2 = 0.0
for b in (0.0, 0.3, 0.7, 1.6, 2.45):
    f = np.array([landau_2d(s, b) * 4 * np.pi * s - 1 for s in ss2])
    A = np.vstack([ss2 ** k for k in range(1, 6)]).T
    co = np.linalg.lstsq(A, f, rcond=None)[0]
    worst2 = max(worst2, abs(co[0] + 1 / 3), abs(co[1] - (1 / 15 - b * b / 6)))
    print(f"(a) b={b:4.2f}: a1 {co[0]:+.7f} (-1/3)  a2 {co[1]:+.6f} ({1/15 - b*b/6:+.6f})")
ok &= worst2 < 2e-5
print(f"(a) worst deviation {worst2:.1e}")

# ---- (b)-(d) three-dimensional VIII
ss = 0.02 * 1.25 ** np.arange(8)
cases = {"LRS c=(0.8,1,1)": np.array([0.8, 1.0, 1.0]),
         "anisotropic c=(0.8,1,1.3)": np.array([0.8, 1.0, 1.3])}
for name, c in cases.items():
    n = np.array([-c[1] * c[2] / c[0], c[2] * c[0] / c[1], c[0] * c[1] / c[2]])
    a1, a2 = heat_coeffs(C_milnor(n))
    hP, hD = viii_heat(c, ss)
    A = fit_heat(ss, hP + hD)
    AP, AD = fit_heat(ss, hP), fit_heat(ss, hD)
    print(f"(b) {name}, n={np.round(n, 4)}")
    print(f"    A0 {A[0]:.9f} (1)   A1 {A[1]:+.7f} ({a1:+.7f})   A2 {A[2]:+.6f} ({a2:+.6f})")
    # tolerances: the fit of a truncated s-polynomial on s in [0.02, 0.095] limits A1 to a few
    # 1e-6 and A2 to about 1e-4; the quadrature error is below 1e-11 (test (e))
    ok &= abs(A[0] - 1) < 1e-7 and abs(A[1] - a1) < 5e-6 * max(1, abs(a1)) \
        and abs(A[2] - a2) < 5e-4 * max(1, abs(a2))
    # (c) discrimination
    hPt, _ = viii_heat(c, ss, density="tau-blind")
    At = fit_heat(ss, hPt + hD)
    print(f"(c) principal alone A0 {AP[0]:.4f}; discrete alone A0 {AD[0]:.4f}; "
          f"tau-blind density A0 {At[0]:.4f}, A1 {At[1]:+.4f}")
    ok &= abs(AP[0] - 1) > 0.1 and abs(AD[0] - 1) > 0.1 and (abs(At[0] - 1) > 1e-3 or abs(At[1] - a1) > 1e-2)
    # (d) identifiability
    Mx = np.array([[AP[0], AD[0]], [AP[1], AD[1]]])
    kap = np.linalg.solve(Mx, np.array([1.0, a1]))
    pred_a2 = kap[0] * AP[2] + kap[1] * AD[2]
    print(f"(d) det {np.linalg.det(Mx):+.4f}; (kappa_P, kappa_D) = ({kap[0]:.8f}, {kap[1]:.8f}); "
          f"predicted A2 {pred_a2:+.6f} vs exact {a2:+.6f}")
    ok &= abs(np.linalg.det(Mx)) > 1e-3 and np.max(np.abs(kap - 1)) < 1e-5 \
        and abs(pred_a2 - a2) < 5e-4 * max(1, abs(a2))

# ---- (e) quadrature stability
c = cases["anisotropic c=(0.8,1,1.3)"]
h1 = sum(viii_heat(c, ss))
h2 = sum(viii_heat(c, ss, scale=2))
d = np.max(np.abs(fit_heat(ss, h1)[:2] - fit_heat(ss, h2)[:2]))
print(f"(e) doubling all node counts changes (A0, A1) by {d:.1e}")
ok &= d < 1e-6
print("H5", "PASS" if ok else "FAIL")
if not (ok):
    raise SystemExit(1)
