"""H9. Sky projection of the generalized harmonics: observer-centred multipoles on geodesic
spheres (Volume XI, Section 6).

An observer at the identity e sees a scalar harmonic Q on the geodesic sphere of radius chi through
    a_lm(chi) = int dOmega(n) Q(exp_e(chi n)) Y_lm(n)^*,
with the polar axis on e_2 (class B) or e_3 (IX). Claims
 (a) Bianchi V, M = I (open FLRW, K = -1): Q = e^t e^{i q.x} K_{i nu}(|q| e^t), k^2 = 1 + nu^2, has
     a_lm(chi) = A_lm Phi^nu_l(chi) with Phi^nu_l = sinh^l chi (d/d cosh chi)^(l+1) cos(nu chi): the
     generalized harmonic reproduces the open FLRW hyperspherical Bessel functions;
 (b) round IX, c = (1, 1, 1) (closed FLRW of radius 2, K = 1/4), spin j: k^2 = j(j+1), nu = 2j + 1,
     a_lm(chi) = A_lm Phi^nu_l(chi/2) with Phi^nu_l = sin^l x (d/d cos x)^(l+1) cos(nu x) for l <= 2j,
     and a_lm = 0 for l >= 2j + 1 (the termination found in H3);
 (c) anisotropic IX, c = (1 - eps, 1, 1 + eps): the l >= 2j + 1 multipoles switch on linearly in eps;
 (d) anisotropic class B, M = diag(1 - eps, 1 + eps) (VI_h near V, tr M = 2): the fibre eigenfunction
     is integrated numerically (at eps = 0 it reproduces K_{i nu}); the misfit of a_lm(chi) to the
     FLRW radial functions grows linearly in eps.
Geodesics obey the Euler-Arnold equation d xi^d/d chi = sum_ab xi^a xi^b C[b, a, d] in the
orthonormal frame, cross-checked against the Koszul connection of r165_common. Positions follow
dx/d chi = e^{tM} xi_(01), dt/d chi = xi_2 (class B) and d(u^+ pi(g))/d chi = u^+ pi(g) xi^a dpi(e_a)
(IX, where Q = u^+ pi(g) psi).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import gammaln, lpmv

from r165_common import C_milnor, C_semidirect, gl, koszul, sphere_grid, spin_matrices

TH, PH, W, E = sphere_grid(24, 48)
NDIR = E.reshape(-1, 3)                              # unit directions; component 2 is the polar axis
WF = W.reshape(-1)
LMAX = 8


def ylm(l, m):
    am = abs(m)
    norm = np.sqrt((2 * l + 1) / (4 * np.pi) * np.exp(gammaln(l - am + 1) - gammaln(l + am + 1)))
    Y = (norm * lpmv(am, l, np.cos(TH)) * np.exp(1j * am * PH)).reshape(-1)
    return Y if m >= 0 else (-1) ** am * np.conj(Y)


YLM = {(l, m): ylm(l, m) for l in range(LMAX + 1) for m in range(-l, l + 1)}


def multipoles(Qvals):
    return {k: np.sum(WF * Qvals * np.conj(Y)) for k, Y in YLM.items()}


def euler_arnold(C, xi):
    return np.einsum("bad,na,nb->nd", C, xi, xi)


def rk4(f, y, h, n):
    for _ in range(n):
        k1 = f(y)
        k2 = f([a + 0.5 * h * b for a, b in zip(y, k1)])
        k3 = f([a + 0.5 * h * b for a, b in zip(y, k2)])
        k4 = f([a + h * b for a, b in zip(y, k3)])
        y = [a + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4) for a, b1, b2, b3, b4 in zip(y, k1, k2, k3, k4)]
    return y


def march(f, y, radii, h):
    out, done = [], 0.0
    for r in radii:
        n = int(round((r - done) / h))
        y = rk4(f, y, h, n)
        done += n * h
        out.append([v.copy() for v in y])
    return out


def classB_spheres(lam, radii, h=0.004):
    """[(x, t)] on the geodesic spheres around the identity, M = diag(lam)."""
    lam = np.asarray(lam, float)
    C = C_semidirect(np.diag(lam))
    f = lambda y: [euler_arnold(C, y[0]), np.exp(np.outer(y[2], lam)) * y[0][:, :2], y[0][:, 2]]
    y0 = [NDIR.copy(), np.zeros((len(NDIR), 2)), np.zeros(len(NDIR))]
    return [(s[1], s[2]) for s in march(f, y0, radii, h)]


def ix_spheres(c, j, u, radii, h=0.005):
    """[u^+ pi(g)] on the geodesic spheres of SU(2) with e_a = c_a L_a, dpi(e_a) = -i c_a J_a."""
    c = np.asarray(c, float)
    C = C_milnor([c[1] * c[2] / c[0], c[2] * c[0] / c[1], c[0] * c[1] / c[2]])
    J = spin_matrices(j)
    dpi = np.array([-1j * c[a] * J[a] for a in range(3)])
    f = lambda y: [euler_arnold(C, y[0]), np.einsum("ni,nij->nj", y[1], np.einsum("na,aij->nij", y[0], dpi))]
    y0 = [NDIR.copy(), np.tile(np.conj(u), (len(NDIR), 1))]
    return [s[1] for s in march(f, y0, radii, h)], dpi


def K_inu(nu, z):
    """K_{i nu}(z) = int_0^inf exp(-z cosh s) cos(nu s) ds (DLMF 10.32.9), z > 0."""
    S = np.arccosh(60.0 / np.min(z) + 1.0)
    s, w = gl(0.0, S, 400)
    return (w * np.exp(-np.outer(z, np.cosh(s))) * np.cos(nu * s)).sum(1)


def phi_open(nu, l, chi):
    f = lambda uu: mp.cos(nu * mp.acosh(uu))
    with mp.workdps(30):
        return float(mp.sinh(chi) ** l * mp.diff(f, mp.cosh(chi), l + 1))


def phi_closed(nu, l, x):
    T = np.polynomial.chebyshev.Chebyshev.basis(nu)
    return np.sin(x) ** l * T.deriv(l + 1)(np.cos(x))


def misfit(alms, phis, ls):
    """max_lm max_chi |a_lm(chi) - A_lm Phi_l(chi)| / max |a| (least-squares A_lm)."""
    num = den = 0.0
    for l in ls:
        p = np.array(phis[l])
        for m in range(-l, l + 1):
            a = np.array([al[(l, m)] for al in alms])
            A = np.dot(p, a) / np.dot(p, p)
            num, den = max(num, np.max(np.abs(a - A * p))), max(den, np.max(np.abs(a)))
    return num / den


def high_l(alms, lcut):
    hi = max(abs(al[k]) for al in alms for k in al if k[0] >= lcut)
    lo = max(abs(al[k]) for al in alms for k in al if k[0] < lcut)
    return hi / lo


def high_l_per_radius(alms, lcut):
    return np.array([high_l([al], lcut) for al in alms])


ok = True
rng = np.random.default_rng(7)
# ---- geodesic equation: Euler-Arnold against the Koszul connection of r165_common
xi_t = rng.normal(size=(50, 3))
dev = 0.0
for C in (C_semidirect(np.array([[0.9, 0.3], [-0.2, 1.1]])), C_milnor([0.7, 1.3, -0.4])):
    dev = max(dev, np.max(np.abs(euler_arnold(C, xi_t) + np.einsum("abg,nb,ng->na", koszul(C), xi_t, xi_t))))
print(f"geodesic equation: Euler-Arnold vs Koszul max difference {dev:.1e}")
ok &= dev < 1e-13

# ---- (a) Bianchi V isotropic
nu, q = 1.3, np.array([0.55, 0.40])
radii = (0.4, 0.64, 0.88, 1.12, 1.36, 1.6)
spheres = classB_spheres([1.0, 1.0], radii)
alms = []
for x, t in spheres:
    alms.append(multipoles(np.exp(1j * x @ q) * np.exp(t) * K_inu(nu, np.linalg.norm(q) * np.exp(t))))
phis = {l: [phi_open(nu, l, r) for r in radii] for l in range(6)}
mf_a = misfit(alms, phis, range(6))
# independent form: Phi^nu_l proportional to sinh^(-1/2) chi P^(-l-1/2)_(-1/2+i nu)(cosh chi)
leg = 0.0
for l in range(6):
    ratio = [complex(mp.legenp(-0.5 + 1j * nu, -l - 0.5, mp.cosh(r), type=3)) / np.sqrt(np.sinh(r)) / phis[l][i]
             for i, r in enumerate(radii)]
    leg = max(leg, np.max(np.abs(np.array(ratio) / ratio[0] - 1)))
kref = np.array([float(mp.besselk(1j * nu, z).real) for z in (0.2, 0.7, 1.9)])
kint = K_inu(nu, np.array([0.2, 0.7, 1.9]))
power = [np.sqrt(sum(abs(alms[-1][(l, m)]) ** 2 for m in range(-l, l + 1))) for l in range(LMAX + 1)]
print(f"(a) V, M = I, nu = {nu}: misfit to Phi^nu_l (l <= 5) {mf_a:.1e}; Legendre form of Phi agrees to {leg:.1e}; "
      f"K_inu quadrature vs mpmath {np.max(np.abs(kint / kref - 1)):.1e}")
print(f"    sky power |a_l| at chi = 1.6, l = 0..8: {np.round(power, 5)}")
ok &= mf_a < 1e-7 and leg < 1e-10 and np.max(np.abs(kint / kref - 1)) < 1e-12

# ---- (b) round IX, (c) anisotropic IX
j = 2
nu_c = 2 * j + 1
u = rng.normal(size=2 * j + 1) + 1j * rng.normal(size=2 * j + 1)
psi_r = rng.normal(size=2 * j + 1) + 1j * rng.normal(size=2 * j + 1)
xs = (0.4, 0.7, 1.0, 1.3, 1.6, 2.0)
rows, _ = ix_spheres([1, 1, 1], j, u, [2 * x for x in xs])
alms = [multipoles(w @ psi_r) for w in rows]
phis = {l: [phi_closed(nu_c, l, x) for x in xs] for l in range(2 * j + 1)}
mf_b = misfit(alms, phis, range(2 * j + 1))
term = high_l(alms, 2 * j + 1)
print(f"(b) round IX, j = {j} (nu = {nu_c}, k^2 = {j * (j + 1)} = K (nu^2 - 1) with K = 1/4): misfit to "
      f"Phi^nu_l (l <= {2 * j}) {mf_b:.1e}; max |a_l>={2 * j + 1}| / max |a| = {term:.1e}")
ok &= mf_b < 1e-7 and term < 1e-7
etas = {}
for eps in (0.1, 0.05):
    c = np.array([1 - eps, 1.0, 1 + eps])
    J = spin_matrices(j)
    Hm = sum(c[a] ** 2 * J[a] @ J[a] for a in range(3))
    ev, U = np.linalg.eigh(Hm)
    rows, dpi = ix_spheres(c, j, u, [2 * x for x in xs])
    Hcheck = -sum(dpi[a] @ dpi[a] for a in range(3))
    alms = [multipoles(w @ U[:, 0]) for w in rows]
    etas[eps] = high_l_per_radius(alms, 2 * j + 1)
    print(f"(c) IX c = (1 - {eps}, 1, 1 + {eps}), k^2 = {ev[0]:.5f} (H = -sum dpi^2 to "
          f"{np.max(np.abs(Hcheck - Hm)):.0e}): max |a_l>={2 * j + 1}| / max |a| at x = chi/2 = {xs}: "
          f"{np.array2string(etas[eps], precision=3)}")
# the l >= 2j+1 content enters at order eps chi^(2j+1) (PSTF rank 2j+1 of the Taylor expansion along
# geodesics); the geodesic drift from one-parameter subgroups is of order eps chi^2, so the linear
# regime is the small-radius end; at x = 2 the drift is O(1) and the response saturates
r_c = etas[0.1][:2] / etas[0.05][:2]
print(f"(c) termination breaking, eps 0.1 -> 0.05 ratio at x = 0.4, 0.7: {np.round(r_c, 3)}; "
      f"at x = 2.0: {etas[0.1][-1] / etas[0.05][-1]:.3f}")
ok &= np.all(etas[0.05] > 1e-6) and np.all((r_c > 1.6) & (r_c < 2.5))


# ---- (d) anisotropic class B: numerically integrated fibre eigenfunction
def fibre_G(lam, q, k2, t_lo=-2.5, t_hi=3.5):
    c = np.mean(lam)
    Wq = lambda t: np.sum(q ** 2 * np.exp(2 * np.outer(np.atleast_1d(t), lam)), axis=1)
    rhs = lambda t, y: [y[1], (c * c + Wq(t)[0] - k2) * y[0]]
    kap = np.sqrt(c * c + Wq(t_hi)[0] - k2)
    sol = solve_ivp(rhs, (t_hi, t_lo), [1.0, -kap], method="DOP853", rtol=1e-12, atol=1e-30, dense_output=True)
    return lambda t: sol.sol(t)[0]


k2 = 1 + nu * nu
G0 = fibre_G(np.array([1.0, 1.0]), q, k2)
tt = np.linspace(-1.6, 1.6, 9)
rr = G0(tt) / K_inu(nu, np.linalg.norm(q) * np.exp(tt))
print(f"(d) fibre ODE at eps = 0 vs K_inu: ratio spread {np.max(np.abs(rr / rr[0] - 1)):.1e}")
ok &= np.max(np.abs(rr / rr[0] - 1)) < 1e-9
phis = {l: [phi_open(nu, l, r) for r in radii] for l in range(5)}
dev = {}
for eps in (0.0, 0.1, 0.05):
    lam = np.array([1 - eps, 1 + eps])
    G = G0 if eps == 0 else fibre_G(lam, q, k2)
    alms = [multipoles(np.exp(1j * x @ q) * np.exp(t) * G(t)) for x, t in classB_spheres(lam, radii)]
    dev[eps] = misfit(alms, phis, range(5))
print(f"(d) misfit of a_lm(chi) to the FLRW Phi^nu_l (l <= 4): eps = 0: {dev[0.0]:.1e}; "
      f"eps = 0.1: {dev[0.1]:.3e}; eps = 0.05: {dev[0.05]:.3e}; ratio {dev[0.1] / dev[0.05]:.3f}")
ok &= dev[0.0] < 1e-7 and dev[0.05] > 1e-4 and 1.6 < dev[0.1] / dev[0.05] < 2.5
print("H9", "PASS" if ok else "FAIL")
if not (ok):
    raise SystemExit(1)
