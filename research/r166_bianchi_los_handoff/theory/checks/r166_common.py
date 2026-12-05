"""Shared machinery for the R166 line-of-sight checks (dossier Volume XII).

Conventions
- Complex spherical harmonics with the Condon-Shortley phase, index a = l*l + l + m.
- Sphere grids: Gauss-Legendre in cos(theta), uniform in phi; e is the photon propagation
  direction, e_theta and e_phi the screen dyad.
- Galerkin operators on span{Y_lm, l <= L} are built by quadrature: mult(f) has entries
  <Y_a, f Y_b>, drift(V) has entries <Y_a, V.grad_S Y_b>.
- Boosts: a frame moving with velocity v relative to the normal frame sees the photon
  (E, e) as (E', e') with E' = gamma E (1 - v.e); D = E/E' = 1/(gamma (1 - v.e)).
The Lie data (Milnor structure constants, Koszul connection, spin matrices) come from the
R165 module r165_common.
"""
import os
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss

_HERE = os.path.dirname(os.path.abspath(__file__))
# The Dropbox dossier bundle stores the XI and XII checks as siblings; the
# original research checkout stores R165 under its own theory/checks tree.
# Resolve an explicit bundled source rather than relying on the caller's cwd.
_R165_CANDIDATES = (
    os.path.join(_HERE, "..", "Dossier_XI_checks"),
    os.path.join(_HERE, "..", "..", "..", "r165_bianchi_covariant_harmonics", "theory", "checks"),
)
_R165_DIR = next((os.path.abspath(path) for path in _R165_CANDIDATES
                  if os.path.isfile(os.path.join(path, "r165_common.py"))), None)
if _R165_DIR is None:
    raise ImportError("r165_common.py is required in sibling Dossier_XI_checks "
                      "or the original R165 theory/checks directory")
sys.path.insert(0, _R165_DIR)
from r165_common import C_milnor, C_semidirect, gl, koszul, spin_matrices  # noqa: E402,F401


def lm_arrays(L):
    ell = np.concatenate([np.full(2 * l + 1, l) for l in range(L + 1)])
    em = np.concatenate([np.arange(-l, l + 1) for l in range(L + 1)])
    return ell, em


def ylm_all(L, th, ph):
    """Y_lm(th, ph) for l <= L, shape ((L+1)^2, npts), by the stable normalized recurrence."""
    th, ph = np.atleast_1d(th), np.atleast_1d(ph)
    x, s = np.cos(th), np.sin(th)
    n = th.size
    P = np.zeros((L + 1, L + 1, n))                  # P[l, m] fully normalized, m >= 0, CS phase
    P[0, 0] = np.sqrt(1 / (4 * np.pi))
    for m in range(1, L + 1):
        P[m, m] = -np.sqrt((2 * m + 1) / (2 * m)) * s * P[m - 1, m - 1]
    for m in range(0, L):
        P[m + 1, m] = np.sqrt(2 * m + 3) * x * P[m, m]
    for m in range(0, L + 1):
        for l in range(m + 2, L + 1):
            a = np.sqrt((4 * l * l - 1) / (l * l - m * m))
            b = np.sqrt(((l - 1) ** 2 - m * m) / (4 * (l - 1) ** 2 - 1))
            P[l, m] = a * (x * P[l - 1, m] - b * P[l - 2, m])
    Y = np.zeros(((L + 1) ** 2, n), complex)
    for l in range(L + 1):
        for m in range(0, l + 1):
            v = P[l, m] * np.exp(1j * m * ph)
            Y[l * l + l + m] = v
            if m:
                Y[l * l + l - m] = (-1) ** m * np.conj(v)
    return Y


def ylm_dtheta(L, Y, th, ph):
    """d/dtheta Y_lm = m cot(th) Y_lm + sqrt((l-m)(l+m+1)) exp(-i ph) Y_l,m+1."""
    th, ph = np.atleast_1d(th), np.atleast_1d(ph)
    ell, em = lm_arrays(L)
    out = em[:, None] / np.tan(th)[None, :] * Y
    for a in range(Y.shape[0]):
        l, m = ell[a], em[a]
        if m < l:
            out[a] += np.sqrt((l - m) * (l + m + 1)) * np.exp(-1j * ph) * Y[a + 1]
    return out


def dyad(th, ph):
    e = np.stack([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)], -1)
    et = np.stack([np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)], -1)
    ep = np.stack([-np.sin(ph), np.cos(ph), np.zeros_like(ph)], -1)
    return e, et, ep


def angles(e):
    e = e / np.linalg.norm(e, axis=-1, keepdims=True)
    return np.arccos(np.clip(e[..., 2], -1, 1)), np.arctan2(e[..., 1], e[..., 0])


def sphere_grid(nt, nph):
    x, w = leggauss(nt)
    th = np.arccos(x)
    ph = 2 * np.pi * np.arange(nph) / nph
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    W = np.outer(w, np.full(nph, 2 * np.pi / nph)).ravel()
    th, ph = TH.ravel(), PH.ravel()
    e, et, ep = dyad(th, ph)
    return th, ph, W, e, et, ep


class Sphere:
    """Galerkin calculus on span{Y_lm, l <= L} with an exact quadrature grid."""

    def __init__(self, L, nt=None, nph=None):
        self.L = L
        self.ell, self.em = lm_arrays(L)
        self.n = (L + 1) ** 2
        self.th, self.ph, self.w, self.e, self.et, self.ep = sphere_grid(nt or L + 8, nph or 2 * L + 10)
        self.Y = ylm_all(L, self.th, self.ph)
        self.dY = ylm_dtheta(L, self.Y, self.th, self.ph)
        self.Yw = np.conj(self.Y) * self.w[None, :]

    def analyse(self, f):
        return self.Yw @ f

    def synth(self, c):
        return c @ self.Y

    def mult(self, f):
        return (self.Yw * f[None, :]) @ self.Y.T

    def grad_dot(self, V):
        """(V.grad_S Y_b) on the grid for every b; V has shape (npts, 3), tangent."""
        vt = np.einsum("ki,ki->k", V, self.et)
        vp = np.einsum("ki,ki->k", V, self.ep)
        return self.dY * vt[None, :] + (1j * self.em[:, None] * self.Y) * (vp / np.sin(self.th))[None, :]

    def drift(self, V):
        return self.Yw @ self.grad_dot(V).T

    def proj(self, lmax):
        return np.diag((self.ell <= lmax).astype(float))


def aberrate(e, v):
    """Photon direction e (normal frame) seen from a frame moving with velocity v: (e', D)."""
    v = np.asarray(v, float)
    sp = np.linalg.norm(v)
    if sp == 0:
        return e.copy(), np.ones(e.shape[0])
    g = 1 / np.sqrt(1 - sp * sp)
    vh = v / sp
    ve = e @ v
    Ep = g * (1 - ve)                                  # E'/E
    kp = e + ((g - 1) * (e @ vh))[:, None] * vh[None, :] - g * v[None, :]
    return kp / Ep[:, None], 1 / Ep


def unaberrate(ep, v):
    """Inverse of aberrate: direction in the moving frame back to the normal frame."""
    e, Dinv = aberrate(ep, -np.asarray(v, float))
    return e, Dinv


def lorentz(v):
    """4x4 boost taking normal-frame components to the frame moving with velocity v."""
    v = np.asarray(v, float)
    sp = np.linalg.norm(v)
    Lm = np.eye(4)
    if sp == 0:
        return Lm
    g = 1 / np.sqrt(1 - sp * sp)
    vh = v / sp
    Lm[0, 0] = g
    Lm[0, 1:] = -g * v
    Lm[1:, 0] = -g * v
    Lm[1:, 1:] += (g - 1) * np.outer(vh, vh)
    return Lm
