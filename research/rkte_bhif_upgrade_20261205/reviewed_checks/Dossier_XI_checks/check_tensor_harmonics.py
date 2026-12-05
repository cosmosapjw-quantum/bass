"""H2. Tensor (PSTF) harmonics in a representation block and the curvature shifts of the
harmonic equation (Volume XI, Propositions 3.2 and 3.3).

In a block, a rank-l tensor field is a vector of V_pi (x) (R^3)^l and the covariant derivative is
    (D_c T)_A = (dpi(e_c) + a_c) T_A - sum_i sum_d Gam[d, a_i, c] T_{A: a_i -> d},
with Gam the Levi-Civita connection of the orthonormal frame (Koszul). Claims:
 (P1) -D^b D_b = |a|^2 - sum_b Y_b^2 on every rank, Y_b = D_b - a_b skew-adjoint (rank-l
      harmonic equation, H^(l) >= |a|^2);
 (P2) gradient intertwining (Ricci identity): D^2 (D psi) = D (D^2 psi) + Ric . D psi, so the
      gradient of a scalar harmonic with k^2 is no vector harmonic unless Ric is isotropic;
 (P3) PSTF divergence: D^b (D_<b D_a> psi) = -(2/3) D_a (k^2 - R/2) psi + S_ab D^b psi, with
      S the trace-free Ricci tensor; FLRW (S = 0, R = 6K) gives the kappa_2 factor k^2 - 3K;
 (P4) FLRW limit, rank 2: D^2 D_<a D_b> psi = D_<a D_b> D^2 psi + 6K D_<a D_b> psi (round IX).
Tests: IX blocks (exact matrices, j = 2, anisotropic and round) and class B blocks in the
p-picture (t on a periodic grid, spectral derivative) for IV, VI_h, VII_h. (P2) and (P3) follow
from the frame algebra and hold with or without the modular twist a_c (C^k_ij a_k = 0); the twist
decides whether the block Laplacian is symmetric for the Haar measure and bounded below by
|a|^2, which the class B tests measure with and without it.
"""
import os
import sys
import numpy as np
from scipy.linalg import expm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r165_common import C_milnor, C_semidirect, a_vector, koszul, ricci, spin_matrices  # noqa: E402


class Block:
    """Representation block; axis 0 of every array is the representation space."""

    def __init__(self, apply_dpi, a):
        self.apply_dpi, self.a = apply_dpi, a

    def X(self, b, arr):
        return self.apply_dpi(b, arr) + self.a[b] * arr


def cov_deriv(T, blk, Gam):
    r = T.ndim - 1
    out = np.stack([blk.X(c, T) for c in range(3)], axis=1)
    for i in range(r):
        tmp = np.tensordot(T, Gam, axes=([1 + i], [0]))
        tmp = np.moveaxis(tmp, -2, 1 + i)
        tmp = np.moveaxis(tmp, -1, 1)
        out = out - tmp
    return out


def lap(T, blk, Gam):
    return np.einsum("nbb...->n...", cov_deriv(cov_deriv(T, blk, Gam), blk, Gam))


def stf2(T):
    S = 0.5 * (T + np.swapaxes(T, 1, 2))
    tr = np.einsum("naa->n", S)
    return S - tr[:, None, None] * np.eye(3)[None] / 3


def residuals(psi, blk, C, sl=slice(None)):
    Gam = koszul(C)
    Ric = ricci(C)
    R = np.trace(Ric)
    S = Ric - R / 3 * np.eye(3)
    a = blk.a
    out = {}
    # (P1) on ranks 0, 1, 2
    worst = 0.0
    T = psi
    for rank in range(3):
        lhs = -lap(T, blk, Gam)
        Y = lambda Z, b: cov_deriv(Z, blk, Gam)[:, b] - a[b] * Z
        rhs = np.dot(a, a) * T - sum(Y(Y(T, b), b) for b in range(3))
        worst = max(worst, np.max(np.abs((lhs - rhs)[sl])) / np.max(np.abs(lhs[sl])))
        T = cov_deriv(T, blk, Gam)
    out["P1"] = worst
    g = cov_deriv(psi, blk, Gam)
    Lpsi = lap(psi, blk, Gam)
    lhs = lap(g, blk, Gam)
    rhs = cov_deriv(Lpsi, blk, Gam) + np.einsum("ab,nb->na", Ric, g)
    out["P2"] = np.max(np.abs((lhs - rhs)[sl])) / np.max(np.abs(lhs[sl]))
    hess = cov_deriv(g, blk, Gam)
    out["sym"] = np.max(np.abs((hess - np.swapaxes(hess, 1, 2))[sl])) / np.max(np.abs(hess[sl]))
    div = np.einsum("nbba->na", cov_deriv(stf2(hess), blk, Gam))
    rhs = (2 / 3) * cov_deriv(Lpsi, blk, Gam) + (R / 3) * g + np.einsum("ab,nb->na", S, g)
    out["P3"] = np.max(np.abs((div - rhs)[sl])) / np.max(np.abs(div[sl]))
    G2 = stf2(hess)
    shift = lap(G2, blk, Gam) - stf2(cov_deriv(cov_deriv(Lpsi, blk, Gam), blk, Gam))
    out["P4"] = np.max(np.abs((shift - R * G2)[sl])) / np.max(np.abs(shift[sl]))   # R = 6K
    return out


ok = True
rng = np.random.default_rng(165)
# ---- IX blocks
for name, c in {"IX round c=(1,1,1)": np.ones(3), "IX anisotropic c=(0.8,1.1,1.5)": np.array([0.8, 1.1, 1.5])}.items():
    n = np.array([c[1] * c[2] / c[0], c[2] * c[0] / c[1], c[0] * c[1] / c[2]])
    J = spin_matrices(2)
    Dpi = [-1j * c[b] * J[b] for b in range(3)]
    blk = Block(lambda b, arr: np.tensordot(Dpi[b], arr, axes=(1, 0)), np.zeros(3))
    psi = rng.normal(size=5) + 1j * rng.normal(size=5)
    r = residuals(psi, blk, C_milnor(n))
    print(f"{name}: P1 {r['P1']:.1e}  P2 {r['P2']:.1e}  sym {r['sym']:.1e}  P3 {r['P3']:.1e}  "
          f"P4 (6K shift) {r['P4']:.1e}")
    ok &= max(r["P1"], r["P2"], r["sym"], r["P3"]) < 1e-12
    ok &= (r["P4"] < 1e-12) if "round" in name else (r["P4"] > 1e-3)

# ---- class B blocks in the p-picture
L, N = 12.0, 1024
t = -L + 2 * L * np.arange(N) / N
k = 2 * np.pi * np.fft.fftfreq(N, d=2 * L / N)
inner = np.abs(t) < 4
q = np.array([0.7, -0.4])
psi0 = np.exp(-t * t) * (1 + 0.3 * t) * np.exp(0.5j * t)
for name, M in {"IV": np.array([[1.0, 1.0], [0.0, 1.0]]), "VI_h": np.array([[1.3, 0.4], [0.2, -0.5]]),
                "VII_h": np.array([[0.6, -1.0], [0.7, 0.4]])}.items():
    C = C_semidirect(M)
    w = np.array([expm(tt * M.T) @ q for tt in t])            # (N, 2)

    def apply_dpi(b, arr, w=w):
        if b < 2:
            return 1j * w[:, b].reshape((N,) + (1,) * (arr.ndim - 1)) * arr
        return np.fft.ifft(1j * k.reshape((N,) + (1,) * (arr.ndim - 1)) * np.fft.fft(arr, axis=0), axis=0)

    r = residuals(psi0, Block(apply_dpi, a_vector(C)), C, sl=inner)
    # the identities P2, P3 follow from the frame algebra alone and hold for the untwisted
    # substitution too (C^k_ij a_k = 0); the twist decides self-adjointness of the block
    # Laplacian and its bound |a|^2, tested on two vectors with the L^2(dt) inner product
    dtt = 2 * L / N
    phi1 = np.exp(-(t + 0.3) ** 2 / 0.8) * (0.5 - 0.2j * t)
    sa = {}
    for label, aa in (("twisted", a_vector(C)), ("untwisted", np.zeros(3))):
        blk = Block(apply_dpi, aa)
        Gam = koszul(C)
        Lp, Lf = -lap(psi0, blk, Gam), -lap(phi1, blk, Gam)
        x1, x2 = dtt * np.sum(np.conj(phi1) * Lp), dtt * np.sum(np.conj(Lf) * psi0)
        sa[label] = abs(x1 - x2) / abs(x1)
        if label == "twisted":
            bound = np.real(dtt * np.sum(np.conj(psi0) * Lp)) / (dtt * np.sum(np.abs(psi0) ** 2)) \
                - np.dot(aa, aa)
    print(f"{name:6s} (a = {a_vector(C)[2]:.2f} e_2): P1 {r['P1']:.1e}  P2 {r['P2']:.1e}  sym {r['sym']:.1e}"
          f"  P3 {r['P3']:.1e};  Laplacian symmetry {sa['twisted']:.1e} (twisted), {sa['untwisted']:.1e}"
          f" (untwisted);  <H> - |a|^2 = {bound:.3f}")
    ok &= max(r["P1"], r["P2"], r["sym"], r["P3"]) < 1e-9 and sa["twisted"] < 1e-10 \
        and sa["untwisted"] > 1e-3 and bound > 0
print("H2", "PASS" if ok else "FAIL")
if not (ok):
    raise SystemExit(1)
