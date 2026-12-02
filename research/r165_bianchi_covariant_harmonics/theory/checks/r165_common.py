"""Shared machinery for the R165 checks (dossier Volume XI).

Frame conventions follow Volumes I, VIII and IX. An orthonormal left-invariant frame e_a has
[e_a, e_b] = sum_g C[g, a, b] e_g. Class A in a Milnor frame: C[g, a, b] = eps_abg n_g.
Semidirect families R^2 x_M R: frame indices 0, 1 span the abelian ideal and 2 is the
generator, [e_2, e_k] = sum_l M[l, k] e_l. Bianchi VIII follows Volume VIII: e_a = c_a L_a with
[L1, L2] = L3, [L2, L3] = -L1, [L3, L1] = L2, L1 compact, so n = (-c2 c3/c1, c3 c1/c2, c1 c2/c3).
"""
import itertools
import numpy as np

EPS = np.zeros((3, 3, 3))
for _i, _j, _k in itertools.permutations(range(3)):
    EPS[_i, _j, _k] = np.linalg.det(np.eye(3)[[_i, _j, _k]])


def gl(a, b, n):
    """Gauss-Legendre nodes and weights on [a, b]."""
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


def C_milnor(n):
    """Class A Milnor frame: [e1, e2] = n3 e3 and cyclic."""
    C = np.zeros((3, 3, 3))
    for a, b, g in itertools.product(range(3), repeat=3):
        C[g, a, b] = EPS[a, b, g] * n[g]
    return C


def C_semidirect(M):
    """R^2 x_M R with ideal (e0, e1) and generator e2."""
    C = np.zeros((3, 3, 3))
    for k in range(2):
        for l in range(2):
            C[l, 2, k] = M[l, k]
            C[l, k, 2] = -M[l, k]
    return C


def a_vector(C):
    """a_a = (1/2) tr ad(e_a); Volume VIII Lemma viii:lem:modular gives delta(e_a) = -2 a_a."""
    return 0.5 * np.einsum("bab->a", C)


def koszul(C):
    """Gam[a, b, g] = <e_a, nabla_{e_g} e_b> for an orthonormal frame with constant C."""
    return 0.5 * (np.einsum("agb->abg", C) - np.einsum("gba->abg", C)
                  + np.einsum("bag->abg", C))


def ricci(C):
    """Ricci tensor of the left-invariant metric, frame components."""
    G = koszul(C)
    Gm = [G[:, :, g] for g in range(3)]
    Ric = np.zeros((3, 3))
    for x in range(3):
        for y in range(3):
            Rxy = Gm[x] @ Gm[y] - Gm[y] @ Gm[x] - sum(C[w, x, y] * Gm[w] for w in range(3))
            Ric[y, :] += Rxy[x, :]
    return Ric


def heat_coeffs(C):
    """a1, a2 of the heat-kernel diagonal (4 pi s)^(-3/2) (1 + a1 s + a2 s^2 + ...) of a
    homogeneous three-metric: a1 = R/6, a2 = |Ric|^2/60 + R^2/120 (no gradient terms)."""
    Ric = ricci(C)
    R = np.trace(Ric)
    return R / 6, np.sum(Ric * Ric) / 60 + R * R / 120


def fit_heat(ss, h, degree=5):
    """Coefficients A_0..A_degree of (4 pi s)^(3/2) h(s) = sum_k A_k s^k (least squares)."""
    f = h * (4 * np.pi * ss) ** 1.5
    A = np.vstack([ss ** k for k in range(degree + 1)]).T
    return np.linalg.lstsq(A, f, rcond=None)[0]


def spin_matrices(j):
    """Hermitian spin matrices (J1, J2, J3) of spin j, basis m = j, ..., -j."""
    ms = np.arange(j, -j - 1, -1)
    Jz = np.diag(ms).astype(complex)
    Jp = np.zeros((len(ms), len(ms)), complex)
    for a, m in enumerate(ms):
        if a > 0:
            Jp[a - 1, a] = np.sqrt((j - m) * (j + m + 1))
    return 0.5 * (Jp + Jp.conj().T), -0.5j * (Jp - Jp.conj().T), Jz


def viii_chain(ms, lam, c):
    """Diagonal and off-diagonal of H = -sum_a c_a^2 dpi(L_a)^2 on one parity chain ms
    (steps of 2) of K-types of a unitary irreducible representation of the universal cover
    of SL(2,R) with Casimir value lam (Volume VIII, Proposition viii:prop:VIII)."""
    c1, c2, c3 = c
    diag = c1 ** 2 * ms ** 2 + 0.5 * (c2 ** 2 + c3 ** 2) * (ms ** 2 - lam)
    al0 = np.sqrt(np.clip(ms[:-1] * (ms[:-1] + 1) - lam, 0, None))
    al1 = np.sqrt(np.clip((ms[:-1] + 1) * (ms[:-1] + 2) - lam, 0, None))
    off = -0.25 * (c2 ** 2 - c3 ** 2) * al0 * al1
    return diag, off


def sphere_grid(nt, nph):
    """Gauss-Legendre in cos(theta) times uniform phi; weights sum to 4 pi."""
    x, w = np.polynomial.legendre.leggauss(nt)
    th = np.arccos(x)
    ph = 2 * np.pi * np.arange(nph) / nph
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    W = np.outer(w, np.full(nph, 2 * np.pi / nph))
    E = np.stack([np.sin(TH) * np.cos(PH), np.sin(TH) * np.sin(PH), np.cos(TH)], -1)
    return TH, PH, W, E
