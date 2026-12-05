"""H3. Free streaming in a representation block and the generalized kappa_l hierarchy
(Volume XI, Propositions 4.1 and 4.2).

In a block the spatial part of the photon transport (the geodesic spray of the slice) acts on
V_pi (x) L^2(S^2) as
    S_pi = sum_b e_b (dpi(e_b) + a_b) + V(e) . grad_S,     V(e) = -Gam(e, e)   (Volume X, Prop. 3.1).
Claims
 (a) S_pi is skew-adjoint for every unitary pi: the modular shift a_b cancels the sphere
     divergence -2 a.e of the drift; without it S + S^dagger = -2 a.e (class B);
 (b) FLRW: for round IX (closed, K = c^2/4) the Lanczos recursion of i S_j from psi (x) 1 has the
     coefficients beta_l = sqrt(k^2 - (l^2 - 1) K) l / sqrt(4 l^2 - 1), k^2 = c^2 j(j+1); it stops at
     l = 2j + 1, and every Lanczos vector has the single direction rank l: this is the closed-FLRW
     multipole hierarchy with kappa factors;
 (c) anisotropic IX: the same recursion defines generalized kappa_l, but the Lanczos vectors mix
     direction ranks; the admixture vanishes with the anisotropy.
Direction functions are polynomials restricted to S^2 (exact quadrature).
"""
import os
import sys
import numpy as np
from scipy.linalg import expm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r165_common import C_milnor, C_semidirect, a_vector, koszul, sphere_grid, spin_matrices  # noqa: E402


def drift(Gam, E):
    return -np.einsum("abg,nb,ng->na", Gam, E, E)


# ---------------------------------------------------------------- (a) class B skew-adjointness
_, _, Wsph, Esph = sphere_grid(16, 32)
Ew, Ee = Wsph.ravel(), Esph.reshape(-1, 3)
tt = np.linspace(-9, 9, 3601)
dt = tt[1] - tt[0]


def f1(t):
    g = np.exp(-(t - 0.2) ** 2) * np.exp(0.3j * t)
    return g * (1 + 0.5 * t), g * (0.5 + (1 + 0.5 * t) * (-2 * (t - 0.2) + 0.3j))


def f2(t):
    g = np.exp(-(t + 0.1) ** 2 / 1.5) * np.exp(-0.4j * t)
    return g * (0.7 - 0.2 * t), g * (-0.2 + (0.7 - 0.2 * t) * (-2 * (t + 0.1) / 1.5 - 0.4j))


def P1(E):
    x, y, z = E.T
    return 1 + 0.3 * x - 0.5 * y * z + 0.2 * z * z, np.stack([0.3 + 0 * x, -0.5 * z, -0.5 * y + 0.4 * z], 1)


def P2(E):
    x, y, z = E.T
    return (0.4 - 0.6 * x * y + 0.3 * z + 0.25 * x * x * z,
            np.stack([-0.6 * y + 0.5 * x * z, -0.6 * x + 0 * y, 0.3 + 0.25 * x * x], 1))


def apply_S(fun, P, M, q, a2):
    """S acting on fun(t) P(e); returns array (len(tt), npts)."""
    C = C_semidirect(M)
    V = drift(koszul(C), Ee)
    phi, dphi = fun(tt)
    Pv, Pg = P(Ee)
    w = np.array([expm(t * M.T) @ q for t in tt])
    out = (1j * (w[:, 0:1] * Ee[None, :, 0] + w[:, 1:2] * Ee[None, :, 1])) * phi[:, None] * Pv[None]
    out += Ee[None, :, 2] * (dphi + a2 * phi)[:, None] * Pv[None]
    out += phi[:, None] * np.einsum("na,na->n", V, Pg)[None]
    return out


def inner(A, B):
    return dt * np.sum(np.conj(A) * B * Ew[None])


ok = True
q = np.array([0.7, -0.4])
for name, M in {"II": np.array([[0.0, 1.0], [0.0, 0.0]]), "VI_0": np.array([[0.3, 1.2], [0.9, -0.3]]),
                "III": np.array([[1.0, 0.5], [0.0, 0.0]]), "IV": np.array([[1.0, 1.0], [0.0, 1.0]]),
                "V": np.eye(2), "VI_h": np.array([[1.3, 0.4], [0.2, -0.5]]),
                "VII_h": np.array([[0.6, -1.0], [0.7, 0.4]])}.items():
    a2 = a_vector(C_semidirect(M))[2]
    Phi = f1(tt)[0][:, None] * P1(Ee)[0][None]
    Psi = f2(tt)[0][:, None] * P2(Ee)[0][None]
    res = {}
    for label, aa in (("twisted", a2), ("untwisted", 0.0)):
        SPsi, SPhi = apply_S(f2, P2, M, q, aa), apply_S(f1, P1, M, q, aa)
        res[label] = abs(inner(Phi, SPsi) + inner(SPhi, Psi)) / abs(inner(Phi, SPsi))
    print(f"(a) {name:6s} a = {a2:+.2f}: |<Phi,S Psi> + <S Phi,Psi>| / |<Phi,S Psi>| = "
          f"{res['twisted']:.1e} (twisted), {res['untwisted']:.1e} (untwisted)")
    ok &= res["twisted"] < 1e-10 and (abs(a2) < 1e-14 or res["untwisted"] > 1e-3)

# ---------------------------------------------------------------- polynomial functions on S^2
Lp = 9
ex = sorted([(i, j, k) for k in (0, 1) for i in range(Lp + 1) for j in range(Lp + 1) if i + j + k <= Lp],
            key=lambda e: sum(e))
_, _, Wq, Eq = sphere_grid(Lp + 4, 2 * Lp + 7)
wq, X = Wq.ravel(), Eq.reshape(-1, 3)


def mono(E):
    x, y, z = E.T
    pw = lambda b, n: b ** n if n > 0 else np.ones_like(b)
    vals = np.stack([pw(x, i) * pw(y, j) * pw(z, k) for (i, j, k) in ex], 1)
    gx = np.stack([i * pw(x, i - 1) * pw(y, j) * pw(z, k) if i else 0 * x for (i, j, k) in ex], 1)
    gy = np.stack([j * pw(x, i) * pw(y, j - 1) * pw(z, k) if j else 0 * x for (i, j, k) in ex], 1)
    gz = np.stack([k * pw(x, i) * pw(y, j) * pw(z, k - 1) if k else 0 * x for (i, j, k) in ex], 1)
    lap = np.stack([(i * (i - 1) * pw(x, i - 2) * pw(y, j) * pw(z, k) if i > 1 else 0 * x)
                    + (j * (j - 1) * pw(x, i) * pw(y, j - 2) * pw(z, k) if j > 1 else 0 * x)
                    - (i + j + k) * (i + j + k + 1) * pw(x, i) * pw(y, j) * pw(z, k)
                    for (i, j, k) in ex], 1)
    return vals, np.stack([gx, gy, gz], -1), lap


V0, G0, L0 = mono(X)
_, Rq = np.linalg.qr(np.sqrt(wq)[:, None] * V0)
Cm = np.linalg.inv(Rq)
F, GF, LF = V0 @ Cm, np.einsum("nma,mk->nka", G0, Cm), L0 @ Cm
gram = lambda A, B: (A * wq[:, None]).T @ B
Mult = [gram(F, X[:, a:a + 1] * F) for a in range(3)]
Lam = gram(F, LF)
lam_eig, lam_vec = np.linalg.eigh(0.5 * (Lam + Lam.T))
ell_of = np.rint((-1 + np.sqrt(1 - 4 * lam_eig)) / 2).astype(int)


def lanczos(c, j, psi, nsteps):
    n = np.array([c[1] * c[2] / c[0], c[2] * c[0] / c[1], c[0] * c[1] / c[2]])
    Gam = koszul(C_milnor(n))
    D = gram(F, np.einsum("na,nka->nk", drift(Gam, X), GF))
    J = spin_matrices(j)
    S = sum(np.kron(-1j * c[b] * J[b], Mult[b]) for b in range(3)) + np.kron(np.eye(int(2 * j + 1)), D)
    A = 1j * S
    nb = F.shape[1]
    v = np.kron(psi, np.eye(nb)[0])
    Q = [v / np.linalg.norm(v)]
    betas, imp = [], []
    for kk in range(nsteps):
        w = A @ Q[-1]
        for qv in Q:
            w = w - (qv.conj() @ w) * qv
        for qv in Q:
            w = w - (qv.conj() @ w) * qv
        b = np.linalg.norm(w)
        betas.append(b)
        if b < 1e-10:
            break
        Q.append(w / b)
        coeff = Q[-1].reshape(int(2 * j + 1), nb) @ lam_vec
        imp.append(np.sqrt(np.sum(np.abs(coeff[:, ell_of != kk + 1]) ** 2)))
    return np.array(betas), np.array(imp), np.max(np.abs(A - A.conj().T))


# ---------------------------------------------------------------- (b) round IX: closed FLRW
j, c0 = 2.0, 1.0
psi = np.zeros(5, complex)
psi[1], psi[3] = 0.6, 0.8j
betas, imp, herm = lanczos(np.full(3, c0), j, psi, 7)
K, k2 = c0 ** 2 / 4, c0 ** 2 * j * (j + 1)
ls = np.arange(1, len(betas) + 1)
pred = np.sqrt(np.clip(k2 - (ls ** 2 - 1) * K, 0, None)) * ls / np.sqrt(4 * ls ** 2 - 1)
print(f"(b) round IX, j = 2: beta_l = {np.round(betas, 10)}")
print(f"    kappa prediction  = {np.round(pred, 10)}; max diff {np.max(np.abs(betas - pred)):.1e};"
      f" rank impurity {np.max(imp) if len(imp) else 0:.1e}; i S Hermitian to {herm:.1e}")
ok &= np.max(np.abs(betas - pred)) < 1e-10 and len(betas) == 5 and betas[-1] < 1e-10 and np.max(imp) < 1e-9

# ---------------------------------------------------------------- (c) anisotropic IX
for eps in (0.1, 0.05):
    c = np.array([1 - eps, 1.0, 1 + 1.5 * eps])
    J = spin_matrices(j)
    Hj = sum(c[b] ** 2 * J[b] @ J[b] for b in range(3))
    ev, evec = np.linalg.eigh(Hj)
    betas, imp, _ = lanczos(c, j, evec[:, 0], 6)
    print(f"(c) eps = {eps}: k^2 = {ev[0]:.5f}; beta = {np.round(betas, 5)}; rank impurity = {np.round(imp, 5)}")
    if eps == 0.1:
        imp_big, beta_big = imp.copy(), betas.copy()
    else:
        ratio = imp_big[2:4] / imp[2:4]
        bratio = beta_big[4] / betas[4]
# ranks 1 and 2 stay pure (the trace part of S q1 is k^2/3 q0 for an eigenvector psi); the first
# admixture enters at l = 3 through the trace-free Ricci term of (P3) in H2. Only l <= 2j is
# comparable with FLRW; beta_(2j+1), zero in the round case, is the broken termination.
print(f"(c) eps 0.1 -> 0.05: impurity ratio (l = 3, 4) {np.round(ratio, 3)}; "
      f"beta_(2j+1) ratio {bratio:.3f}")
ok &= np.max(imp_big[:2]) < 1e-10 and np.all(imp_big[2:4] > 1e-3) and np.all((ratio > 1.6) & (ratio < 3.5)) \
    and 1.6 < bratio < 2.5
print("H3", "PASS" if ok else "FAIL")
if not (ok):
    raise SystemExit(1)
