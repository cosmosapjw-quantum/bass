"""L1 and L2. Line-of-sight (LoS) integral on a sheared, time-dependent Bianchi I background,
untilted and with tilted electrons (dossier Volume XII, Sections 2-5).

Model (orthonormal normal frame, t proper time): A_i(t) = (1+t) exp(s_i t/(1+t)),
sigma_i = s_i/(1+t)^2, wave vector k_i = q_i/A_i, Thomson rate nu(t) with a recombination drop.
Comoving bolometric brightness J = a^4 I of a plane-wave block exp(i q.x) F(t, e) obeys
    dF/dt = -i (k.e) F - V.grad_S F - 4 sigma(e,e) F + C[F],   V = -sigma e + sigma(e,e) e,
with C = nu (-F + P0 F + P2 F/10) for electrons at rest in the normal frame and the exact
boosted kernel C = nu (D^3 G'[D^-4 F](e') - gamma (1 - v.e) F) for electrons moving with v.
Claims
 (a) FLRW limit: the adjoint radial functions of the block equal sqrt(2l+1) (-i)^l j_l(k dt);
 (b) the LoS integral reproduces the full hierarchy: rays (characteristics, Q evaluator) and
     the adjoint propagator (generalized radial functions, H evaluator) with sources of rank <= 2;
 (c) separate universe: the response to the shear amplitude is the LoS integral of a source of
     all ranks, -dsigma.(V.grad_S + 4 e e) J_bar, built from the anisotropic background;
 (d) tilt (v = 0.3): the boosted isotropic field D^4 is collision-free; the LoS with the
     direction-dependent extinction nu gamma (1 - v.e) and the boosted rank-2 source reproduces
     the full hierarchy in both evaluators.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import expm_multiply
from scipy.special import spherical_jn

from r166_common import Sphere, aberrate, angles, sphere_grid, ylm_all, ylm_dtheta

T0, T1 = 0.0, 3.0
S_SHEAR = np.array([0.5, -0.1, -0.4])
Q = np.array([1.2, -0.7, 0.9])
NU0, TR, WR, NUF = 15.0, 0.8, 0.12, 0.05
VEL = 0.3 * np.array([0.3, 0.5, 0.8]) / np.linalg.norm([0.3, 0.5, 0.8])
RTOL, ATOL = 1e-11, 1e-14
OBS = [(0, 0), (1, -1), (2, 1), (3, 0), (5, -3), (7, 2), (9, 4), (12, 0)]
LCMP = 12

A = lambda t, s=S_SHEAR: (1 + t) * np.exp(s * t / (1 + t))
sig = lambda t, s=S_SHEAR: s / (1 + t) ** 2
kvec = lambda t, s=S_SHEAR, q=Q: q / A(t, s)
nu = lambda t: NU0 * 0.5 * (1 - np.tanh((t - TR) / WR)) + NUF
CW = np.array([1, 0, 0, 0, 0.1, 0.1, 0.1, 0.1, 0.1])          # rest-frame gain on l <= 2


def operators(L):
    S = Sphere(L)
    e = S.e
    E = [S.mult(e[:, i]) for i in range(3)]
    Sh = []
    for i in range(3):
        V = -e[:, i:i + 1] * np.eye(3)[i][None, :] + (e[:, i] ** 2)[:, None] * e
        Sh.append(S.drift(V) + 4 * S.mult(e[:, i] ** 2))
    G = np.diag(np.where(S.ell == 0, 1.0, np.where(S.ell == 2, 0.1, 0.0)))
    return S, E, Sh, G


def tilt_ops(S, v):
    ep, D = aberrate(S.e, v)
    th, ph = angles(ep)
    Yp = ylm_all(2, th, ph)                                        # Y_a'(e'(e)), l' <= 2
    Bin = (np.conj(Yp) * (S.w * D ** -2)[None, :]) @ S.Y.T          # rest multipoles of D^-4 F
    Bsrc = (S.Yw * (D ** 3)[None, :]) @ Yp.T                         # D^3 sum s' Y(e') -> Y_lm(e)
    g = 1 / np.sqrt(1 - v @ v)
    Loss = S.mult(g * (1 - S.e @ v))
    return Bin, Bsrc, Loss


def Mfun(E, Sh, Coll, s=S_SHEAR, q=Q, stream=True):
    def M(t):
        out = nu(t) * Coll - sum(sig(t, s)[i] * Sh[i] for i in range(3))
        if stream:
            out = out - 1j * sum(kvec(t, s, q)[i] * E[i] for i in range(3))
        return out
    return M


def hierarchy(M, y0):
    return solve_ivp(lambda t, y: M(t) @ y, (T0, T1), y0.astype(complex), method="DOP853",
                     rtol=RTOL, atol=ATOL, dense_output=True)


def rays(src, alpha, F0fun, q=Q, s=S_SHEAR, nt=24, nph=48):
    """Characteristic (Q) evaluator of the LoS integral at the observer x = 0, t = T1."""
    th, ph, w, eo, _, _ = sphere_grid(nt, nph)
    n = len(w)

    def rhs(t, y):
        e = y[:3 * n].reshape(n, 3)
        x = y[3 * n:6 * n].reshape(n, 3)
        lnw = y[6 * n:7 * n]
        sg = sig(t, s)
        see = (e * e) @ sg
        V = -e * sg[None, :] + see[:, None] * e
        xd = e / A(t, s)[None, :]
        kap = 4 * see + alpha(t, e)
        j = src(t, e) * np.exp(1j * (x @ q)) * np.exp(lnw)
        return np.concatenate([V.ravel(), xd.ravel(), kap, -j.real, -j.imag])

    y0 = np.concatenate([eo.ravel(), np.zeros(3 * n), np.zeros(n), np.zeros(2 * n)])
    sol = solve_ivp(rhs, (T1, T0), y0, method="DOP853", rtol=RTOL, atol=1e-13)
    y = sol.y[:, -1]
    e0 = y[:3 * n].reshape(n, 3)
    x0 = y[3 * n:6 * n].reshape(n, 3)
    J = y[7 * n:8 * n] + 1j * y[8 * n:9 * n] + np.exp(y[6 * n:7 * n]) * np.exp(1j * (x0 @ q)) * F0fun(e0)
    tho, pho = angles(eo)
    Yo = ylm_all(LCMP, tho, pho)
    return (np.conj(Yo) * w[None, :]) @ J


def adjoint(Mfree, gain, F0, S):
    """Adjoint (H) evaluator: W(T1) = e_a, dW/dt = -Mfree^H W, a = W(T0)^H F0 + int W^H g dt."""
    idx = [l * l + l + m for l, m in OBS]
    W0 = np.zeros((S.n, len(idx)), complex)
    W0[idx, range(len(idx))] = 1
    nobs = len(idx)

    def rhs(t, y):
        W = y[:S.n * nobs].reshape(S.n, nobs)
        dW = -Mfree(t).conj().T @ W
        return np.concatenate([dW.ravel(), -(W.conj().T @ gain(t))])

    sol = solve_ivp(rhs, (T1, T0), np.concatenate([W0.ravel(), np.zeros(nobs, complex)]),
                    method="DOP853", rtol=RTOL, atol=ATOL)
    y = sol.y[:, -1]
    W = y[:S.n * nobs].reshape(S.n, nobs)
    return W.conj().T @ F0 + y[S.n * nobs:]



def main():
    global L
    ok = True
    t_start = time.time()
    # ---------------------------------------------------------------- (a) FLRW limit
    S, E, Sh, G = operators(24)
    k = 2.0
    for dt in (0.5, 1.5, 3.0):
        rad = []
        for l in range(9):
            e_l = np.zeros(S.n, complex)
            e_l[l * l + l] = 1
            Wl = expm_multiply(1j * k * dt * E[2].conj().T, e_l)          # U(dt)^H e_l, U = exp(-i k dt e_z)
            rad.append(np.conj(Wl[0]))
        pred = np.array([np.sqrt(2 * l + 1) * (-1j) ** l * spherical_jn(l, k * dt) for l in range(9)])
        err = np.max(np.abs(np.array(rad) - pred))
        print(f"(a) FLRW radial functions, k dt = {k * dt:.1f}: max |W_00 - sqrt(2l+1)(-i)^l j_l| (l <= 8) = {err:.1e}")
        ok &= err < 1e-12

    # ---------------------------------------------------------------- (b) untilted, sheared
    F0 = np.zeros(S.n, complex)
    F0[[0, 2, 7]] = [1.0, 0.3, 0.2]
    F0fun = lambda e: (F0[:9] @ ylm_all(2, *angles(e)))
    Coll = -np.eye(S.n) + G
    ref = hierarchy(Mfun(E, Sh, Coll), F0)
    aref = ref.y[:, -1][:(LCMP + 1) ** 2]
    S32, E32, Sh32, G32 = operators(32)
    F0b = np.zeros(S32.n, complex)
    F0b[[0, 2, 7]] = [1.0, 0.3, 0.2]
    ref32 = hierarchy(Mfun(E32, Sh32, -np.eye(S32.n) + G32), F0b)
    conv = np.max(np.abs(ref32.y[:, -1][:(LCMP + 1) ** 2] - aref)) / np.max(np.abs(aref))
    src = lambda t, e: nu(t) * ((CW * ref.sol(t)[:9]) @ ylm_all(2, *angles(e)))
    aQ = rays(src, lambda t, e: nu(t) * np.ones(len(e)), F0fun)
    errQ = np.max(np.abs(aQ - aref)) / np.max(np.abs(aref))
    Mfree = Mfun(E, Sh, -np.eye(S.n))
    aH = adjoint(Mfree, lambda t: nu(t) * (G @ ref.sol(t)), F0, S)
    idx = [l * l + l + m for l, m in OBS]
    errH = np.max(np.abs(aH - ref.y[idx, -1])) / np.max(np.abs(ref.y[idx, -1]))
    print(f"(b) untilted: hierarchy L = 24 vs 32 (l <= {LCMP}) {conv:.1e}; rays (Q) vs hierarchy {errQ:.1e}; "
          f"adjoint (H) vs hierarchy {errH:.1e}; |a_l| = {np.round([np.linalg.norm(aref[l*l:(l+1)**2]) for l in range(0, 13, 3)], 4)}")
    ok &= conv < 1e-8 and errQ < 1e-8 and errH < 1e-8

    # ---------------------------------------------------------------- (c) separate universe, all-rank source
    M0 = lambda s: Mfun(E, Sh, Coll, s=s, stream=False)
    Jb0 = np.zeros(S.n, complex)
    Jb0[0] = np.sqrt(4 * np.pi)                                          # isotropic J = 1
    bg = hierarchy(M0(S_SHEAR), Jb0)
    eps = 1e-4
    fd = (hierarchy(M0(S_SHEAR * (1 + eps)), Jb0).y[:, -1] - hierarchy(M0(S_SHEAR * (1 - eps)), Jb0).y[:, -1]) / (2 * eps)
    Msrc = lambda t: -sum(sig(t)[i] * Sh[i] for i in range(3))
    lin = solve_ivp(lambda t, y: M0(S_SHEAR)(t) @ y + Msrc(t) @ bg.sol(t), (T0, T1), np.zeros(S.n, complex),
                    method="DOP853", rtol=RTOL, atol=ATOL, dense_output=True)
    err_fd = np.max(np.abs(lin.y[:, -1] - fd)) / np.max(np.abs(fd))
    anis = np.linalg.norm(bg.y[4:, -1]) / np.abs(bg.y[0, -1])
    L = S.L


    def src_all(t, e):
        th, ph = angles(e)
        Y = ylm_all(L, th, ph)
        dY = ylm_dtheta(L, Y, th, ph)
        c = bg.sol(t)
        Jb, dth = c @ Y, c @ dY
        dph = c @ (1j * S.em[:, None] * Y)
        et = np.stack([np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)], -1)
        epv = np.stack([-np.sin(ph), np.cos(ph), np.zeros_like(ph)], -1)
        sg = sig(t)
        out = np.zeros(len(e), complex)
        for i in range(3):
            V = -e[:, i:i + 1] * np.eye(3)[i][None, :] + (e[:, i] ** 2)[:, None] * e
            grad = np.einsum("ki,ki->k", V, et) * dth + np.einsum("ki,ki->k", V, epv) / np.sin(th) * dph
            out -= sg[i] * (grad + 4 * e[:, i] ** 2 * Jb)
        return out + nu(t) * ((CW * lin.sol(t)[:9]) @ Y[:9])


    aQc = rays(src_all, lambda t, e: nu(t) * np.ones(len(e)), lambda e: np.zeros(len(e)), q=np.zeros(3))
    errQc = np.max(np.abs(aQc - lin.y[:(LCMP + 1) ** 2, -1])) / np.max(np.abs(lin.y[:(LCMP + 1) ** 2, -1]))
    s1 = Msrc(1.0) @ bg.sol(1.0)
    nonlow = np.linalg.norm(s1[9:]) / np.linalg.norm(s1)
    # an FLRW-style line of sight keeps only the source ranks <= 2; measure what that misses
    P2 = S.proj(2)
    lin2 = solve_ivp(lambda t, y: M0(S_SHEAR)(t) @ y + P2 @ (Msrc(t) @ bg.sol(t)), (T0, T1), np.zeros(S.n, complex),
                     method="DOP853", rtol=RTOL, atol=ATOL)
    miss = np.max(np.abs(lin2.y[:(LCMP + 1) ** 2, -1] - lin.y[:(LCMP + 1) ** 2, -1])) / np.max(np.abs(lin.y[:(LCMP + 1) ** 2, -1]))
    print(f"(c) separate universe: background anisotropy |J_l>=2|/|J_0| = {anis:.2f}; source share above l = 2 at t = 1: "
          f"{nonlow:.2f}; linear response vs finite difference {err_fd:.1e}; LoS rays with the all-rank source {errQc:.1e}; "
          f"source truncated to l <= 2 misses {miss:.1e}")
    ok &= err_fd < 1e-7 and errQc < 1e-8 and nonlow > 0.03 and miss > 1e-3

    # ---------------------------------------------------------------- (d) tilted electrons, exact boosted kernel
    Bin, Bsrc, Loss = tilt_ops(S, VEL)
    Ctil = -Loss + Bsrc @ np.diag(CW) @ Bin
    ep_, Dg = aberrate(S.e, VEL)
    Jeq = S.analyse(Dg ** 4)
    res_eq = np.linalg.norm(Ctil @ Jeq) / np.linalg.norm(Loss @ Jeq)
    reft = hierarchy(Mfun(E, Sh, Ctil), F0)
    areft = reft.y[:, -1][:(LCMP + 1) ** 2]
    gam = 1 / np.sqrt(1 - VEL @ VEL)


    def src_t(t, e):
        epd, D = aberrate(e, VEL)
        sp = Bin @ reft.sol(t)
        return nu(t) * D ** 3 * ((CW * sp) @ ylm_all(2, *angles(epd)))


    aQt = rays(src_t, lambda t, e: nu(t) * gam * (1 - e @ VEL), F0fun)
    errQt = np.max(np.abs(aQt - areft)) / np.max(np.abs(areft))
    aHt = adjoint(Mfun(E, Sh, -Loss), lambda t: nu(t) * (Bsrc @ (CW * (Bin @ reft.sol(t)))), F0, S)
    errHt = np.max(np.abs(aHt - reft.y[idx, -1])) / np.max(np.abs(reft.y[idx, -1]))
    shift = np.max(np.abs(areft - aref)) / np.max(np.abs(aref))
    print(f"(d) tilt v = {np.linalg.norm(VEL):.1f}: boosted equilibrium residual {res_eq:.1e}; rays (Q) vs hierarchy {errQt:.1e}; "
          f"adjoint (H) vs hierarchy {errHt:.1e}; change of the sky against untilted {shift:.2f}")
    ok &= res_eq < 1e-10 and errQt < 1e-8 and errHt < 1e-8 and shift > 1e-2
    print(f"time {time.time() - t_start:.1f} s")
    print("L1-L2", "PASS" if ok else "FAIL")
    if not (ok):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
