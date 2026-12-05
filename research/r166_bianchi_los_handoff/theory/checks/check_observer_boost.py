"""L3. Exact observer boost of the bolometric sky and the composition of boosts (dossier
Volume XII, Section 6).

An observer moving with velocity w relative to the normal frame sees the photon direction e_o
(normal-frame direction e_n) with J_obs(e_o) = D_o^4 J_n(e_n), D_o = E_o/E_n. Claims
 (a) first order in w (w along z, m = 0): the kernel K = <Y_l'0 | D_o^4 Y_l0(e_n(.))> satisfies
     K_(l+1,l) = -w (l+1)(l+4)/sqrt((2l+1)(2l+3)), K_(l-1,l) = w l(l-3)/sqrt((2l+1)(2l-1)),
     the k = 4 case of the rank-mixing amplitude of Volume X, Proposition 3.4;
 (b) exact at any w: an isotropic J_n = 1 gives the monopole gamma^2 (1 + w^2/3) and the
     energy flux (1/4 pi) int e_o J_obs = -(4/3) gamma^2 w;
 (c) composition: two boosts equal one boost followed by a spatial (Wigner) rotation, as 4x4
     matrices and pointwise on directions and Doppler factors; collinear boosts compose with
     the relativistic addition of velocities and no rotation. Tilt (normal frame to electron
     frame) and observation (normal frame to observer) therefore compose without a preferred
     frame.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np

from r166_common import aberrate, angles, lorentz, sphere_grid, unaberrate, ylm_all

ok = True
# ---- (a) first-order kernel, m = 0
L = 12
th, ph, w, eo, _, _ = sphere_grid(40, 8)
wv = 1e-5
en, Do = unaberrate(eo, np.array([0, 0, wv]))
Yo = ylm_all(L, th, ph)
Yn = ylm_all(L, *angles(en))
K = (np.conj(Yo) * (w * Do ** 4)[None, :]) @ Yn.T
worst = 0.0
for l in range(1, L):
    a, up, dn = l * l + l, (l + 1) ** 2 + (l + 1), (l - 1) ** 2 + (l - 1)
    pu = -(l + 1) * (l + 4) / np.sqrt((2 * l + 1) * (2 * l + 3))
    pd = l * (l - 3) / np.sqrt((2 * l + 1) * (2 * l - 1))
    worst = max(worst, abs(K[up, a].real / wv - pu), abs(K[dn, a].real / wv - pd))
print(f"(a) first-order kernel, l <= {L - 1}: max |dK/dw - formula| = {worst:.1e}")
ok &= worst < 1e-4

# ---- (b) exact monopole and flux of a boosted isotropic sky
for wmag in (0.3, 0.6, 0.9):
    wvec = wmag * np.array([0.6, -0.48, 0.64])
    th2, ph2, w2, eo2, _, _ = sphere_grid(400, 64)
    _, Do2 = unaberrate(eo2, wvec)
    g = 1 / np.sqrt(1 - wmag ** 2)
    mono = np.sum(w2 * Do2 ** 4) / (4 * np.pi)
    flux = (w2 * Do2 ** 4) @ eo2 / (4 * np.pi)
    em = abs(mono / (g * g * (1 + wmag ** 2 / 3)) - 1)
    ef = np.linalg.norm(flux + 4 / 3 * g * g * wvec) / (4 / 3 * g * g * wmag)
    print(f"(b) |w| = {wmag}: monopole / gamma^2 (1 + w^2/3) - 1 = {em:.1e}; flux + (4/3) gamma^2 w: {ef:.1e}")
    ok &= em < 1e-10 and ef < 1e-10

# ---- (c) composition of boosts
rng = np.random.default_rng(3)
e = rng.normal(size=(500, 3))
e /= np.linalg.norm(e, axis=1, keepdims=True)
for w1, w2, label in [(np.array([0, 0, 0.5]), np.array([0, 0, 0.4]), "collinear"),
                      (np.array([0.5, 0, 0]), np.array([0, 0.6, 0]), "orthogonal"),
                      (np.array([0.2, -0.4, 0.3]), np.array([-0.5, 0.1, 0.45]), "generic")]:
    Lt = lorentz(w2) @ lorentz(w1)
    u = np.linalg.solve(Lt, np.array([1.0, 0, 0, 0]))          # 4-velocity of frame 2 in the normal frame
    w12 = u[1:] / u[0]
    R = Lt @ np.linalg.inv(lorentz(w12))
    rot_err = max(abs(R[0, 0] - 1), np.max(np.abs(R[0, 1:])), np.max(np.abs(R[1:, 0])),
                  np.max(np.abs(R[1:, 1:] @ R[1:, 1:].T - np.eye(3))))
    angle = np.degrees(np.arccos(np.clip((np.trace(R[1:, 1:]) - 1) / 2, -1, 1)))
    e1, D1 = aberrate(e, w1)
    e2, D2 = aberrate(e1, w2)
    e12, D12 = aberrate(e, w12)
    pt = max(np.max(np.abs(e2 - e12 @ R[1:, 1:].T)), np.max(np.abs(D1 * D2 - D12)))
    print(f"(c) {label}: Lambda2 Lambda1 = R Lambda(w12) to {rot_err:.1e}; Wigner angle {angle:.3f} deg; "
          f"pointwise directions and Doppler factors {pt:.1e}")
    ok &= rot_err < 1e-12 and pt < 1e-12
    if label == "collinear":
        add = (0.5 + 0.4) / (1 + 0.5 * 0.4)
        ok &= abs(angle) < 1e-6 and abs(np.linalg.norm(w12) - add) < 1e-14
    else:
        ok &= angle > 1.0
print("L3", "PASS" if ok else "FAIL")
if not (ok):
    raise SystemExit(1)
