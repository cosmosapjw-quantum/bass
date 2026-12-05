"""H4. Plancherel normalization of Bianchi IX (SU(2)) checked by the heat-kernel sum rule.

Claim (Volume XI, Proposition 7.2; Volume VIII, Proposition viii:prop:IX). With e_a = c_a L_a,
n = (c2 c3/c1, c3 c1/c2, c1 c2/c3) and the Riemannian volume 16 pi^2/(c1 c2 c3) = 16 pi^2/(n1 n2 n3),

  P(-Delta)(e, e) = c1 c2 c3/(16 pi^2) sum_{j in N/2} (2j+1) tr P(H_j),   H_j = sum_a c_a^2 J_a^2.

Tests
 (a) A0 = 1, A1 = R/6, A2 = |Ric|^2/60 + R^2/120 for round, LRS and anisotropic metrics;
 (b) LRS (c1 = c2 = c): H_j has the symmetric-top spectrum c^2 j(j+1) + (c3^2 - c^2) m^2;
 (c) the integer-j sum with weight 2(2j+1) (the quotient SO(3)) has the same expansion to all
     orders in s: heat coefficients see the local normalization, not the global group; the
     two differ by a term of order exp(-pi^2 r^2/s) only (round radius r).
"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r165_common import C_milnor, heat_coeffs, fit_heat, spin_matrices  # noqa: E402


def ix_heat(c, ss, jmax=None, integer_only=False):
    c = np.asarray(c, float)
    if jmax is None:
        jmax = int(np.sqrt(60 / (ss.min() * c.min() ** 2))) + 6
    h = np.zeros(len(ss))
    for twoj in range(0, 2 * jmax + 1):
        j = twoj / 2
        if integer_only and twoj % 2:
            continue
        J = spin_matrices(j)
        H = sum(c[a] ** 2 * (J[a] @ J[a]) for a in range(3))
        E = np.linalg.eigvalsh(H)
        h += (2 * j + 1) * (2 if integer_only else 1) * np.exp(-np.outer(ss, E)).sum(1)
    return c.prod() / (16 * np.pi ** 2) * h


ok = True
ss = 0.02 * 1.25 ** np.arange(8)
for name, c in {"round c=(1,1,1)": (1.0, 1.0, 1.0), "LRS c=(1,1,1.4)": (1.0, 1.0, 1.4),
                "anisotropic c=(0.8,1.1,1.5)": (0.8, 1.1, 1.5)}.items():
    c = np.array(c)
    n = np.array([c[1] * c[2] / c[0], c[2] * c[0] / c[1], c[0] * c[1] / c[2]])
    a1, a2 = heat_coeffs(C_milnor(n))
    A = fit_heat(ss, ix_heat(c, ss))
    print(f"(a) {name}: A0 {A[0]:.10f}  A1 {A[1]:+.8f} ({a1:+.8f})  A2 {A[2]:+.6f} ({a2:+.6f})")
    ok &= abs(A[0] - 1) < 1e-8 and abs(A[1] - a1) < 1e-6 and abs(A[2] - a2) < 2e-4 * max(1, abs(a2))

# ---- (b) symmetric top
c, c3, worst = 1.0, 1.4, 0.0
for twoj in range(1, 21):
    j = twoj / 2
    J = spin_matrices(j)
    E = np.linalg.eigvalsh(c ** 2 * (J[0] @ J[0] + J[1] @ J[1]) + c3 ** 2 * J[2] @ J[2])
    ms = np.arange(-j, j + 1)
    worst = max(worst, np.max(np.abs(np.sort(E) - np.sort(c ** 2 * j * (j + 1) + (c3 ** 2 - c ** 2) * ms ** 2))))
print(f"(b) LRS symmetric-top spectrum, j <= 10: {worst:.1e}")
ok &= worst < 1e-10

# ---- (c) SU(2) against SO(3)
c = np.array([0.8, 1.1, 1.5])
d = np.max(np.abs(ix_heat(c, ss) / ix_heat(c, ss, integer_only=True) - 1))
s_big = np.array([2.0, 4.0])
dbig = np.abs(ix_heat(c, s_big) / ix_heat(c, s_big, integer_only=True) - 1)
print(f"(c) SU(2)/SO(3) heat traces at s <= {ss.max():.3f}: max ratio - 1 = {d:.1e}; at s = 2, 4: {dbig}")
ok &= d < 1e-12 and np.min(dbig) > 1e-3
print("H4", "PASS" if ok else "FAIL")
if not (ok):
    raise SystemExit(1)
