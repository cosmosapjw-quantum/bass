#!/usr/bin/env python3
"""Reproduce the seven finite identities in BOUNDED_SYMBOLIC_WITNESSES.json.

This is a manufactured mathematical witness, not a native solver test.
Run: python check_witnesses.py
"""
import json
from pathlib import Path
import sympy as s

n, nH, theta, rate = s.symbols("n nH theta rate", positive=True)
xdot = s.simplify(((-theta*n + rate)*nH - n*(-theta*nH))/nH**2)
T, k, Q, npart = s.symbols("T k_B Q n_particles", positive=True)
S, Tdot = s.symbols("S_particles Tdot", real=True)
residual = s.Rational(3, 2)*k*(npart*Tdot + T*(-theta*npart+S))
residual += s.Rational(5, 2)*theta*npart*k*T-Q
solution = s.solve(residual, Tdot)[0]
nu = s.Matrix([[-1,0,0], [1,0,0], [0,-1,0], [0,1,-1], [0,0,1], [1,1,1]])

def moments(energies, counts):
    return (
        sum(counts),
        sum(e*n for e,n in zip(energies,counts)),
        sum(n/e**3 for e,n in zip(energies,counts)),
        sum(n*(e-1)/e**3 for e,n in zip(energies,counts)),
    )

a = moments([s.Rational(2)], [s.Rational(1)])
b = moments([s.Rational(1), s.Rational(3)], [s.Rational(1,2),s.Rational(1,2)])
checks = {
    "fraction_expansion_cancellation": s.simplify(xdot-rate/nH) == 0,
    "thermal_particle_term": s.simplify(solution-(2*Q/(3*k*npart)-2*theta*T/3-T*S/npart)) == 0,
    "H_nuclei": s.Matrix([[1,1,0,0,0,0]])*nu == s.zeros(1,3),
    "He_nuclei": s.Matrix([[0,0,1,1,1,0]])*nu == s.zeros(1,3),
    "charge": s.Matrix([[0,1,0,1,2,-1]])*nu == s.zeros(1,3),
    "same_N_U": a[:2] == b[:2],
    "different_receivers": a[2] != b[2] and a[3] != b[3],
}
recorded = json.loads(Path(__file__).with_name("BOUNDED_SYMBOLIC_WITNESSES.json").read_text())
assert checks == recorded["checks"]
assert all(checks.values())
assert tuple(map(str, a)) == ("1", "2", "1/8", "1/8")
assert tuple(map(str, b)) == ("1", "2", "14/27", "1/27")
print(json.dumps({"status":"EXACT_FINITE_ASSERTIONS_VERIFIED","checks":checks}, indent=2))
