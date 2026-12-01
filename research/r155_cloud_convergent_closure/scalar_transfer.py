#!/usr/bin/env python3
"""Leading-order transfer of the regular mode, independent of the BASS solver.

At first order in the spatial curvature every tensor of a regular Bianchi
history is a time-dependent multiple of one fixed trace-free tensor, the
present curvature S_ab(N_0, A_0) (THEORY.md, D1).  With eta = ln a, a = 1 today,
S(eta) = kappa(eta) S_0 and kappa = (a H)_0^2 / (a H)^2, the amplitudes obey

    sigma'   = (q - 2) sigma - kappa + (8/5) (Om_nu th_nu + Om_ga th_ga)
    th_nu'   = -sigma
    th_ga'   = -sigma - R [ (9/10) th_ga - (sqrt6/10) p ]
    p'       =        - R [ (4/10) p     - (sqrt6/10) th_ga ]

where Sigma_ab = sigma S_0ab is the Hubble-normalized shear, th_nu and th_ga
are the temperature quadrupole tensors of neutrinos and photons
(Theta(e) = th S_0ab e_a e_b), p is the E-mode tensor in the HEALPix sign
convention (Q + iU = -(2/sqrt24) p S_0ab m_a m_b, m = e_theta + i e_phi) and
R = x_e n_H sigma_T c / H is the Thomson rate per e-fold.  No mode above the
quadrupole is excited at this order.

The numbers reported for the sky today are

    g_T = th_ga(0) / sigma(0),   g_E = p(0) / sigma(0),   c_Sigma = -sigma(0),

so that Theta_2(n) = g_T Sigma0_ab n_a n_b and likewise for E, and B = 0.

Inputs are the same owner products the solver reads (the REC/REI ionization
table and the REC anchors); the dynamics here share no code with BASS.
"""
import argparse
import json
import math

import numpy as np
from scipy.integrate import solve_ivp

SIGMA_T_M2 = 6.6524587321e-29
C_M_S = 299792458.0
SQRT6 = math.sqrt(6.0)

# Reference cosmology of the R153 drivers (research/r153_cloud_regular_massive_sky).
T_CMB = 2.7255
OMEGA_M = 0.14309694
OMEGA_L = 0.311137266608
OMEGA_GAMMA = 4.48162687719e-7 * T_CMB**4
NU_RATIO = 0.227107317660239 * 3.03821934419124
H100_S = 3.2407792896393e-18


class Background:
    """Flat reference model with photons, massless neutrinos, dust and Lambda."""

    def __init__(self, omega_m=OMEGA_M, omega_l=OMEGA_L, omega_gamma=OMEGA_GAMMA,
                 nu_ratio=NU_RATIO):
        self.m, self.l, self.g, self.n = omega_m, omega_l, omega_gamma, omega_gamma * nu_ratio
        self.e2_today = self.e2(0.0)

    def e2(self, eta):
        a = math.exp(eta)
        return self.m / a**3 + (self.g + self.n) / a**4 + self.l

    def hubble_s(self, eta):
        return H100_S * math.sqrt(self.e2(eta))

    def q(self, eta):
        a = math.exp(eta)
        return -1.0 + 0.5 * (3.0 * self.m / a**3 + 4.0 * (self.g + self.n) / a**4) / self.e2(eta)

    def kappa(self, eta):
        return self.e2_today / (math.exp(2.0 * eta) * self.e2(eta))

    def omega_gamma(self, eta):
        return self.g / (math.exp(4.0 * eta) * self.e2(eta))

    def omega_nu(self, eta):
        return self.n / (math.exp(4.0 * eta) * self.e2(eta))


class Ionization:
    """x_e per hydrogen nucleus as a function of eta = ln a, from a BASS table."""

    def __init__(self, table, z_emit, n_h0_m3):
        rows = np.loadtxt(table, skiprows=1)
        self.eta = rows[:, 0] - math.log1p(z_emit)  # ln a with a = 1 today
        self.xe = rows[:, 1]
        self.n_h0 = n_h0_m3
        if not np.all(np.diff(self.eta) > 0):
            raise ValueError("ionization table must be increasing in eta")

    def xe_at(self, eta):
        return float(np.interp(eta, self.eta, self.xe, left=self.xe[0], right=self.xe[-1]))

    def rate(self, eta, bg):
        """Thomson scatterings per e-fold."""
        return (self.xe_at(eta) * self.n_h0 * math.exp(-3.0 * eta) * SIGMA_T_M2 * C_M_S
                / bg.hubble_s(eta))

    def depth_below(self, z, bg, n=20000):
        """Thomson depth between redshift z and today."""
        eta = np.linspace(-math.log1p(z), 0.0, n)
        r = np.array([self.rate(e, bg) for e in eta])
        return float(np.sum(0.5 * (r[1:] + r[:-1]) * np.diff(eta)))


def transfer(ion, bg=None, z_start=1.0e7, rtol=1.0e-11, record=None):
    """Integrate the four amplitudes from the regular state at z_start to today."""
    bg = bg or Background()
    eta0 = -math.log1p(z_start)

    def rhs(eta, y):
        sigma, th_nu, th_ga, p = y
        r = ion.rate(eta, bg)
        return [(bg.q(eta) - 2.0) * sigma - bg.kappa(eta)
                + 1.6 * (bg.omega_nu(eta) * th_nu + bg.omega_gamma(eta) * th_ga),
                -sigma,
                -sigma - r * (0.9 * th_ga - 0.1 * SQRT6 * p),
                -r * (0.4 * p - 0.1 * SQRT6 * th_ga)]

    # Regular state deep in the radiation era: sigma = -kappa / (3 + 4 Om_nu / 5),
    # th_nu = -sigma / 2, photons in the tight-coupling quasi-static state.
    sigma = -bg.kappa(eta0) / (3.0 + 0.8 * bg.omega_nu(eta0))
    r0 = ion.rate(eta0, bg)
    y0 = [sigma, -0.5 * sigma, -(4.0 / 3.0) * sigma / r0, -(SQRT6 / 3.0) * sigma / r0]
    scale = abs(bg.kappa(eta0))
    sol = solve_ivp(rhs, (eta0, 0.0), y0, method="Radau", rtol=rtol,
                    atol=[1e-14 * scale] * 4, dense_output=record is not None)
    if not sol.success:
        raise RuntimeError(sol.message)
    sigma, th_nu, th_ga, p = sol.y[:, -1]
    out = {"c_sigma_today": -sigma, "g_T": th_ga / sigma, "g_E": p / sigma,
           "kappa_T": th_ga, "kappa_E": p, "neutrino_over_shear": th_nu / sigma,
           "steps": int(sol.t.size)}
    if record is not None:
        out["history"] = [{"z": z, **dict(zip(("sigma", "th_nu", "th_ga", "p"),
                                              map(float, sol.sol(-math.log1p(z)))))}
                          for z in record]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ionization", required=True, help="BASS table: eta xe_per_H")
    ap.add_argument("--rec-report", required=True, help="rec_early_history JSON (stderr)")
    ap.add_argument("--z-start", type=float, default=1.0e7)
    ap.add_argument("--history", type=int, metavar="N",
                    help="write the late shear history on N points uniform in ln(1+z), "
                         "z in [0, 10], instead of the coefficient report")
    ap.add_argument("--out")
    a = ap.parse_args()
    rep = json.load(open(a.rec_report))
    bg = Background()
    ion = Ionization(a.ionization, rep["z_emit"], rep["n_h0_m3"])
    if a.history:
        # Consumed by the first-order optics of htt_base (htt/obsstat/regular_optics.py).
        z = np.expm1(np.linspace(0.0, math.log(11.0), a.history))
        run = transfer(ion, bg, a.z_start, record=z.tolist())
        sigma = np.array([row["sigma"] for row in run["history"]])
        out = {"schema": "bass.r155.regular_history/1", "z_start": a.z_start,
               "cosmology": {"omega_m_h2": bg.m, "omega_lambda_h2": bg.l,
                             "omega_gamma_h2": bg.g, "omega_nu_h2": bg.n,
                             "h": math.sqrt(bg.e2_today)},
               "c_sigma_today": run["c_sigma_today"], "g_T": run["g_T"], "g_E": run["g_E"],
               "z": z.tolist(), "shear_over_today": (sigma / sigma[0]).tolist()}
    else:
        out = {"schema": "bass.r155.scalar_transfer/1", "z_start": a.z_start,
               "depth_below_50": ion.depth_below(50.0, bg),
               **transfer(ion, bg, a.z_start,
                          record=[1100.0, 50.0, 10.0, 6.0, 3.0, 1.0, 0.0])}
    text = json.dumps(out, indent=1)
    if a.out:
        with open(a.out, "x") as f:
            f.write(text + "\n")
    print(json.dumps({k: out[k] for k in ("schema", "c_sigma_today", "g_T", "g_E")})
          if a.history else text)


if __name__ == "__main__":
    main()
