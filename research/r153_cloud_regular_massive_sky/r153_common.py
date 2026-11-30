#!/usr/bin/env python3
"""Shared helpers of the R153 drivers (Python standard library only).

Cosmology: the REC reference model (`rec_microphysics` rec_owned_history
constants), used only to place an initial slice at redshift z_i: the split of
the initial energy into cold matter, photons, free-streaming species and Lambda.
BASS then evolves its own expansion from those fractions.
"""
import hashlib
import json
import math
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                                "r113_cloud_universal_lie_sky"))
from run_cross_route_atlas import max_rel, read_modes, read_run  # noqa: E402,F401

T_CMB = 2.7255
OMEGA_M = 0.14309694
OMEGA_B = 0.0224
OMEGA_L = 0.311137266608
OMEGA_GAMMA = 4.48162687719e-7 * T_CMB**4
NU_RATIO = 0.227107317660239 * 3.03821934419124  # massless rho_nu / rho_gamma
H100_S = 3.2407792896393e-18
F_HE = 0.2454 / ((1.0 - 0.2454) * 3.97153)
BARYON_FRACTION = OMEGA_B / OMEGA_M
K_B_EV = 8.617333262e-5
T_NU0_K = (4.0 / 11.0) ** (1.0 / 3.0) * T_CMB
Z_DEC = 1089.0  # nominal decoupling redshift used only in quoted scalings


def fermi_energy(mu, n=4000, ymax=60.0):
    """int_0^inf y^2 sqrt(y^2 + mu^2)/(e^y + 1) dy by composite Simpson
    (independent of the solver's Gauss-Laguerre rule; converged to < 1e-11)."""
    h = ymax / n
    total = 0.0
    for k in range(n + 1):
        y = k * h
        w = 1.0 if k in (0, n) else (4.0 if k % 2 else 2.0)
        total += w * y * y * math.sqrt(y * y + mu * mu) / (math.exp(y) + 1.0)
    return total * h / 3.0


FERMI_MASSLESS = 7.0 * math.pi**4 / 120.0


def composition(z, massive_mu_today=()):
    """Initial-slice fractions at redshift z. `massive_mu_today` lists m/(k T_nu0)
    of the massive states; each replaces one of the three equal neutrino shares."""
    a1 = 1.0 + z
    share = NU_RATIO / 3.0
    mus = [mu0 / a1 for mu0 in massive_mu_today]
    heavy = [share * fermi_energy(mu) / FERMI_MASSLESS for mu in mus]
    light = share * (3 - len(mus))
    radiation = 1.0 + light + sum(heavy)
    m, g = OMEGA_M * a1**3, OMEGA_GAMMA * a1**4
    e2 = m + g * radiation + OMEGA_L
    return {
        "z": z,
        "dust_fraction": m / (m + g * radiation),
        "omega_lambda": OMEGA_L / e2,
        "neutrino_fraction": light / radiation,
        "massive": [(h / radiation, mu) for h, mu in zip(heavy, mus)],
        "h_s": H100_S * math.sqrt(e2),
        "e2": e2,
    }


def expansion_squared(z, massive_mu_today=()):
    """E^2(z) of the reference model with the same massive states."""
    return composition(z, massive_mu_today)["e2"]


def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def kv(path):
    out = {}
    with open(path) as f:
        for line in f:
            if "=" in line:
                k, v = line.rstrip("\n").split("=", 1)
                out[k] = v
    return out


def vec(text):
    return [float(x) for x in text.split()]


def norm(v):
    return math.sqrt(sum(x * x for x in v))


def frobenius(six):
    """Frobenius norm of a symmetric tensor packed as 11 22 33 12 13 23."""
    return math.sqrt(sum(x * x for x in six[:3]) + 2.0 * sum(x * x for x in six[3:]))


def read_table(path):
    with open(path) as f:
        header = f.readline().split()
        rows = [[float(x) for x in line.split()] for line in f if line.strip()]
    return header, rows


def rotate(n6, a3, angles=(0.7, -0.4, 1.9)):
    """Active rotation R = Rz(yaw) Ry(pitch) Rx(roll) of (N, A)."""
    roll, pitch, yaw = angles
    cr, sr, cp, sp, cy, sy = (math.cos(roll), math.sin(roll), math.cos(pitch),
                              math.sin(pitch), math.cos(yaw), math.sin(yaw))
    r = [[cy * cp, cy * sp * sr - sy * cr, cy * sp * cr + sy * sr],
         [sy * cp, sy * sp * sr + cy * cr, sy * sp * cr - cy * sr],
         [-sp, cp * sr, cp * cr]]
    n = [[n6[0], n6[3], n6[4]], [n6[3], n6[1], n6[5]], [n6[4], n6[5], n6[2]]]
    rn = [[sum(r[i][k] * n[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    m = [[sum(rn[i][k] * r[j][k] for k in range(3)) for j in range(3)] for i in range(3)]
    a = [sum(r[i][k] * a3[k] for k in range(3)) for i in range(3)]
    sym = lambda i, j: 0.5 * (m[i][j] + m[j][i])
    return [m[0][0], m[1][1], m[2][2], sym(0, 1), sym(0, 2), sym(1, 2)], a


def row(label, values):
    return label + " " + " ".join(repr(float(x)) for x in values) + "\n"


def initial_file(path, n6, a3, shear="regular", extra=""):
    """Write a bass.initial/1 file; `shear` is 'regular' or six numbers."""
    text = row("n", n6) + row("a", a3)
    text += "shear regular\n" if shear == "regular" else row("shear", shear)
    with open(path, "x") as f:
        f.write(text + extra)
    return path


class Tools:
    """Paths of the three producer binaries and their committed inputs."""

    def __init__(self, a):
        self.bass, self.rec, self.rei = a.bass_binary, a.rec_binary, a.rei_binary
        self.history, self.ax08 = a.rec_history, a.rei_ax08
        self.work = a.work

    def provenance(self):
        out = {"bass_binary_sha256": sha256(self.bass), "rec_binary_sha256": sha256(self.rec),
               "rec_history_sha256": sha256(self.history)}
        if self.rei:
            out["rei_binary_sha256"] = sha256(self.rei)
            out["rei_ax08_sha256"] = sha256(self.ax08)
        return out

    def rec_table(self, z_emit, name):
        """REC Saha + HYREC history from z_emit to 0 on the BASS clock."""
        path = os.path.join(self.work, name)
        p = subprocess.run([self.rec, "--history", self.history, "--z-emit", repr(z_emit)],
                           capture_output=True, text=True, check=True)
        with open(path, "x") as f:
            f.write(p.stdout)
        return path, json.loads(p.stderr)

    def rei_merge(self, rec_path, z_emit, name, case="ZERO"):
        """REC table joined with the native REI history (helium of the REC owner)."""
        path = os.path.join(self.work, name)
        p = subprocess.run([self.rei, rec_path, self.ax08, case, "--z-emit", repr(z_emit),
                            "--f-he", repr(F_HE)], capture_output=True, text=True, check=True)
        with open(path, "x") as f:
            f.write(p.stdout)
        return path, json.loads(p.stderr)

    def run(self, name, args):
        """Run BASS and collect its outputs."""
        out = os.path.join(self.work, name)
        t0 = time.time()
        p = subprocess.run([self.bass, "--out", out] + args, capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(f"{name}: {p.stderr.strip()}")
        result = {"dir": out, "seconds": time.time() - t0,
                  "run": read_run(os.path.join(out, "run.txt"))}
        header, diag = read_table(os.path.join(out, "diagnostics.tsv"))
        c = {k: i for i, k in enumerate(header)}
        result["diag_header"], result["diag"] = c, diag
        result["max_abs_gauss"] = max(abs(r[c["gauss"]]) for r in diag)
        result["max_codazzi"] = max(
            norm([r[c["codazzi_x"]], r[c["codazzi_y"]], r[c["codazzi_z"]]]) for r in diag)
        result["max_jacobi"] = max(r[c["jacobi_norm"]] for r in diag)
        result["proper_depth"] = diag[-1][c["proper_depth"]]
        for key, file in (("final", "final_state.txt"), ("initial", "initial_state.txt")):
            path = os.path.join(out, file)
            if os.path.exists(path):
                result[key] = kv(path)
        los = os.path.join(out, "los_modes.tsv")
        if os.path.exists(los):
            result["los"] = read_modes(los)
            _, cl = read_table(os.path.join(out, "los_cl.tsv"))
            result["los_cl"] = {int(r[0]): r[1:] for r in cl}
        return result


def bass_args(ic, duration, steps, comp, table, n_h, h_s, grid=(16, 36), los=(32, 48, 96),
              extra=(), expansion="gauss-reduced"):
    """Active recoil history from resolved initial data on an ionization table."""
    args = ["--initial", ic, "--duration", repr(duration), "--steps", str(steps),
            "--nmu", str(grid[0]), "--nphi", str(grid[1]), "--lmax", "4",
            "--feedback", "recoil", "--expansion-equation", expansion,
            "--dust-fraction", repr(comp["dust_fraction"]),
            "--baryon-fraction", repr(BARYON_FRACTION),
            "--neutrino-fraction", repr(comp["neutrino_fraction"]),
            "--omega-lambda", repr(comp["omega_lambda"]),
            "--ionization", table, "--n-h-emit-m3", repr(n_h), "--h-emit-s", repr(h_s),
            "--collision", "sdirk2", "--lie-update", "congruence"]
    if comp.get("massive"):
        args += ["--massive-species",
                 ",".join(f"{share!r}:{mu!r}" for share, mu in comp["massive"])]
    if los:
        args += ["--los-lmax", str(los[0]), "--los-ntheta", str(los[1]),
                 "--los-nphi", str(los[2])]
    return args + list(extra)


def mode_scale(modes, lmin, lmax):
    return max((abs(x) for k, v in modes.items() if lmin <= k[0] <= lmax for x in v),
               default=0.0)


def component_gaps(a, b, lmin, lmax):
    """max |a_lm^X(b) - a_lm^X(a)| / max |a_lm^X(a)| for X = T, E, B separately.
    The replayed a_lm carry an absolute roundoff of about 1e-15 of the unit
    monopole; a component whose largest mode is below 1e-12 is reported as None."""
    keys = [k for k in a if lmin <= k[0] <= lmax and k in b]
    out = {}
    for name, cols in (("T", (0, 1)), ("E", (2, 3)), ("B", (4, 5))):
        scale = max((abs(a[k][c]) for k in keys for c in cols), default=0.0)
        diff = max((abs(a[k][c] - b[k][c]) for k in keys for c in cols), default=0.0)
        out[name] = diff / scale if scale > 1e-12 else None
        out[name + "_scale"] = scale
    return out


def cl_table(result, ells):
    """TT, TE, EE, BB of the replayed sky at the listed multipoles."""
    return {str(l): {"TT": result["los_cl"][l][0], "TE": result["los_cl"][l][1],
                     "EE": result["los_cl"][l][3], "BB": result["los_cl"][l][5]}
            for l in ells}


def add_arguments(ap):
    ap.add_argument("--bass-binary", required=True)
    ap.add_argument("--rec-binary", required=True)
    ap.add_argument("--rec-history", required=True)
    ap.add_argument("--rei-binary")
    ap.add_argument("--rei-ax08")
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
