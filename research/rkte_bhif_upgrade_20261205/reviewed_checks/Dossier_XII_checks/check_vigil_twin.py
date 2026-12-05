"""V1. VigilODE twin of the line-of-sight hierarchy (dossier Volume XII, Section 10).

The sheared Bianchi I photon block of check_los_bianchi_I.py, dF/dt = M(t) F with
M(t) = sum_k c_k(t) M_k, is integrated by VigilODE 0.3.0-exp.1 (tag v0.3.0-exp.1, commit 63012de3)
through its protected fixed-method RODAS5P entry point Rodas5p::solve, with a user Jacobian, the
analytic time derivative (dM/dt) F and dense output (vigil_twin/src/main.rs, real-split state).
Claims
 (a) untilted: with a banded Jacobian whose widths are the measured coupling widths of the
     operators (real-split units), the VigilODE trajectory agrees with the scipy DOP853 hierarchy;
 (b) tilted electrons (v = 0.3): the boosted Thomson kernel adds a dense rank-6 block to the banded
     transport; with a dense Jacobian the VigilODE trajectory agrees with the scipy hierarchy;
 (c) the characteristics (Q evaluator) fed by VigilODE dense output (cubic splines of the rank <= 2
     source multipoles on a sample grid) reproduce the VigilODE state at T1, untilted and tilted: the
     line of sight consumes a stiff-solver record, not only an explicit-solver one;
 (d) provenance: route, Jacobian form, steps and solver counters go to vigil_twin_stats.json.
Binary: R166_VIGIL_BIN (default /tmp/r166_vigil_target/release/r166_vigil_twin); build it with
cargo build --release in vigil_twin/ (see README.md).
"""
import json
import os
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from scipy.interpolate import CubicSpline

import check_los_bianchi_I as los
from r166_common import aberrate, angles, ylm_all

BIN = os.environ.get("R166_VIGIL_BIN", "/tmp/r166_vigil_target/release/r166_vigil_twin")
RTOL_V, ATOL_V = 1e-9, 1e-12
NS = 1201                                                     # dense-output samples on [T0, T1]
COEFS = ["stream0", "stream1", "stream2", "shear0", "shear1", "shear2", "coll"]


def coupling_pattern(mats, tol=1e-12):
    scale = max(np.max(np.abs(M)) for M in mats)
    pat = np.zeros(mats[0].shape, bool)
    for M in mats:
        pat |= np.abs(M) > tol * scale
    return pat


def run_vigil(mats, y0, times, jac, lower_c=0, upper_c=0):
    """Write the spec and matrices, run the Rust twin, read the states at `times` and the stats."""
    n = mats[0].shape[0]
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as work:
        terms = []
        for k, (M, c) in enumerate(zip(mats, COEFS)):
            name = f"m{k}.bin"
            np.ascontiguousarray(M, dtype="<c16").tofile(os.path.join(work, name))
            terms.append({"file": name, "coef": c})
        spec = dict(n=n, lower=2 * lower_c + 1, upper=2 * upper_c + 1, jacobian=jac,
                    t0=los.T0, t1=los.T1, rtol=RTOL_V, atol=ATOL_V, h0=1e-5,
                    out_times=[float(t) for t in times], s=los.S_SHEAR.tolist(), q=los.Q.tolist(),
                    nu=[los.NU0, los.TR, los.WR, los.NUF], terms=terms,
                    y0=np.column_stack([y0.real, y0.imag]).ravel().tolist())
        with open(os.path.join(work, "spec.json"), "w") as fh:
            json.dump(spec, fh)
        line = subprocess.run([BIN, work], capture_output=True, text=True, check=True).stdout.strip()
        Y = np.fromfile(os.path.join(work, "states.bin"), dtype="<f8").reshape(len(times), n, 2)
        with open(os.path.join(work, "stats.json")) as fh:
            stats = json.load(fh)
    return Y[..., 0] + 1j * Y[..., 1], stats, line


def compact(stats):
    inner = stats.get("stats", {})
    keep = {k: v for k, v in inner.items() if not isinstance(v, (list, dict)) or len(json.dumps(v)) < 2000}
    return {k: stats[k] for k in ("route", "jacobian", "success", "accepted_steps", "seconds")} | {"stats": keep}


def main():
    if not os.path.exists(BIN):
        print(f"VigilODE twin binary not found at {BIN}; build vigil_twin first (README.md)")
        print("V1 SKIP")
        return
    ok = True
    record = {"vigilode": "v0.3.0-exp.1 (63012de3)", "rtol": RTOL_V, "atol": ATOL_V, "samples": NS}
    S, E, Sh, G = los.operators(24)
    n = S.n
    times = np.linspace(los.T0, los.T1, NS)
    F0 = np.zeros(n, complex)
    F0[[0, 2, 7]] = [1.0, 0.3, 0.2]
    F0fun = lambda e: F0[:9] @ ylm_all(2, *angles(e))
    nlc = (los.LCMP + 1) ** 2

    # ---------------------------------------------------------------- (a) untilted, banded Jacobian
    Coll = -np.eye(n) + G
    mats = list(E) + list(Sh) + [Coll]
    pat = coupling_pattern(mats)
    mats_b = [np.where(pat, M, 0) for M in mats]
    i, j = np.nonzero(pat)
    lc, uc = int(np.max(i - j)), int(np.max(j - i))
    t0 = time.time()
    ref = los.hierarchy(los.Mfun(E, Sh, Coll), F0)
    t_dop = time.time() - t0
    Yv, st, line = run_vigil(mats_b, F0, times, "banded", lc, uc)
    scale = np.max(np.abs(ref.y[:, -1]))
    err_end = np.max(np.abs(Yv[-1] - ref.y[:, -1])) / scale
    err_traj = np.max(np.abs(Yv - ref.sol(times).T)) / np.max(np.abs(ref.sol(times)))
    print(f"(a) untilted: complex coupling widths (lower, upper) = ({lc}, {uc}), real-split ({2 * lc + 1}, {2 * uc + 1}); "
          f"VigilODE vs DOP853 at T1 {err_end:.1e}, over the trajectory {err_traj:.1e}; {line}; "
          f"scipy DOP853 {t_dop:.1f} s")
    ok &= st["success"] and err_end < 1e-6 and err_traj < 1e-6
    record["untilted"] = compact(st) | {"err_T1": err_end, "err_trajectory": err_traj, "scipy_dop853_seconds": t_dop}

    # ---------------------------------------------------------------- (c, untilted) LoS fed by the record
    sp = CubicSpline(times, Yv[:, :9], axis=0)
    src = lambda t, e: los.nu(t) * ((los.CW * sp(t)) @ ylm_all(2, *angles(e)))
    aQ = los.rays(src, lambda t, e: los.nu(t) * np.ones(len(e)), F0fun)
    err_los = np.max(np.abs(aQ - Yv[-1][:nlc])) / np.max(np.abs(Yv[-1][:nlc]))
    print(f"(c) untilted: rays fed by VigilODE dense output vs VigilODE state at T1 (l <= {los.LCMP}) {err_los:.1e}")
    ok &= err_los < 1e-6
    record["untilted"]["err_los_rays"] = err_los

    # ---------------------------------------------------------------- (b) tilted electrons, dense Jacobian
    Bin, Bsrc, Loss = los.tilt_ops(S, los.VEL)
    K = Bsrc @ np.diag(los.CW) @ Bin
    Ctil = -Loss + K
    rank = int(np.sum(np.linalg.svd(K, compute_uv=False) > 1e-10 * np.linalg.norm(K, 2)))
    mats_t = list(E) + list(Sh) + [Ctil]
    t0 = time.time()
    reft = los.hierarchy(los.Mfun(E, Sh, Ctil), F0)
    t_dopt = time.time() - t0
    Yt, stt, linet = run_vigil(mats_t, F0, times, "dense")
    scale_t = np.max(np.abs(reft.y[:, -1]))
    errt_end = np.max(np.abs(Yt[-1] - reft.y[:, -1])) / scale_t
    errt_traj = np.max(np.abs(Yt - reft.sol(times).T)) / np.max(np.abs(reft.sol(times)))
    print(f"(b) tilt v = {np.linalg.norm(los.VEL):.1f}: rank of the boosted Thomson block {rank}; VigilODE (dense) vs "
          f"DOP853 at T1 {errt_end:.1e}, over the trajectory {errt_traj:.1e}; {linet}; scipy DOP853 {t_dopt:.1f} s")
    ok &= stt["success"] and errt_end < 1e-6 and errt_traj < 1e-6 and rank == 6
    record["tilted"] = compact(stt) | {"err_T1": errt_end, "err_trajectory": errt_traj, "scipy_dop853_seconds": t_dopt,
                                       "thomson_block_rank": rank}

    # ---------------------------------------------------------------- (c, tilted) LoS fed by the record
    spt = CubicSpline(times, Yt @ Bin.T, axis=0)

    def src_t(t, e):
        epd, D = aberrate(e, los.VEL)
        return los.nu(t) * D ** 3 * ((los.CW * spt(t)) @ ylm_all(2, *angles(epd)))

    gam = 1 / np.sqrt(1 - los.VEL @ los.VEL)
    aQt = los.rays(src_t, lambda t, e: los.nu(t) * gam * (1 - e @ los.VEL), F0fun)
    errt_los = np.max(np.abs(aQt - Yt[-1][:nlc])) / np.max(np.abs(Yt[-1][:nlc]))
    print(f"(c) tilted: rays fed by VigilODE dense output vs VigilODE state at T1 (l <= {los.LCMP}) {errt_los:.1e}")
    ok &= errt_los < 1e-6
    record["tilted"]["err_los_rays"] = errt_los

    # ---------------------------------------------------------------- (d) provenance record
    with open(os.path.join(HERE, "vigil_twin_stats.json"), "w") as fh:
        json.dump(record, fh, indent=1, default=float)
    print(f"(d) provenance written to vigil_twin_stats.json (route {st['route']}; Jacobians {st['jacobian']}, {stt['jacobian']})")
    print("V1", "PASS" if ok else "FAIL")
    if not (ok):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
