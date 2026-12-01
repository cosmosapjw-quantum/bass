#!/usr/bin/env python3
"""R155 campaign: leading-order tensor reduction, twisted families, R154 audit items.

Stages
  transfer  universality of the quadrupole transfer over Bianchi types, its
            dependence on structure scale, time step and start, and the
            comparison with the independent scalar system (scalar_transfer.py)
  twist     regular tensor mode on a twisted isotropic VII_0 / VII_h background:
            where the signal leaves the quadrupole; templates for the estimator
  audit     experiments for the open questions of the R154 audit (A3, A5, A6, A7)

Every run uses recoil Thomson, the SDIRK2 cell, the congruence Lie update and
the Gauss-reduced expansion, on the REC + REI ionization table.
"""
import argparse
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r153_cloud_regular_massive_sky"))
sys.path.insert(0, HERE)

from r153_common import (Tools, add_arguments, bass_args, composition, frobenius,  # noqa: E402
                         initial_file, rotate, vec)
from run_campaign import ATLAS, restart_composition  # noqa: E402
from scalar_transfer import Background, Ionization, transfer  # noqa: E402

A2 = math.sqrt(5.0 / (16.0 * math.pi))
B2 = math.sqrt(15.0 / (4.0 * math.pi))


def unit(i, j):
    m = np.zeros((3, 3))
    m[i, j] = m[j, i] = 1.0
    return m


# The five real quadrupoles of the Commander estimator (htt_base
# scripts/r105/commander_transfer.py real_quadrupoles) as trace-free matrices:
# R_k(n) = M_k : n n, orthonormal on the sphere, M_k : M_l = 15 / (8 pi) delta_kl.
BASIS = [A2 * np.diag([-1.0, -1.0, 2.0]), -0.5 * B2 * unit(0, 2), -0.5 * B2 * unit(1, 2),
         0.5 * B2 * np.diag([1.0, -1.0, 0.0]), 0.5 * B2 * unit(0, 1)]


def stf(six):
    xx, yy, zz, xy, xz, yz = six
    return np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])


def coefficients(tensor):
    """Real-basis coefficients of the function T_ab n_a n_b."""
    return np.array([8.0 * math.pi / 15.0 * np.sum(tensor * m) for m in BASIS])


def real_modes(los, ell, col):
    """Coefficients of a real field in the basis Y_l0, sqrt2 Re Y_lm, sqrt2 Im Y_lm."""
    out = [los[(ell, 0)][col]]
    for m in range(1, ell + 1):
        out += [math.sqrt(2.0) * los[(ell, m)][col], -math.sqrt(2.0) * los[(ell, m)][col + 1]]
    return np.array(out)


def dipole_vector(los):
    """d with Theta_1(n) = d . n."""
    c = real_modes(los, 1, 0)
    k = math.sqrt(3.0 / (4.0 * math.pi))
    return np.array([-k * c[1], -k * c[2], k * c[0]])


def power(los, ell, col):
    return sum(los[(ell, m)][col] ** 2 + los[(ell, m)][col + 1] ** 2
               for m in range(-ell, ell + 1))


def fit(q, c):
    """Least-squares multiple g with c = g q, and the relative residual."""
    g = float(q @ c / (q @ q))
    return g, float(np.linalg.norm(c - g * q) / np.linalg.norm(c))


def tensor_fit(res):
    """Quadrupole of a run against its present shear tensor."""
    los = res["los"]
    q = coefficients(stf(vec(res["final"]["shear"])))
    t, e, b = (real_modes(los, 2, col) for col in (0, 2, 4))
    g_t, r_t = fit(q, t)
    g_e, r_e = fit(q, e)
    lmax = max(l for l, _ in los)
    out = {"shear_today": frobenius(vec(res["final"]["shear"])),
           "structure_today": math.sqrt(frobenius(vec(res["final"]["n"])) ** 2
                                        + sum(x * x for x in vec(res["final"]["a"]))),
           "g_T": g_t, "residual_T": r_t, "g_E": g_e, "residual_E": r_e,
           "B2_over_E2": float(np.linalg.norm(b) / np.linalg.norm(e)),
           "curvature_over_shear": fit(q, coefficients(stf(vec(res["final"]["curvature_stf"]))))[0],
           "max_abs_gauss": res["max_abs_gauss"], "max_codazzi": res["max_codazzi"],
           "type_final": res["run"].get("lie_type_final"), "seconds": res["seconds"]}
    if lmax >= 3:
        out["T3_over_T2"] = math.sqrt(power(los, 3, 0) / power(los, 2, 0))
        out["E3_over_E2"] = math.sqrt(power(los, 3, 2) / power(los, 2, 2))
    if lmax >= 4:
        out["T4_over_T2"] = math.sqrt(power(los, 4, 0) / power(los, 2, 0))
    return out


def scaled_ionization(full, rec, rep, factor):
    """Table with the late (reionization) excess over recombination scaled by `factor`."""
    ion = Ionization(full, rep["z_emit"], rep["n_h0_m3"])
    base = Ionization(rec, rep["z_emit"], rep["n_h0_m3"])
    floor = np.interp(ion.eta, base.eta, base.xe)
    late = ion.eta > -math.log1p(50.0)
    ion.xe = np.where(late, floor + factor * (ion.xe - floor), ion.xe)
    return ion


class Lab:
    """Tables, composition and run helper for one start redshift."""

    def __init__(self, tools, z0, tag):
        self.tools, self.z0, self.tag = tools, z0, tag
        self.rec, self.rep = tools.rec_table(z0, f"{tag}_rec.tsv")
        self.full, _ = tools.rei_merge(self.rec, z0, f"{tag}_full.tsv")
        self.comp = composition(z0)
        self.growth = math.sqrt(self.comp["e2"] / composition(0.0)["e2"]) / (1.0 + z0)

    def run(self, name, n6, a3, steps=1024, los=(8, 24, 48), table=None, extra_ic="",
            extra=(), collision=None):
        ic = initial_file(os.path.join(self.tools.work, f"{name}.ic"), n6, a3, extra=extra_ic)
        args = bass_args(ic, math.log1p(self.z0), steps, self.comp, table or self.full,
                         self.rep["n_h_emit_m3"], self.rep["reference_h_emit_s"], los=los,
                         extra=extra)
        if collision:
            args[args.index("--collision") + 1] = collision
        return self.tools.run(name, args)


def atlas_data(name, scale):
    diag, a1 = next((d, a) for n, d, a in ATLAS if n == name)
    return rotate([scale * x for x in diag] + [0, 0, 0], [scale * a1, 0, 0])


def stage_transfer(tools, a):
    lab = Lab(tools, 1.0e4, "transfer")
    bg = Background()
    report = {"schema": "bass.r155.transfer/1", **tools.provenance(), "z0": lab.z0,
              "structure_growth_z0_to_today": lab.growth, "rotation_rpy": [0.7, -0.4, 1.9]}

    # (i) Independent scalar system on the two tables and for scaled reionization depth.
    scalar = {}
    for key, table in (("recombination_only", lab.rec), ("with_reionization", lab.full)):
        ion = Ionization(table, lab.rep["z_emit"], lab.rep["n_h0_m3"])
        scalar[key] = {"depth_below_50": ion.depth_below(50.0, bg),
                       **transfer(ion, bg, record=[1.0e5, 1.0e4, 1100.0, 10.0, 3.0, 2.0, 1.0,
                                                   0.5, 0.1, 0.05, 0.0])}
    ladder = []
    for factor in (0.6, 0.8, 1.0, 1.2, 1.4):
        ion = scaled_ionization(lab.full, lab.rec, lab.rep, factor)
        r = transfer(ion, bg)
        ladder.append({"factor": factor, "depth_below_50": ion.depth_below(50.0, bg),
                       "g_T": r["g_T"], "g_E": r["g_E"]})
    scalar["reionization_depth_ladder"] = ladder
    report["scalar_system"] = scalar

    # (ii) Universality over the ten types with a nonzero regular shear.
    families = {}
    for name, _, _ in ATLAS:
        if name in ("I", "V"):
            continue
        n6, a3 = atlas_data(name, 1.0e-4)
        families[name] = tensor_fit(lab.run(f"type_{name}", n6, a3))
        print(name, families[name]["g_T"], families[name]["g_E"], flush=True)
    report["families"] = families

    # (iii) Structure scale: corrections beyond the leading order.
    scales = {}
    for name in ("VII0", "VIh"):
        rows = []
        for scale in (3.0e-5, 3.0e-4, 1.0e-3):
            n6, a3 = atlas_data(name, scale)
            rows.append({"scale_at_z0": scale,
                         **tensor_fit(lab.run(f"scale_{name}_{scale:g}", n6, a3))})
        rows.append({"scale_at_z0": 1.0e-4, **families[name]})
        scales[name] = sorted(rows, key=lambda r: r["scale_at_z0"])
    report["structure_scale"] = scales

    # (iv) Time step and start redshift (VII_0, smallest scale so that order-s terms are small).
    n6, a3 = atlas_data("VII0", 3.0e-5)
    steps = [{"steps": 1024, **scales["VII0"][0]}]
    for n in (2048, 4096):
        steps.append({"steps": n, **tensor_fit(lab.run(f"steps_{n}", n6, a3, steps=n))})
    richardson = {k: (4.0 * steps[2][k] - steps[1][k]) / 3.0 for k in ("g_T", "g_E")}
    report["time_step"] = {"rows": steps, "richardson_4096_2048": richardson}
    early = Lab(tools, 1.0e5, "early")
    scale5 = 3.0e-5 * lab.growth / early.growth  # same structure constants today
    n6, a3 = atlas_data("VII0", scale5)
    report["start_1e5"] = {"steps": 1280, "scale_at_z0": scale5,
                           **tensor_fit(early.run("start_1e5", n6, a3, steps=1280))}

    ref = scalar["with_reionization"]
    report["comparison"] = {
        "scalar_g_T": ref["g_T"], "scalar_g_E": ref["g_E"],
        "bass_richardson_g_T": richardson["g_T"], "bass_richardson_g_E": richardson["g_E"],
        "relative_gap_g_T": richardson["g_T"] / ref["g_T"] - 1.0,
        "relative_gap_g_E": richardson["g_E"] / ref["g_E"] - 1.0,
        "family_spread_g_T": float(np.ptp([f["g_T"] for f in families.values()])
                                   / abs(ref["g_T"])),
        "family_spread_g_E": float(np.ptp([f["g_E"] for f in families.values()])
                                   / abs(ref["g_E"]))}
    return report


TWISTS = (0.05, 0.1, 0.2, 0.4, 0.8, 1.5, 3.0)


def stage_twist(tools, a):
    """Regular tensor mode on a twisted isotropic background.

    N = diag(0, n (1 + d), n (1 - d)), A = (sqrt(h) n, 0, 0) in the canonical frame
    (axis 1 is the axis of the twist).  For d = 0 the geometry is exactly FLRW, flat
    (h = 0) or open (h > 0); d is the amplitude of the anisotropic curvature.  The sky
    is linear in d for small d; the twist n spreads it over multipoles.
    """
    lab = Lab(tools, 1.0e4, "twist")
    lmax = 48
    report = {"schema": "bass.r155.twist/1", **tools.provenance(), "z0": lab.z0,
              "los_lmax": lmax, "frame": "canonical: twist axis along x",
              "structure_growth_z0_to_today": lab.growth, "cases": []}
    arrays = {}
    for h in (0.0, 0.25):
        for n_today in TWISTS:
            if h > 0.0 and h * n_today**2 > 0.01:
                continue  # open curvature above the percent level: outside the Planck range
            delta = min(0.1, 2.0e-5 / n_today**2) if n_today >= 0.4 else 0.05
            for d in ((delta, 0.5 * delta) if n_today in (0.1, 1.5) else (delta,)):
                ni = n_today / lab.growth
                tag = f"h{h:g}_n{n_today:g}_d{d:.3g}"
                try:
                    res = lab.run(f"twist_{tag}", [0.0, ni * (1.0 + d), ni * (1.0 - d), 0, 0, 0],
                                  [math.sqrt(h) * ni, 0.0, 0.0], los=(lmax, 72, 144))
                except RuntimeError as err:
                    report["cases"].append({"tag": tag, "h": h, "n_today": n_today,
                                            "delta": d, "error": str(err)[:300]})
                    continue
                los = res["los"]
                tt = {l: power(los, l, 0) for l in range(2, lmax + 1)}
                ee = {l: power(los, l, 2) for l in range(2, lmax + 1)}
                bb = {l: power(los, l, 4) for l in range(2, lmax + 1)}
                total = sum(tt.values())
                mean_l = sum(l * v for l, v in tt.items()) / total
                row = {"tag": tag, "h": h, "n_today": n_today, "delta": d,
                       "n_final": vec(res["final"]["n"]), "a_final": vec(res["final"]["a"]),
                       "shear_today": frobenius(vec(res["final"]["shear"])),
                       "curvature_stf_today": frobenius(vec(res["final"]["curvature_stf"])),
                       "curvature_k_today": float(res["final"]["curvature_k"]),
                       "type_final": res["run"].get("lie_type_final"),
                       "T_power_fraction": {str(l): tt[l] / total for l in (2, 3, 4, 5, 6, 8, 12,
                                                                           16, 24, 32, 48)},
                       "T_power_fraction_l2": tt[2] / total,
                       "T_power_fraction_tail_l_gt_40": sum(v for l, v in tt.items() if l > 40)
                       / total,
                       "T_mean_l": mean_l, "T_rms_per_delta": math.sqrt(total / (4 * math.pi)) / d,
                       "E_rms_per_delta": math.sqrt(sum(ee.values()) / (4 * math.pi)) / d,
                       "B_rms_per_delta": math.sqrt(sum(bb.values()) / (4 * math.pi)) / d,
                       "quadrupole_TEB_per_delta": [(real_modes(los, 2, c) / d).tolist()
                                                    for c in (0, 2, 4)],
                       "max_abs_gauss": res["max_abs_gauss"], "max_codazzi": res["max_codazzi"],
                       "seconds": res["seconds"]}
                report["cases"].append(row)
                keys = sorted(los)
                arrays["lm"] = np.array(keys, dtype=np.int64)
                arrays[tag] = np.array([los[k][:6] for k in keys]) / d
                print(tag, f"l2 {row['T_power_fraction_l2']:.3f} mean_l {mean_l:.2f}", flush=True)
    # Linearity in d: the two amplitudes of the same twist give the same template.
    checks = []
    for h in (0.0, 0.25):
        for n_today in (0.1, 1.5):
            tags = [c["tag"] for c in report["cases"]
                    if c["h"] == h and c["n_today"] == n_today and "error" not in c]
            if len(tags) == 2:
                x, y = arrays[tags[0]][4:], arrays[tags[1]][4:]  # l >= 2
                checks.append({"tags": tags,
                               "relative_difference": float(np.abs(x - y).max() / np.abs(x).max())})
    report["linearity_in_delta"] = checks
    npz = os.path.splitext(a.out)[0] + "_TEMPLATES.npz"
    with open(npz, "xb") as f:
        np.savez_compressed(f, **arrays)
    report["templates_npz"] = os.path.basename(npz)
    report["template_columns"] = ["T_re", "T_im", "E_re", "E_im", "B_re", "B_im"]
    report["template_normalization"] = "a_lm per unit delta (Delta T / T; all m; healpy sign)"
    return report


def stage_audit(tools, a):
    lab = Lab(tools, 1.0e4, "audit")
    bg = Background()
    report = {"schema": "bass.r155.audit/1", **tools.provenance(), "z0": lab.z0}

    # A3: is the l >= 4 gap of the R154 atlas roundoff?  Restart pair at larger structure
    # scales: a regular history from z0 against a regular restart on its evolved algebra.
    rows = []
    z1 = 3000.0
    for scale in (1.0e-4, 1.0e-3):
        n6, a3 = atlas_data("IX", scale)
        steps = 1024
        duration = math.log1p(lab.z0)
        seg_eta = math.log((1.0 + lab.z0) / (1.0 + z1))
        k = round(steps * seg_eta / duration)
        ref = lab.run(f"a3_ref_{scale:g}", n6, a3, steps=steps, los=(8, 24, 48))
        ic = os.path.join(tools.work, f"a3_ref_{scale:g}.ic")
        args = bass_args(ic, k * duration / steps, k, lab.comp, lab.full,
                         lab.rep["n_h_emit_m3"], lab.rep["reference_h_emit_s"], los=None)
        seg = tools.run(f"a3_seg_{scale:g}", args)
        final = seg["final"]
        comp1 = restart_composition(final)
        z_cut = (1.0 + lab.z0) * math.exp(-float(final["eta"])) - 1.0
        rec1, rep1 = tools.rec_table(z_cut, f"a3_rec_{scale:g}.tsv")
        table1, _ = tools.rei_merge(rec1, z_cut, f"a3_full_{scale:g}.tsv")
        ic1 = initial_file(os.path.join(tools.work, f"a3_restart_{scale:g}.ic"),
                           vec(final["n"]), vec(final["a"]))
        args = bass_args(ic1, (steps - k) * duration / steps, steps - k, comp1, table1,
                         rep1["n_h_emit_m3"],
                         lab.rep["reference_h_emit_s"] * float(final["hubble_ratio"]),
                         los=(8, 24, 48))
        new = tools.run(f"a3_new_{scale:g}", args)
        per_l = {}
        for ell in range(2, 9):
            for name, col in (("T", 0), ("E", 2), ("B", 4)):
                x, y = real_modes(ref["los"], ell, col), real_modes(new["los"], ell, col)
                per_l[f"{name}{ell}"] = {"amplitude": float(np.abs(x).max()),
                                         "absolute_gap": float(np.abs(x - y).max()),
                                         "relative_gap": float(np.abs(x - y).max()
                                                               / max(np.abs(x).max(), 1e-300))}
        rows.append({"scale_at_z0": scale, "restart_z": z_cut, "per_l": per_l})
    report["A3_restart_pair_type_IX"] = rows

    # A5 and A7: a CDM stream against the plasma on VII_h (balance closure).
    n6, a3 = atlas_data("VIIh", 1.0e-4)
    beta = [3.0e-4, 1.0e-4, -2.0e-4]
    tilt = lab.run("tilt_viih", n6, a3, steps=2048, los=(8, 24, 48),
                   extra_ic="cdm-beta " + " ".join(map(repr, beta)) + "\ncodazzi balance plasma\n",
                   extra=("--observer-frame", "host"))
    run = tilt["run"]

    def triple(key):
        return np.array(json.loads(run[key].replace("Some(", "").replace(")", "")))

    # A5: the CDM stream is the "spectator" stream of the run; a = 1 on the initial slice.
    p0 = np.array(beta)
    p1 = triple("frame_spectator_beta") * math.exp(float(tilt["final"]["eta"]))
    ion = Ionization(lab.full, lab.rep["z_emit"], lab.rep["n_h0_m3"])
    hist = transfer(ion, bg, record=[lab.z0, 0.0])["history"]
    curvature = stf(vec(tilt["final"]["curvature_stf"]))
    # (a p)' = -Sigma (a p), Sigma = sigma(eta) S_0 and th_nu' = -sigma, hence
    # a p (0) - a p (z0) = (th_nu(0) - th_nu(z0)) S_0 . a p (z0).
    predicted = (hist[1]["th_nu"] - hist[0]["th_nu"]) * curvature @ p0
    report["A5_stream_momentum"] = {
        "a_beta_start": p0.tolist(), "a_beta_end": p1.tolist(),
        "measured_change": (p1 - p0).tolist(), "predicted_change": predicted.tolist(),
        "relative_change_of_norm": float(np.linalg.norm(p1) / np.linalg.norm(p0) - 1.0),
        "predicted_relative_change_of_norm": float(p0 @ predicted / (p0 @ p0)),
        "prediction_error_relative_to_change": float(np.linalg.norm(p1 - p0 - predicted)
                                                     / np.linalg.norm(p1 - p0)),
        "note": "the prediction uses the independent scalar system and the present curvature "
                "tensor only"}

    # A7: dipole of the linear temperature contrast against the velocity relative to the
    # photon energy frame, d = b - (4/5) Q b (THEORY D5; -(6/5) for ln T).
    boost = triple("observer_beta_used") - triple("frame_photon_energy_beta")
    dipole = dipole_vector(tilt["los"])
    quad = sum(q * m for q, m in zip(real_modes(tilt["los"], 2, 0), BASIS))  # Theta_2 = Q:nn
    qb = quad @ boost
    report["A7_dipole"] = {
        "boost_observer_minus_photon_frame": boost.tolist(), "dipole_vector": dipole.tolist(),
        "dipole_minus_boost": (dipole - boost).tolist(),
        "predicted_minus_four_fifths_Q_b": (-0.8 * qb).tolist(),
        "fitted_coefficient": float(-(dipole - boost) @ qb / (qb @ qb)),
        "relative_gap_before": float(np.linalg.norm(dipole - boost) / np.linalg.norm(boost)),
        "relative_gap_after": float(np.linalg.norm(dipole - boost + 0.8 * qb)
                                    / np.linalg.norm(boost)),
        "quadrupole_tensor_norm": float(np.linalg.norm(quad))}

    # A6: order of convergence of the shear closure, with and without Thomson scattering.
    off = os.path.join(tools.work, "audit_thomson_off.tsv")
    with open(lab.full) as src, open(off, "x") as dst:
        dst.write(src.readline())
        for line in src:
            eta, xe = line.split()
            dst.write(f"{eta}\t{float(xe) * 1.0e-12:.17e}\n")
    closure = {}
    for label, table, collision, ic_extra in (
            ("shear_sdirk2", lab.full, None, "codazzi shear\n"),
            ("shear_backward_euler", lab.full, "backward-euler", "codazzi shear\n"),
            ("shear_no_thomson", off, None, "codazzi shear\n"),
            ("balance_sdirk2", lab.full, None, "codazzi balance plasma\n")):
        rows = []
        for steps in (512, 1024, 2048):
            try:
                res = lab.run(f"a6_{label}_{steps}", n6, a3, steps=steps, los=(8, 24, 48),
                              table=table, collision=collision,
                              extra_ic="cdm-beta 1e-5 0 0\n" + ic_extra)
            except RuntimeError as err:
                rows.append({"steps": steps, "error": str(err)[:300]})
                continue
            rows.append({"steps": steps, "max_abs_gauss": res["max_abs_gauss"],
                         "max_codazzi": res["max_codazzi"],
                         "initial_shear": frobenius(vec(res["initial"]["shear"])),
                         "T2": real_modes(res["los"], 2, 0).tolist(),
                         "E2": real_modes(res["los"], 2, 2).tolist()})
        good = [r for r in rows if "error" not in r]
        orders = {}
        if len(good) == 3:
            for key in ("max_abs_gauss", "max_codazzi"):
                orders[key] = [math.log2(good[i][key] / good[i + 1][key]) for i in range(2)]
            for key in ("T2", "E2"):
                d1 = np.linalg.norm(np.array(good[0][key]) - np.array(good[1][key]))
                d2 = np.linalg.norm(np.array(good[1][key]) - np.array(good[2][key]))
                orders[key + "_pair"] = math.log2(d1 / d2)
        closure[label] = {"rows": rows, "observed_orders": orders}
    report["A6_closure_order"] = closure
    return report


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("stage", choices=["transfer", "twist", "audit"])
    add_arguments(ap)
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=False)
    tools = Tools(a)
    report = {"transfer": stage_transfer, "twist": stage_twist, "audit": stage_audit}[a.stage](
        tools, a)
    with open(a.out, "x") as f:
        json.dump(report, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    main()
