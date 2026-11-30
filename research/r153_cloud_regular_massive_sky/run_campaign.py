#!/usr/bin/env python3
"""R153 validation campaign: regular-mode initial data, early starts and massive
species through the three producers (REC history, REI reionization, BASS sky).

Stages (one JSON report each):

chain   V4/V5. One regular history from z0 = 1e5 to 0, and for a ladder of
        restart redshifts z1 on the same step grid: the segment z0 -> z1, a fresh
        regular start at z1 on the evolved algebra, and a zero-shear start there.
        Reported: distance of the evolved state from the regular state of its own
        algebra, and the replayed a_lm (l >= 2) of both restarts against the
        reference history.
atlas   V10. Regular histories from z = 1e4 to 0 on a generically rotated
        representative of every Bianchi type, on rays and on the spin-harmonic
        hierarchy.
massive V6/V7. Massive neutrinos (0.06 eV single state; three states of 0.1 eV)
        against the Friedmann quadrature and against the massless history.
long    V10/V11. z = 1e5 -> 0 on VII_h with a CDM-plasma relative velocity (tilt
        at zero net flux), the REC early history, the REI
        reionization merge, matched recombination and a massive state; time
        refinement, cross-route and physics switches.
controls Raychaudhuri against Gauss-reduced expansion; the shear and balance
        momentum closures on an early slice; refinement of the z = 1e5 start in
        time and in the Lagrangian mesh.

Every number is read from files written by the binaries in this run.
"""
import argparse
import json
import math
import os

from r153_common import (BARYON_FRACTION, F_HE, FERMI_MASSLESS, K_B_EV, NU_RATIO,
                         OMEGA_GAMMA, T_CMB, T_NU0_K, Z_DEC, Tools, add_arguments, bass_args,
                         cl_table, component_gaps, composition, expansion_squared,
                         fermi_energy, frobenius, initial_file, max_rel, mode_scale,
                         read_table, rotate, vec)

ELLS = [2, 3, 4, 6, 8, 12, 16, 24, 32]


def mu_today(mass_ev):
    return mass_ev / (K_B_EV * T_NU0_K)


def summary(r):
    out = {"seconds": r["seconds"], "max_abs_gauss": r["max_abs_gauss"],
           "max_codazzi": r["max_codazzi"], "max_jacobi": r["max_jacobi"],
           "proper_depth": r["proper_depth"],
           "lie_type": [r["run"]["lie_type_initial"], r["run"]["lie_type_final"]],
           "lie_h": [r["run"]["lie_h_initial"], r["run"]["lie_h_final"]]}
    if "final" in r:
        f = r["final"]
        out.update({"final_shear_norm": frobenius(vec(f["shear"])),
                    "final_curvature_k": float(f["curvature_k"]),
                    "final_hubble_ratio": float(f["hubble_ratio"]),
                    "final_omega": {k: float(f["omega_" + k]) for k in
                                    ("photon", "neutrino", "massive", "dust", "lambda")}})
    return out


def restart_composition(final):
    g, nu, d = (float(final["omega_photon"]), float(final["omega_neutrino"]),
                float(final["omega_dust"]))
    return {"dust_fraction": d / (d + g + nu), "neutrino_fraction": nu / (g + nu),
            "omega_lambda": float(final["omega_lambda"])}


def stage_chain(tools, a):
    z0, steps0 = 1.0e5, a.chain_steps
    deta = math.log(1.0 + z0) / steps0
    los = (32, 48, 96)
    report = {"schema": "bass.r153.start_independence/1", **tools.provenance(),
              "z0": z0, "steps0": steps0, "d_eta": deta, "los_lmax": los[0],
              "suppression_exponent": 2.5, "z_dec_nominal": Z_DEC, "algebras": {}}
    algebras = {
        "VII0": rotate([0.0, 2.4e-5, 1.6e-5, 0, 0, 0], [0.0, 0, 0]),
        "VIIh": rotate([0.0, 2.4e-5, 1.6e-5, 0, 0, 0],
                       [math.sqrt(0.25 * 2.4e-5 * 1.6e-5), 0, 0]),
    }
    table0, rep0 = tools.rec_table(z0, "chain_rec_z0.tsv")
    comp0 = composition(z0)
    for name, (n6, a3) in algebras.items():
        ic0 = initial_file(os.path.join(tools.work, f"chain_{name}_z0.ic"), n6, a3)
        ref = tools.run(f"chain_{name}_ref", bass_args(
            ic0, math.log(1.0 + z0), steps0, comp0, table0, rep0["n_h_emit_m3"],
            rep0["reference_h_emit_s"], los=los))
        rows = []
        for target in a.chain_targets:
            k = round(math.log((1.0 + z0) / (1.0 + target)) / deta)
            z1 = (1.0 + z0) * math.exp(-k * deta) - 1.0
            tag = f"chain_{name}_k{k}"
            seg = tools.run(tag + "_segment", bass_args(
                ic0, math.log((1.0 + z0) / (1.0 + z1)), k, comp0, table0,
                rep0["n_h_emit_m3"], rep0["reference_h_emit_s"], los=None))
            final = seg["final"]
            comp1 = restart_composition(final)
            table1, rep1 = tools.rec_table(z1, tag + "_rec.tsv")
            h1 = rep0["reference_h_emit_s"] * float(final["hubble_ratio"])
            n1, a1 = vec(final["n"]), vec(final["a"])
            common = (math.log(1.0 + z1), steps0 - k, comp1, table1, rep1["n_h_emit_m3"], h1)
            regular = tools.run(tag + "_regular", bass_args(
                initial_file(os.path.join(tools.work, tag + "_regular.ic"), n1, a1),
                *common, los=los))
            zero = tools.run(tag + "_zero", bass_args(
                initial_file(os.path.join(tools.work, tag + "_zero.ic"), n1, a1,
                             shear=[0.0] * 6),
                *common, los=los))
            target_shear = vec(regular["initial"]["shear"])
            evolved = vec(final["shear"])
            psi = vec(regular["initial"]["neutrino_quadrupole"])
            pi_nu = vec(final["neutrino_pi_over_e"])
            pi_gamma = vec(final["photon_pi_over_e"])
            depth = seg["diag_header"]["proper_depth"]
            rows.append({
                "z1": z1, "segment_steps": k,
                "thomson_rate_per_efold_at_z1":
                    (seg["diag"][-1][depth] - seg["diag"][-2][depth]) / deta,
                "regular_c_sigma": float(regular["initial"]["regular_c_sigma"]),
                "regular_r_psi": float(regular["initial"]["regular_r_psi"]),
                "matter_to_radiation": float(regular["initial"]["matter_to_radiation"]),
                "shear_tracking_gap":
                    frobenius([x - y for x, y in zip(evolved, target_shear)])
                    / frobenius(target_shear),
                "neutrino_stress_tracking_gap":
                    frobenius([x + 8.0 / 15.0 * y for x, y in zip(pi_nu, psi)])
                    / (8.0 / 15.0 * frobenius(psi)),
                "photon_stress_over_neutrino_stress": frobenius(pi_gamma) / frobenius(pi_nu),
                "h_gap_bass_vs_reference": h1 / rep1["reference_h_emit_s"] - 1.0,
                "alm_gap_regular_restart": max_rel(ref["los"], regular["los"], 2, los[0]),
                "alm_gap_zero_shear_restart": max_rel(ref["los"], zero["los"], 2, los[0]),
                "teb_gap_regular_restart": component_gaps(ref["los"], regular["los"], 2, los[0]),
                "teb_gap_zero_shear_restart": component_gaps(ref["los"], zero["los"], 2, los[0]),
                "irregular_suppression_to_decoupling": ((1.0 + Z_DEC) / (1.0 + z1)) ** 2.5,
                "restart_max_abs_gauss": regular["max_abs_gauss"],
                "restart_max_codazzi": regular["max_codazzi"],
            })
            print(name, json.dumps(rows[-1]), flush=True)
        report["algebras"][name] = {"n": n6, "a": a3, "reference": summary(ref),
                                    "alm_scale_l2_lmax": mode_scale(ref["los"], 2, los[0]),
                                    "reference_cl": cl_table(ref, ELLS), "ladder": rows}
    return report


ATLAS = [  # name, N eigenvalues, A_1 (unit scale; h = A^2/(n2 n3))
    ("I", [0, 0, 0], 0.0), ("II", [1, 0, 0], 0.0), ("VI0", [0, 1, -1], 0.0),
    ("VII0", [0, 1.2, 0.8], 0.0), ("VIII", [-1, 1.2, 0.8], 0.0), ("IX", [1, 1.3, 0.7], 0.0),
    ("V", [0, 0, 0], 1.0), ("IV", [0, 0, 1], 1.0), ("VIh", [0, 1, -1], 0.5),
    ("III", [0, 1, -1], 1.0), ("VIstar", [0, 1, -1], 1.0 / 3.0),
    ("VIIh", [0, 1.2, 0.8], math.sqrt(0.25 * 0.96)),
]


def stage_atlas(tools, a):
    z0, steps, scale, los = 1.0e4, a.atlas_steps, 1.0e-4, (32, 48, 96)
    table, rep = tools.rec_table(z0, "atlas_rec.tsv")
    comp = composition(z0)
    report = {"schema": "bass.r153.regular_atlas/1", **tools.provenance(), "z0": z0,
              "steps": steps, "structure_scale_at_z0": scale, "rotation_rpy": [0.7, -0.4, 1.9],
              "composition": comp, "los_lmax": los[0], "harmonic_lmax": 16, "families": {}}
    for name, diag, a1 in ATLAS:
        n6, a3 = rotate([scale * x for x in diag] + [0, 0, 0], [scale * a1, 0, 0])
        ic = initial_file(os.path.join(tools.work, f"atlas_{name}.ic"), n6, a3)

        def args(extra):
            return bass_args(ic, math.log(1.0 + z0), steps, comp, table, rep["n_h_emit_m3"],
                             rep["reference_h_emit_s"], los=los, extra=extra)

        rays = tools.run(f"atlas_{name}_rays", args([]))
        harmonic = tools.run(f"atlas_{name}_harmonic",
                             args(["--route", "harmonic", "--harmonic-lmax", "16"]))
        amplitude = mode_scale(rays["los"], 2, los[0])
        entry = {"n": n6, "a": a3, **summary(rays),
                 "codazzi_rank": int(rays["initial"]["codazzi_rank"]),
                 "regular_c_sigma": float(rays["initial"]["regular_c_sigma"]),
                 "regular_r_psi": float(rays["initial"]["regular_r_psi"]),
                 "initial_shear_norm": frobenius(vec(rays["initial"]["shear"])),
                 "initial_curvature_stf_norm": float(rays["initial"]["curvature_stf_norm"]),
                 "max_abs_alm_l2_lmax": amplitude,
                 "max_abs_alm_by_l": {str(l): mode_scale(rays["los"], l, l) for l in ELLS},
                 "cl": cl_table(rays, ELLS),
                 "harmonic_seconds": harmonic["seconds"],
                 "harmonic_max_abs_gauss": harmonic["max_abs_gauss"],
                 "route_gap_l2_16": max_rel(rays["los"], harmonic["los"], 2, 16)
                 if amplitude > 1e-12 else None,
                 "route_gap_teb_l2_16": component_gaps(rays["los"], harmonic["los"], 2, 16)}
        report["families"][name] = entry
        print(name, entry["lie_type"], "rank", entry["codazzi_rank"],
              "max|a_lm|", amplitude, "route gap", entry["route_gap_l2_16"],
              f"{rays['seconds']:.1f}s/{harmonic['seconds']:.1f}s", flush=True)
    return report


def hubble_gap(result, z0, mus):
    """max |H_BASS/H_reference - 1| along the history (FLRW limit)."""
    c, worst = result["diag_header"], 0.0
    e0 = expansion_squared(z0, mus)
    for r in result["diag"]:
        z = (1.0 + z0) * math.exp(-r[c["eta"]]) - 1.0
        reference = math.sqrt(expansion_squared(z, mus) / e0)
        worst = max(worst, abs(r[c["hubble_ratio"]] / reference - 1.0))
    return worst


def stage_massive(tools, a):
    z0, steps, los = 1.0e4, a.atlas_steps, (32, 48, 96)
    table, rep = tools.rec_table(z0, "massive_rec.tsv")
    cases = {"massless": [], "one_state_0.06eV": [mu_today(0.06)],
             "three_states_0.1eV": [mu_today(0.1)] * 3}
    report = {"schema": "bass.r153.massive/1", **tools.provenance(), "z0": z0, "steps": steps,
              "t_nu0_k": T_NU0_K, "momentum_nodes": 16, "direction_grid": [8, 16],
              "cases": {}}
    flat = initial_file(os.path.join(tools.work, "massive_flat.ic"), [0.0] * 6, [0.0] * 3)
    n6, a3 = rotate([0.0, 1.2e-4, 0.8e-4, 0, 0, 0], [0.0, 0, 0])
    curved = initial_file(os.path.join(tools.work, "massive_vii0.ic"), n6, a3)
    baseline = None
    for name, mus in cases.items():
        comp = composition(z0, mus)

        def args(ic, n, los):
            return bass_args(ic, math.log(1.0 + z0), n, comp, table, rep["n_h_emit_m3"],
                             comp["h_s"], los=los)

        entry = {"mu_today": mus, "composition": comp}
        gaps = []
        for n in (steps, 2 * steps):
            r = tools.run(f"massive_{name}_flat_{n}", args(flat, n, None))
            gaps.append(hubble_gap(r, z0, mus))
        entry["flrw_hubble_gap"] = {"steps": [steps, 2 * steps], "max_rel": gaps,
                                    "order": math.log2(gaps[0] / gaps[1])}
        entry["flrw_max_abs_gauss"] = r["max_abs_gauss"]
        if mus:
            e2_today = expansion_squared(0.0, mus)
            omega_h2 = (OMEGA_GAMMA * NU_RATIO / 3.0 * sum(fermi_energy(m) for m in mus)
                        / FERMI_MASSLESS)
            omega_bass = float(r["final"]["omega_massive"])
            _, rows = read_table(os.path.join(r["dir"], "massive.tsv"))
            entry["omega_massive_today"] = {"bass": omega_bass, "quadrature": omega_h2 / e2_today,
                                            "relative_gap": omega_bass * e2_today / omega_h2 - 1.0}
            entry["w_initial_final"] = [rows[0][5], rows[-1][5]]
            entry["sum_mass_ev_over_omega_h2"] = (
                sum(m * K_B_EV * T_NU0_K for m in mus) / omega_h2)
        sky = tools.run(f"massive_{name}_vii0", args(curved, steps, los))
        entry["vii0"] = {**summary(sky), "cl": cl_table(sky, ELLS)}
        if baseline is None:
            baseline = sky
        else:
            entry["vii0"]["alm_gap_vs_massless_l2_32"] = max_rel(
                baseline["los"], sky["los"], 2, 32)
            entry["vii0"]["cl_tt_ratio_vs_massless"] = {
                str(l): sky["los_cl"][l][0] / baseline["los_cl"][l][0] for l in ELLS}
            entry["vii0"]["final_shear_ratio_vs_massless"] = (
                frobenius(vec(sky["final"]["shear"]))
                / frobenius(vec(baseline["final"]["shear"])))
        report["cases"][name] = entry
        print(name, json.dumps({k: v for k, v in entry.items()
                                if k not in ("composition", "vii0")}), flush=True)
    return report


def depth_since(result, z0, z):
    """Thomson depth from redshift z to the end (linear in eta between steps)."""
    c = result["diag_header"]
    eta = math.log((1.0 + z0) / (1.0 + z))
    rows = result["diag"]
    i = max(k for k in range(len(rows) - 1) if rows[k][c["eta"]] <= eta)
    lo, hi = rows[i], rows[i + 1]
    t = (eta - lo[c["eta"]]) / (hi[c["eta"]] - lo[c["eta"]])
    at = lo[c["proper_depth"]] + t * (hi[c["proper_depth"]] - lo[c["proper_depth"]])
    return rows[-1][c["proper_depth"]] - at


def stage_long(tools, a):
    z0, steps, los = 1.0e5, a.long_steps, (64, 96, 192)
    mus = [mu_today(0.06)]
    comp = composition(z0, mus)
    rec_table, rec = tools.rec_table(z0, "long_rec.tsv")
    merged, rei = tools.rei_merge(rec_table, z0, "long_rec_rei.tsv")
    n6, a3 = rotate([0.0, 2.4e-5, 1.6e-5, 0, 0, 0],
                    [math.sqrt(0.25 * 2.4e-5 * 1.6e-5), 0, 0])
    # Tilt of an early slice: a CDM velocity balanced by the photon-baryon plasma
    # (zero net flux). 'codazzi shear' would need |Sigma| ~ momentum/|N| ~ 1 here.
    tilt = "cdm-beta 3e-4 1e-4 -2e-4\ncodazzi balance plasma\n"
    ic = initial_file(os.path.join(tools.work, "long_viih_tilt.ic"), n6, a3, extra=tilt)
    matched = ["--recombination", "matched", "--t-unit-k", repr(T_CMB * (1.0 + z0)),
               "--recombination-stop-eta", repr(math.log((1.0 + z0) / 21.0))]
    host = ["--observer-frame", "host"]

    def args(table, n, extra):
        return bass_args(ic, math.log(1.0 + z0), n, comp, table, rec["n_h_emit_m3"],
                         comp["h_s"], los=los, extra=host + extra)

    plan = {
        "main": (merged, steps, matched),
        "refined": (merged, 2 * steps, matched),
        "harmonic24": (merged, steps,
                       matched + ["--route", "harmonic", "--harmonic-lmax", "24"]),
        "table_only": (merged, steps, []),
        "no_reionization": (rec_table, steps, matched),
    }
    runs = {}
    for name, (table, n, extra) in plan.items():
        runs[name] = tools.run("long_" + name, args(table, n, extra))
        print(name, f"{runs[name]['seconds']:.1f}s", "gauss", runs[name]["max_abs_gauss"],
              "codazzi", runs[name]["max_codazzi"], flush=True)
    main = runs["main"]
    keys = ["frame_photon_energy_beta", "frame_radiation_energy_beta", "frame_host_beta",
            "frame_spectator_beta", "local_boost_observer_vs_radiation",
            "global_tilt_host_vs_radiation", "delta_xe_final", "massive_omega_final",
            "massive_w_final", "los_max_landing_error", "initial_codazzi_closure",
            "initial_codazzi_rank"]
    _, recomb = read_table(os.path.join(main["dir"], "recombination.tsv"))
    peak = max(recomb, key=lambda r: abs(r[2]))
    with open(ic) as f:
        initial_text = f.read()
    return {
        "schema": "bass.r153.long_demo/1", **tools.provenance(), "z0": z0, "steps": steps,
        "composition": comp, "rec_report": rec, "rei_report": rei,
        "initial_file": initial_text, "initial_state": main["initial"],
        "runs": {k: summary(v) for k, v in runs.items()},
        "run_keys": {k: main["run"].get(k) for k in keys},
        "cl": cl_table(main, ELLS + [48, 64]),
        "max_abs_alm_by_l": {str(l): mode_scale(main["los"], l, l) for l in ELLS + [48, 64]},
        "depth_since_z800": {k: depth_since(v, z0, 800.0) for k, v in runs.items()},
        "depth_since_z50": {k: depth_since(v, z0, 50.0) for k, v in runs.items()},
        "delta_xe_peak": {"eta": peak[0], "z": (1.0 + z0) * math.exp(-peak[0]) - 1.0,
                          "xe_table": peak[1], "delta_xe": peak[2]},
        "alm_gaps": {
            "time_refinement_l2_64": max_rel(runs["refined"]["los"], main["los"], 2, 64),
            "time_refinement_teb": component_gaps(runs["refined"]["los"], main["los"], 2, 64),
            "cross_route_teb_l2_24": component_gaps(main["los"], runs["harmonic24"]["los"], 2, 24),
            "matched_vs_table_teb": component_gaps(main["los"], runs["table_only"]["los"], 2, 64),
            "reionization_teb": component_gaps(main["los"], runs["no_reionization"]["los"], 2, 64),
            "cross_route_l2_24": max_rel(main["los"], runs["harmonic24"]["los"], 2, 24),
            "matched_vs_table_l2_64": max_rel(main["los"], runs["table_only"]["los"], 2, 64),
            "reionization_l2_64": max_rel(main["los"], runs["no_reionization"]["los"], 2, 64)},
        "cl_tt_ratio_no_reionization": {
            str(l): runs["no_reionization"]["los_cl"][l][0] / main["los_cl"][l][0]
            for l in ELLS},
        "cl_ee_ratio_no_reionization": {
            str(l): runs["no_reionization"]["los_cl"][l][3] / main["los_cl"][l][3]
            for l in ELLS},
    }


def stage_controls(tools, a):
    """Controls behind statements of THEORY Phase 10: the expansion equation of a
    long history, the two momentum closures on an early slice, and refinement of
    an early start in time and in the Lagrangian mesh."""
    report = {"schema": "bass.r153.controls/1", **tools.provenance()}
    los = (32, 48, 96)
    # (i) Raychaudhuri against Gauss-reduced expansion, z = 1e4 -> 0.
    z0 = 1.0e4
    table, rep = tools.rec_table(z0, "controls_rec_1e4.tsv")
    comp = composition(z0)
    n6, a3 = rotate([0.0, 1.2e-4, 0.8e-4, 0, 0, 0], [0.0, 0, 0])
    ic = initial_file(os.path.join(tools.work, "controls_vii0_1e4.ic"), n6, a3)
    reference_omega_m = 0.14309694 / expansion_squared(0.0)
    report["expansion_equation"] = {"z0": z0, "steps": a.atlas_steps,
                                    "reference_omega_m_today": reference_omega_m, "runs": {}}
    for name in ("gauss-reduced", "raychaudhuri"):
        r = tools.run("controls_expansion_" + name, bass_args(
            ic, math.log(1.0 + z0), a.atlas_steps, comp, table, rep["n_h_emit_m3"],
            rep["reference_h_emit_s"], los=None, expansion=name))
        report["expansion_equation"]["runs"][name] = {
            "max_abs_gauss": r["max_abs_gauss"],
            "omega_dust_today": float(r["final"]["omega_dust"]),
            "omega_lambda_today": float(r["final"]["omega_lambda"]),
            "hubble_ratio_today": float(r["final"]["hubble_ratio"])}
    # (ii) Momentum closures for a CDM velocity on the z = 1e5 slice of the long run.
    z0 = 1.0e5
    table5, rep5 = tools.rec_table(z0, "controls_rec_1e5.tsv")
    comp5 = composition(z0)
    n6, a3 = rotate([0.0, 2.4e-5, 1.6e-5, 0, 0, 0],
                    [math.sqrt(0.25 * 2.4e-5 * 1.6e-5), 0, 0])
    report["momentum_closures"] = {"z0": z0, "cdm_beta": [3e-4, 1e-4, -2e-4], "closures": {}}
    for name in ("shear", "balance plasma"):
        ic5 = initial_file(os.path.join(tools.work, f"controls_tilt_{name.split()[0]}.ic"),
                           n6, a3, extra=f"cdm-beta 3e-4 1e-4 -2e-4\ncodazzi {name}\n")
        r = tools.run("controls_tilt_" + name.split()[0], bass_args(
            ic5, 0.009, 1, comp5, table5, rep5["n_h_emit_m3"], rep5["reference_h_emit_s"],
            los=None))
        i = r["initial"]
        report["momentum_closures"]["closures"][name] = {
            "shear_norm": frobenius(vec(i["shear"])),
            "shear_correction_norm": float(i["shear_correction_norm"]),
            "omega_matter_total": float(i["omega_matter_total"]),
            "iterations": int(i["codazzi_iterations"]),
            "balance_beta": i["balance_beta"],
            "momentum_3_omega_f": vec(i["momentum_3_omega_f"]),
            "solver_codazzi_residual": vec(i["solver_codazzi_residual"])}
    # (iii) Time refinement and (iv) mesh refinement of the z = 1e5 regular start.
    n6, a3 = rotate([0.0, 2.4e-5, 1.6e-5, 0, 0, 0], [0.0, 0, 0])
    ic5 = initial_file(os.path.join(tools.work, "controls_vii0_1e5.ic"), n6, a3)

    def early(tag, steps, grid):
        return tools.run(tag, bass_args(ic5, math.log(1.0 + z0), steps, comp5, table5,
                                        rep5["n_h_emit_m3"], rep5["reference_h_emit_s"],
                                        grid=grid, los=los))

    ladder = [640, 1280, 2560, 5120]
    runs = {n: early(f"controls_time_{n}", n, (16, 36)) for n in ladder}
    fine = runs[ladder[-1]]
    gaps = {n: component_gaps(fine["los"], runs[n]["los"], 2, 32) for n in ladder[:-1]}
    report["time_refinement"] = {
        "steps": ladder, "reference_steps": ladder[-1],
        "teb_gap_vs_reference": {str(n): g for n, g in gaps.items()},
        "max_abs_gauss": {str(n): runs[n]["max_abs_gauss"] for n in ladder},
        "observed_order_T": [math.log2(gaps[ladder[i]]["T"] / gaps[ladder[i + 1]]["T"])
                             for i in range(len(ladder) - 2)],
        "observed_order_E": [math.log2(gaps[ladder[i]]["E"] / gaps[ladder[i + 1]]["E"])
                             for i in range(len(ladder) - 2)],
        "seconds": {str(n): runs[n]["seconds"] for n in ladder}}
    meshes = [(12, 28), (16, 36), (24, 52)]
    mesh_runs = {m: (runs[1280] if m == (16, 36) else early(f"controls_mesh_{m[0]}", 1280, m))
                 for m in meshes}
    report["mesh_refinement"] = {
        "steps": 1280, "reference_mesh": list(meshes[-1]),
        "teb_gap_vs_reference": {f"{m[0]}x{m[1]}": component_gaps(
            mesh_runs[meshes[-1]]["los"], mesh_runs[m]["los"], 2, 32) for m in meshes[:-1]}}
    return report


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["chain", "atlas", "massive", "long", "controls"])
    add_arguments(ap)
    ap.add_argument("--chain-steps", type=int, default=1280)
    ap.add_argument("--chain-targets", type=float, nargs="+",
                    default=[3.0e4, 1.0e4, 5.0e3, 3.0e3, 2.0e3, 1.5e3, 1.2e3, 1.1e3])
    ap.add_argument("--atlas-steps", type=int, default=1024)
    ap.add_argument("--long-steps", type=int, default=1536)
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=False)
    tools = Tools(a)
    stages = {"chain": stage_chain, "atlas": stage_atlas, "massive": stage_massive,
              "long": stage_long, "controls": stage_controls}
    report = stages[a.stage](tools, a)
    report["helium_fraction_rec"] = F_HE
    report["baryon_fraction"] = BARYON_FRACTION
    with open(a.out, "x") as f:
        json.dump(report, f, indent=1)


if __name__ == "__main__":
    main()
