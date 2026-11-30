#!/usr/bin/env python3
"""R153 V1: legacy byte identity of the homogeneous_sky CLI.

Runs the same pre-R153 command lines with the parent-commit binary (--head) and
with the R153 binary (--new) and compares every output file byte for byte.
`run.txt` is compared after dropping the lines that carry wall-clock times, the
thread count and the argument vector (which contains the output path).

The cases exercise each solver path that R153 threads its extensions through:
tracer and active geometry, both dust initializations (opposed, Codazzi coflow),
neutrinos, Lambda, the three photon routes, the ionization table with and without
matched recombination, species-thermal, partitioned species-SDIRK (uniform and on
a supplied grid), the line-of-sight replay and the spectral/frequency/temperature
replays.
"""
import argparse
import hashlib
import json
import math
import os
import subprocess

VOLATILE = ("argv=", "los_seconds=", "los_threads=", "spectral_wall_s=",
            "frequency_wall_s=", "temperature_wall_s=")

LIE_VIIH = "shear 0 1e-2 -1e-2 0 0 0\nn 0 0.01 0.01 0 0 0\na 0.005 0 0\n"
# Class B with off-diagonal shear: a nonzero Codazzi flux (coflow initialization).
LIE_V_FLUX = "shear 2e-3 -1e-3 -1e-3 1.5e-3 0 0\nn 0 0 0 0 0 0\na 0.02 0 0\n"
SPECIES = ("rec_species_reference_v1\nf_he 0.08\nhelium neutral\n"
           "eta x_hi x_heii x_heiii w_k n_h_m3 h_s tr_k\n"
           "0 0.2 0 0 1800 1000000 1e-12 1000\n"
           "0.01 0.3 0 0 1700 {!r} 9.84e-13 {!r}\n").format(
               1e6 * math.exp(-0.03), 1000.0 * math.exp(-0.01))
GRID = "eta\n0\n0.001\n0.0025\n0.004\n0.0055\n0.007\n0.0085\n0.0095\n0.01\n"


def cases(repo, work):
    table = os.path.join(repo, "research/r109_native_sky/hyrec_1100/hyrec_xe.tsv")
    files = {"viih.lie": LIE_VIIH, "v_flux.lie": LIE_V_FLUX,
             "species.tsv": SPECIES, "grid.tsv": GRID}
    for name, text in files.items():
        with open(os.path.join(work, name), "x") as f:
            f.write(text)
    p = lambda name: os.path.join(work, name)
    recoil = ["--lie-ic", p("viih.lie"), "--duration", "0.5", "--steps", "24",
              "--nmu", "12", "--nphi", "28", "--lmax", "4", "--feedback", "recoil",
              "--dust-fraction", "0.7554963357761493", "--baryon-fraction", "0.157",
              "--dust-beta", "1e-3,0,0", "--neutrino-fraction", "0.40891358316585885",
              "--omega-lambda", "1.2329076547173954e-09", "--ionization", table,
              "--n-h-emit-m3", "253202790.82151973", "--h-emit-s", "5.148602492099132e-14",
              "--collision", "sdirk2", "--lie-update", "congruence",
              "--observer-frame", "host", "--los-lmax", "12"]
    matched = ["--recombination", "matched", "--t-unit-k", repr(2.72548 * 1101.0)]
    species = ["--family", "I", "--shear", "0.005", "--duration", "0.01", "--steps", "8",
               "--nmu", "8", "--nphi", "16", "--feedback", "recoil", "--dust-fraction", "0.8",
               "--baryon-fraction", "0.157", "--dust-beta", "0.002,0,0",
               "--lie-update", "congruence", "--species-reference", p("species.tsv")]
    return {
        "tracer_scattering": ["--family", "VIIh", "--shear", "0.05", "--tau", "0.06",
                              "--electron-beta", "0.1,0,0", "--observer-beta", "0.02,0,0.01"],
        "tracer_ix": ["--family", "IX", "--shear", "0.04", "--steps", "12"],
        "active_opposed": ["--family", "VIII", "--shear", "0.05", "--feedback", "active",
                           "--dust-fraction", "0.3", "--dust-beta", "0.05,0.01,0",
                           "--neutrino-fraction", "0.4", "--omega-lambda", "0.01",
                           "--lie-update", "congruence", "--los-lmax", "8",
                           "--expansion-equation", "gauss-reduced"],
        "active_coflow": ["--lie-ic", p("v_flux.lie"), "--feedback", "active",
                          "--dust-fraction", "0.4", "--baryon-fraction", "0.2",
                          "--neutrino-fraction", "0.3", "--duration", "0.3", "--steps", "20"],
        "active_harmonic": ["--family", "VI0", "--shear", "0.03", "--feedback", "active",
                            "--dust-fraction", "0.2", "--neutrino-fraction", "0.4",
                            "--route", "harmonic", "--harmonic-lmax", "8"],
        "recoil_table_rays": recoil,
        "recoil_matched_rays": recoil + matched,
        "recoil_matched_harmonic": recoil + matched + ["--route", "harmonic",
                                                       "--harmonic-lmax", "10"],
        "recoil_table_continuum": recoil + ["--route", "harmonic-continuum",
                                            "--harmonic-lmax", "8",
                                            "--harmonic-work-lmax", "12"],
        "recoil_replays": recoil + ["--spectral-moments", "rays", "--frequency-bins", "24",
                                    "--temperature-mixture", "8"],
        "recoil_spectral_harmonic": recoil + ["--spectral-moments", "harmonic",
                                              "--spectral-lmax", "6"],
        "species_thermal": species + ["--recombination", "species-thermal"],
        "species_sdirk": species + ["--recombination", "species-sdirk",
                                    "--collision", "sdirk2", "--route", "harmonic",
                                    "--harmonic-lmax", "4"],
        "species_sdirk_grid": species + ["--recombination", "species-sdirk",
                                         "--collision", "sdirk2",
                                         "--species-step-grid", p("grid.tsv")],
    }


def digest(path, name):
    with open(os.path.join(path, name), "rb") as f:
        data = f.read()
    if name == "run.txt":
        data = b"\n".join(line for line in data.split(b"\n")
                          if not line.startswith(tuple(v.encode() for v in VOLATILE)))
    return hashlib.sha256(data).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--head", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--repo", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=False)
    sha = lambda path: hashlib.sha256(open(path, "rb").read()).hexdigest()
    report = {"schema": "bass.r153.legacy_identity/1", "head_sha256": sha(a.head),
              "new_sha256": sha(a.new), "volatile_run_txt_keys": VOLATILE, "cases": {}}
    ok = True
    for name, args in cases(a.repo, a.work).items():
        dirs = {}
        for tag, binary in (("head", a.head), ("new", a.new)):
            dirs[tag] = os.path.join(a.work, f"{name}_{tag}")
            subprocess.run([binary, "--out", dirs[tag]] + args, check=True,
                           capture_output=True, text=True)
        listing = {tag: sorted(os.listdir(d)) for tag, d in dirs.items()}
        same_files = listing["head"] == listing["new"]
        differing = [f for f in listing["head"] if f in listing["new"]
                     and digest(dirs["head"], f) != digest(dirs["new"], f)]
        identical = same_files and not differing
        ok &= identical
        report["cases"][name] = {
            "arguments": [x.replace(a.work, "$WORK").replace(a.repo, "$REPO") for x in args],
            "files": {f: digest(dirs["new"], f) for f in listing["new"]},
            "same_file_set": same_files, "differing_files": differing,
            "identical": identical}
        print(name, "IDENTICAL" if identical else f"DIFFERENT {differing}",
              len(listing["new"]), "files", flush=True)
    report["all_identical"] = ok
    with open(a.out, "x") as f:
        json.dump(report, f, indent=1)
    raise SystemExit(0 if ok else 1)


if __name__ == "__main__":
    main()
