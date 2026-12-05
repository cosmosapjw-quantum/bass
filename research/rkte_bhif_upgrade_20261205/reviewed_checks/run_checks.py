#!/usr/bin/env python3
"""Run the dossier's existing finite checks with explicit process/claim status.

No scientific predicate, tolerance, grid or time interval is modified here.
PASS means only that the named script's original finite assertions hold.
The unasserted Volume IX diagnostics are available only on explicit selection.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
CASES = (
    ("X", "C1", "check_rkte_moment_transport.py"),
    ("X", "C2", "check_spin_weighted_recoupling.py"),
    ("X", "C3", "check_observer_boost.py"),
    ("X", "C4", "check_positive_filters.py"),
    ("X", "C5", "check_semidirect_bandwidth.py"),
    ("X", "C6", "check_su2_sky_projection.py"),
    ("X", "C7", "check_ix_block_spectrum.py"),
    ("XI", "H1", "check_harmonic_equation.py"),
    ("XI", "H2", "check_tensor_harmonics.py"),
    ("XI", "H3", "check_block_streaming.py"),
    ("XI", "H4", "check_plancherel_ix.py"),
    ("XI", "H5", "check_plancherel_viii.py"),
    ("XI", "H6", "check_plancherel_semidirect.py"),
    ("XI", "H7", "check_certified_traces.py"),
    ("XI", "H8", "check_vih_strip.py"),
    ("XI", "H9", "check_isotropic_sky_projection.py"),
    ("XII", "L1-L2", "check_los_bianchi_I.py"),
    ("XII", "L3", "check_observer_boost.py"),
    ("XII", "L4", "check_ix_block_rays.py"),
    ("XII", "L6", "check_spectral_superposition.py"),
    ("XII", "V1", "check_vigil_twin.py"),
)
IX_DIAGNOSTICS = (
    "check_factor_sparsity.py", "check_generic_evolution.py",
    "check_onf_identities.py", "check_pstf_hierarchy.py",
    "check_screen_rotation.py", "check_spatial_jacobi.py", "fit_onf_evolution.py",
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def run_case(case, output_dir, timeout, env):
    volume, marker, name = case
    cwd = ROOT / f"Dossier_{volume}_checks"
    source = cwd / name
    log = output_dir / f"{volume}_{marker}.log"
    argv = [sys.executable, "-u", name]
    record = {
        "volume": volume, "id": marker, "path": str(source.relative_to(ROOT)),
        "argv": argv, "cwd": str(cwd), "source_sha256": sha(source),
        "started_utc": utc_now(), "timeout_seconds": timeout,
    }
    started = time.monotonic()
    try:
        with log.open("w") as stream:
            completed = subprocess.run(argv, cwd=cwd, env=env, stdout=stream,
                                       stderr=subprocess.STDOUT, timeout=timeout)
        record["returncode"] = completed.returncode
    except subprocess.TimeoutExpired:
        record["returncode"] = None
        record["status"] = "TIMEOUT"
    except OSError as error:
        record["returncode"] = None
        record["status"] = "EXECUTION_ERROR"
        record["error"] = str(error)
    record["elapsed_seconds"] = round(time.monotonic() - started, 6)
    record["finished_utc"] = utc_now()
    text = log.read_text(errors="replace") if log.exists() else ""
    marks = re.findall(rf"^{re.escape(marker)} (PASS|FAIL|SKIP)\s*$", text, re.M)
    record["status_markers"] = marks
    if "status" not in record:
        if record["returncode"] != 0:
            record["status"] = "CHECK_FAIL" if marks == ["FAIL"] else "EXECUTION_ERROR"
        elif volume == "IX":
            record["status"] = "OBSERVED_DIAGNOSTIC"
        elif marks == ["PASS"]:
            record["status"] = "NUMERIC_CHECK_PASS"
        elif marks == ["SKIP"] and marker == "V1":
            record["status"] = "SKIP_MISSING_OPTIONAL_BINARY"
        elif marks == ["FAIL"]:
            record["status"] = "FAIL_WITH_ZERO_EXIT"
        else:
            record["status"] = "MISSING_OR_AMBIGUOUS_STATUS"
    record["log_path"] = str(log.relative_to(ROOT))
    record["log_sha256"] = sha(log) if log.exists() else None
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--groups", nargs="+", choices=("X", "XI", "XII"),
                        default=["X", "XI", "XII"])
    parser.add_argument("--include-ix-diagnostics", action="store_true")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--timeout", type=float, default=900)
    parser.add_argument("--output", default="results/current_run")
    args = parser.parse_args()
    if args.workers < 1 or args.timeout <= 0:
        parser.error("workers and timeout must be positive")
    output = ROOT / args.output
    output.mkdir(parents=True, exist_ok=False)
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    controls = {"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1", "PYTHONNOUSERSITE": "1",
                "PYTHONDONTWRITEBYTECODE": "1"}
    env.update(controls)
    cases = [case for case in CASES if case[0] in args.groups]
    if args.include_ix_diagnostics:
        cases += [("IX", name.removesuffix(".py"), name) for name in IX_DIAGNOSTICS]
    versions = {}
    for dependency in ("numpy", "scipy", "sympy", "mpmath"):
        try:
            versions[dependency] = importlib.metadata.version(dependency)
        except importlib.metadata.PackageNotFoundError:
            versions[dependency] = None
    metadata = {
        "schema": "bass.dossier.finite-check-run.v1", "started_utc": utc_now(),
        "command": [sys.executable, *sys.argv], "python": sys.version,
        "platform": platform.platform(), "dependencies": versions,
        "controlled_environment": controls, "removed_environment": ["PYTHONPATH"],
        "runner_sha256": sha(Path(__file__)), "workers": args.workers,
        "scientific_scope": "Existing finite assertions only; no continuum, interval-rounding, general-model or BASS admission claim.",
        "unselected_ix_diagnostics": [] if args.include_ix_diagnostics else list(IX_DIAGNOSTICS),
        "input_files": [{"path": str(p.relative_to(ROOT)), "sha256": sha(p)}
                        for p in sorted(ROOT.glob("Dossier_*_checks/**/*.py"))],
        "results": [],
    }
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = [executor.submit(run_case, case, output, args.timeout, env) for case in cases]
        for future in as_completed(futures):
            record = future.result()
            metadata["results"].append(record)
            print(f"{record['volume']} {record['id']}: {record['status']} "
                  f"exit={record['returncode']} ({record['elapsed_seconds']:.1f}s)", flush=True)
            (output / "CHECK_RESULTS.json").write_text(json.dumps(metadata, indent=2) + "\n")
    metadata["finished_utc"] = utc_now()
    counts = {}
    for record in metadata["results"]:
        counts[record["status"]] = counts.get(record["status"], 0) + 1
    metadata["counts"] = counts
    acceptable = {"NUMERIC_CHECK_PASS", "OBSERVED_DIAGNOSTIC", "SKIP_MISSING_OPTIONAL_BINARY"}
    metadata["runner_success"] = all(r["status"] in acceptable for r in metadata["results"])
    (output / "CHECK_RESULTS.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(counts), flush=True)
    return 0 if metadata["runner_success"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
