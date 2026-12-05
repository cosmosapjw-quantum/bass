#!/usr/bin/env python3
"""Reproduce and repair the original FAIL-with-zero-exit defect.

The XI H4 numerical calculation is executed twice. In a disposable in-memory
copy only, its existing cumulative `ok = True` is initialized to False.
No result, tolerance or reference value is altered. The original script must
print H4 FAIL with exit 0; the reviewed script must print H4 FAIL with exit 1.
This validates failure signalling, not any new mathematical assertion.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
ORIGINAL = ROOT / "original_checks/Dossier_XI_checks/check_plancherel_ix.py"
REVIEWED = ROOT / "Dossier_XI_checks/check_plancherel_ix.py"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path,
                        help="New output directory, absolute or relative to this script; existing paths are never overwritten")
    args = parser.parse_args()
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
    output = (ROOT / (args.output or Path("results") / f"failure_exit_replay_{stamp}")).resolve()
    output.mkdir(parents=True, exist_ok=False)
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    env.update({"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1", "PYTHONDONTWRITEBYTECODE": "1",
                "PYTHONNOUSERSITE": "1"})
    results = []
    for label, path, expected_exit in (("original", ORIGINAL, 0), ("reviewed", REVIEWED, 1)):
        source = path.read_text()
        if source.count("ok = True\n") != 1:
            raise ValueError("Failure control requires the single original cumulative predicate initializer")
        mutant = source.replace("ok = True\n", "ok = False  # failure-signalling control only\n", 1)
        # __file__ retains the source location, hence the unchanged local helper import.
        namespace = {"__name__": "__main__", "__file__": str(path)}
        wrapper = "exec(compile(" + repr(mutant) + ", " + repr(str(path)) + ", 'exec'), " + repr(namespace) + ")"
        started = time.monotonic()
        completed = subprocess.run([sys.executable, "-c", wrapper], cwd=path.parent,
                                   env=env, text=True, capture_output=True, timeout=120)
        text = completed.stdout + completed.stderr
        log = output / f"{label}.log"
        log.write_text(text)
        result = {"case": label, "source_path": str(path),
                  "source_sha256": hashlib.sha256(source.encode()).hexdigest(),
                  "in_memory_mutant_sha256": hashlib.sha256(mutant.encode()).hexdigest(),
                  "mutation": "Initialize existing cumulative ok predicate to False; preserve all numerical calculation and tolerances",
                  "returncode": completed.returncode, "expected_returncode": expected_exit,
                  "elapsed_seconds": time.monotonic() - started,
                  "status_line": re.findall(r"^H4 (PASS|FAIL)\s*$", text, re.M),
                  "log": os.path.relpath(log, ROOT), "log_sha256": hashlib.sha256(log.read_bytes()).hexdigest()}
        result["matches_expected_control"] = result["status_line"] == ["FAIL"] and completed.returncode == expected_exit
        results.append(result)
        print(f"{label}: {result['status_line']} exit={completed.returncode}; expected exit={expected_exit}", flush=True)
    record = {"schema": "bass.dossier.failure-exit-control.v1",
              "performed_utc": datetime.now(timezone.utc).isoformat(),
              "output_directory": str(output),
              "python": sys.version, "results": results,
              "passed": all(r["matches_expected_control"] for r in results),
              "nonclaim": "Control-flow defect reproduction only; deliberately forced FAIL is not an observed failure of H4 physics."}
    (output / "RESULTS.json").write_text(json.dumps(record, indent=2) + "\n")
    print(f"Evidence: {output}", flush=True)
    return 0 if record["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
