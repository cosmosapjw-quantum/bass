#!/usr/bin/env python3
"""Build the revised native dossier volumes; no scientific computation is run."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
import shutil
import subprocess
import time

ROOT = Path(__file__).resolve().parent
BUILD = ROOT.parent / "build_dossier"
BUILD.mkdir(exist_ok=True)
env = os.environ.copy()
if Path("/usr/share/texmf").is_dir() and Path("/usr/share/texlive/texmf-dist").is_dir():
    env["TEXMF"] = "{/usr/share/texmf,/usr/share/texlive/texmf-dist}"
formats = BUILD / "formats"
formats.mkdir(exist_ok=True)
env["TEXFORMATS"] = str(formats) + ":" + env.get("TEXFORMATS", "")
if not shutil.which("xelatex"):
    raise SystemExit("BLOCKED: XeLaTeX is required")
fmt = subprocess.run(["kpsewhich", "-format=fmt", "xelatex.fmt"], env=env,
                     capture_output=True, text=True).stdout.strip()
if not fmt:
    command = ["xetex", "-ini", "-etex", "-interaction=nonstopmode", "-halt-on-error",
               "-jobname=xelatex", "xelatex.ini"]
    with (BUILD / "format_creation.log").open("wb") as log:
        result = subprocess.run(command, cwd=formats, env=env, stdout=log, stderr=subprocess.STDOUT)
    (BUILD / "FORMAT_CREATION.json").write_text(json.dumps({"command": command,
        "exit_code": result.returncode, "scope": "local build format only; no system configuration changes"}, indent=2))
    if result.returncode:
        print((BUILD / "format_creation.log").read_text(errors="replace")[-9000:])
        raise SystemExit(result.returncode)

def build(source):
    dest = BUILD / source.stem
    dest.mkdir(exist_ok=True)
    record = {"source": source.name, "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(), "steps": []}
    command = ["xelatex", "-no-pdf", "-recorder", "-interaction=nonstopmode", "-halt-on-error", "-file-line-error",
               "-output-directory=" + str(dest), str(source)]
    for i in range(1, 4):
        start = time.monotonic()
        with (dest / f"compile_{i}.log").open("wb") as log:
            process = subprocess.run(command, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
        record["steps"].append({"command": command, "exit_code": process.returncode,
                                "seconds": time.monotonic() - start, "log": f"compile_{i}.log"})
        if process.returncode:
            record["status"] = "BUILD_FAILED"
            record["error_tail"] = (dest / f"compile_{i}.log").read_text(errors="replace")[-3500:]
            return record
    conversion = ["xdvipdfmx", "-o", str(dest / (source.stem + ".pdf")), str(dest / (source.stem + ".xdv"))]
    with (dest / "conversion.log").open("wb") as output:
        converted = subprocess.run(conversion, cwd=ROOT, env=env, stdout=output, stderr=subprocess.STDOUT)
    record["conversion"] = {"command": conversion, "exit_code": converted.returncode}
    if converted.returncode:
        record["status"] = "CONVERSION_FAILED"
        return record
    log = (dest / (source.stem + ".log")).read_text(errors="replace")
    record.update(undefined_references="There were undefined references" in log,
                  duplicate_labels="There were multiply-defined labels" in log,
                  missing_glyphs=log.count("Missing character"),
                  remaining_rerun_warning="Label(s) may have changed" in log or "Rerun to get" in log,
                  overfull_hboxes=log.count("Overfull \\hbox"),
                  overfull_vboxes=log.count("Overfull \\vbox"),
                  warnings=[line for line in log.splitlines() if "Warning:" in line])
    pdf = dest / (source.stem + ".pdf")
    record["pdf"] = {"path": str(pdf), "bytes": pdf.stat().st_size,
                     "sha256": hashlib.sha256(pdf.read_bytes()).hexdigest()}
    record["status"] = "BUILD_OK" if not (record["undefined_references"] or record["duplicate_labels"] or
                        record["missing_glyphs"] or record["remaining_rerun_warning"]) else "VALIDATION_FAILED"
    return record

with ThreadPoolExecutor(max_workers=3) as executor:
    records = list(executor.map(build, sorted(ROOT.glob("Dossier_*.tex"))))
(BUILD / "BUILD_RESULTS.json").write_text(json.dumps(records, indent=2))
print(json.dumps(records, indent=2))
raise SystemExit(0 if all(x["status"] == "BUILD_OK" for x in records) else 1)
