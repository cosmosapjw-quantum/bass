#!/usr/bin/env python3
"""Discriminating controls for the bounded document validator, not physics tests."""
from pathlib import Path
import argparse
import importlib.util
import json
import shutil
import tempfile
import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
spec = importlib.util.spec_from_file_location("fbc_check", ROOT / "scripts/check_rkte_fbc_contract.py")
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
FBC = Path("research/r162_full_boltzmann_completion")
FILES = [Path("docs/full-boltzmann-contract.json"), FBC / "DAG.yaml",
         FBC / "VALIDATION_MATRIX.md", module.PLAN,
         module.REV / "THEORY_TRANSFER_REQUIREMENTS.json", module.REV / "R166_CONTRACT_BASELINE.json"]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    controls = []
    for name, expected in [("valid", None), ("unquoted_title_comma", "unknown DAG fields"),
                           ("hard_cycle", "hard dependency cycle"),
                           ("unknown_acceptance", "unknown acceptance row"),
                           ("fixed_tolerance_changed", "protected block changed: tolerances"),
                           ("stale_loader_version", "planned loader major.minor")]:
        with tempfile.TemporaryDirectory(prefix="bass-contract-control-") as temp:
            root = Path(temp)
            for relative in FILES:
                (root / relative).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(ROOT / relative, root / relative)
            dag_path = root / FBC / "DAG.yaml"
            dag = yaml.safe_load(dag_path.read_text())
            if name == "unquoted_title_comma":
                # The real R166 flow-map title commas parsed as extra null fields.
                dag["nodes"][0]["title fragment parsed as a key"] = None
            elif name == "hard_cycle":
                dag["nodes"][0]["depends"].append(dag["nodes"][0]["id"])
            elif name == "unknown_acceptance":
                dag["nodes"][0]["acceptance"].append("SCI-NONEXISTENT-CONTROL")
            elif name == "fixed_tolerance_changed":
                target = root / "docs/full-boltzmann-contract.json"
                obj = json.loads(target.read_text())
                obj["tolerances"]["SCI1"]["value"] *= 10
                target.write_text(json.dumps(obj))
            elif name == "stale_loader_version":
                target = root / module.PLAN
                text = target.read_text()
                assert 'CONTRACT_VERSION: &str = "1.3"' in text
                target.write_text(text.replace('CONTRACT_VERSION: &str = "1.3"',
                                               'CONTRACT_VERSION: &str = "1.0"'))
            dag_path.write_text(yaml.safe_dump(dag, sort_keys=False, allow_unicode=True))
            result = module.check(root)
            matched = result["status"] == "PASS" if expected is None else (
                result["status"] == "FAIL" and any(expected in error for error in result["errors"]))
            controls.append({"case": name, "expected_error": expected,
                             "control_passed": matched, "validator_result": result})
    record = {"scope": "six document-validator controls; no numerical or physics claim",
              "status": "PASS" if all(x["control_passed"] for x in controls) else "FAIL", "controls": controls}
    output = json.dumps(record, indent=2, ensure_ascii=False)
    if args.output:
        args.output.write_text(output + "\n")
    print(output)
    return 0 if record["status"] == "PASS" else 1

if __name__ == "__main__":
    raise SystemExit(main())
