"""Bounded FBC document/graph consistency checks; does not admit scientific products."""
from __future__ import annotations
import argparse
import hashlib
import json
import re
import sys
from pathlib import Path
try:
    import yaml
except ImportError:
    raise SystemExit("BLOCKED: this development utility requires PyYAML; no scientific checks ran.")

FBC = Path("research/r162_full_boltzmann_completion")
REV = Path("research/rkte_bhif_upgrade_20261205")
PLAN = Path("docs/superpowers/plans/2026-12-02-full-boltzmann-completion.md")
MILESTONE_TITLES = {
    "M2": "tilt, observer boost, mean sky to l_max, ionization loop",
    "M5": "extensions (Mode B, exact bases, tilted perturbations)",
    "M6": "performance, API, closeout",
}
ORIGINAL_APPROVAL = "changes to the pinned rec_bianchi or rei_bianchi revisions or to those repositories"
AUTHORIZED_APPROVAL = (
    "changes to the pinned rec_bianchi or rei_bianchi production revisions; "
    "scoped repository development is authorized by the 2026-12-05 co-development request"
)

# Digests lock the complete, reviewed effective blocks. Only the documented
# AP-F5, method routing and failure changes supersede the retained R166 text.
R166_BASELINE_SHA256 = "4ef42745556034b77cc19fafbe4c225dc669ad1612ba7e8028a54175bde3a219"
FBC2_BLOCK_DIGESTS = {
    "approximation_policy": "0ed8c513e1b05cd4f02c64b7c6a0baa1ca64559c89de932a8579c6f77eb699de",
    "external_dependencies": "aa2ab12736236df44f1f55de30a926d0e8f8a168e865a8f6860e1f43c0a4be54",
    "method_qualification": "950627092707a37fab452dfafb08f3b2f2772dcd59b0268535b8c92448572eeb",
    "failure_semantics": "0e9f7f12537ea4909a980a3931dcfd92ce63736113dddfb9d6b4c7651f22fc9b",
}

def block_digest(value: object) -> str:
    data = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                      allow_nan=False)
    return hashlib.sha256(data.encode("ascii")).hexdigest()

def check(root: Path) -> dict:
    errors = []
    contract = json.loads((root/"docs/full-boltzmann-contract.json").read_text())
    dag = yaml.safe_load((root/FBC/"DAG.yaml").read_text())
    plan = (root/PLAN).read_text()
    matrix = (root/FBC/"VALIDATION_MATRIX.md").read_text()
    requirements = json.loads((root/REV/"THEORY_TRANSFER_REQUIREMENTS.json").read_text())
    milestones = dag.get("milestones", {})
    for key, milestone in milestones.items():
        extra = set(milestone) - {"title", "gate_rows"}
        if extra:
            errors.append(f"{key}: unknown milestone fields {sorted(extra)} (unquoted title comma?)")
    for key, expected_title in MILESTONE_TITLES.items():
        if milestones.get(key, {}).get("title") != expected_title:
            errors.append(f"{key}: milestone title differs from complete title")
    tasks = re.findall(r"^### Task ([A-Z]\d+\.\d+): ([^\n]+)", plan, re.M)
    ids = [x[0] for x in tasks]
    nodes = dag.get("nodes", [])
    node_ids = [x.get("id") for x in nodes]
    if len(ids) != 69 or len(set(ids)) != 69 or set(ids) != set(node_ids) or len(node_ids) != 69:
        errors.append("expected the same 69 unique task IDs in plan and DAG")
    title = dict(tasks)
    allowed = {"id","milestone","lane","title","depends","soft_depends","gate",
               "theory_ref","tier","reviewers","acceptance","rkte_requirements"}
    known_rows = {x for x in re.findall(r"^\|\s*([A-Z][A-Z0-9-]*)\s*\|", matrix, re.M) if x != "ID"}
    req_ids = {x["id"] for x in requirements["requirements"]}
    by_id = {x.get("id"): x for x in nodes}
    for n in nodes:
        key = n.get("id")
        extra = set(n)-allowed
        if extra:
            errors.append(f"{key}: unknown DAG fields {sorted(extra)} (unquoted title comma?)")
        if n.get("title") != title.get(key):
            errors.append(f"{key}: DAG title differs from complete plan title")
        for dep in n.get("depends", [])+n.get("soft_depends", []):
            if dep not in by_id:
                errors.append(f"{key}: unknown dependency {dep}")
        for row in n.get("acceptance", []):
            if row not in known_rows:
                errors.append(f"{key}: unknown acceptance row {row}")
        for req in n.get("rkte_requirements", []):
            if req not in req_ids:
                errors.append(f"{key}: unknown requirement {req}")
    visited, active = set(), set()
    def visit(k):
        if k in active:
            errors.append(f"hard dependency cycle at {k}"); return
        if k in visited or k not in by_id:
            return
        active.add(k)
        for dep in by_id[k].get("depends", []):
            visit(dep)
        active.remove(k);visited.add(k)
    for k in by_id: visit(k)
    order = [k for values in dag["execution_order"].values() for k in values]
    if len(order) != 69 or set(order) != set(node_ids):
        errors.append("execution order must contain the 69 tasks exactly once")
    rank = {k:i for i,k in enumerate(order)}
    for n in nodes:
        for dep in n.get("depends", []):
            if dep in rank and n["id"] in rank and rank[dep] >= rank[n["id"]]:
                errors.append(f"execution order violates {dep} -> {n['id']}")
    for req in requirements["requirements"]:
        for task in req.get("fbc_existing_tasks", []):
            if task not in by_id or req["id"] not in by_id[task].get("rkte_requirements", []):
                errors.append(f"{req['id']}: missing reciprocal task link {task}")
    major_minor = ".".join(contract["version"].split(".")[:2])
    declared = re.findall(r'CONTRACT_VERSION(?:\: &str)? = "([^"]+)"', plan)
    if not declared or any(v != major_minor for v in declared):
        errors.append("planned loader major.minor does not match the current contract")
    if contract["targets"]["l_max"] is not None:
        errors.append("adaptive target was replaced by a fixed cap")
    if "I_L > IND-H" in contract["targets"]["multipole_policy"]["hierarchy_order"]:
        errors.append("angular and bipolar indicators are confused")
    baseline_path = root/REV/"R166_CONTRACT_BASELINE.json"
    protected = {}
    authorized_exception = None
    if contract.get("version") != "2.0.0" or contract["authority"].get("native_compute") != "docs/native-compute-contract.json":
        errors.append("effective FBC 2.0.0 native computation authority is missing")
    if contract.get("status") != "HANDOFF_DRAFT_NOT_IMPLEMENTED":
        errors.append("numerical policy revision grants no product admission")
    for key, expected_digest in FBC2_BLOCK_DIGESTS.items():
        protected[key] = block_digest(contract.get(key)) == expected_digest
        if not protected[key]:
            errors.append(f"protected block changed: {key}")
    if baseline_path.exists():
        baseline_bytes = baseline_path.read_bytes()
        if hashlib.sha256(baseline_bytes).hexdigest() != R166_BASELINE_SHA256:
            errors.append("R166 reference bytes differ from the immutable baseline")
        old = json.loads(baseline_bytes)
        for key in ["families","tolerances","coverage","approval_boundary","change_rules"]:
            protected[key] = old[key] == contract[key]
            if key == "approval_boundary" and old[key].count(ORIGINAL_APPROVAL) == 1:
                authorized = [
                    AUTHORIZED_APPROVAL if item == ORIGINAL_APPROVAL else item
                    for item in old[key]
                ]
                if contract[key] == authorized:
                    protected[key] = True
                    authorized_exception = AUTHORIZED_APPROVAL
            if not protected[key]: errors.append(f"protected block changed: {key}")
        before, after = dict(old["conventions"]), dict(contract["conventions"])
        b = before.pop("structure_constants");a = after.pop("structure_constants")
        protected["other_conventions"] = before == after
        if before != after: errors.append("a convention other than the documented transcription changed")
        expected = "C^c_ab = eps_abd n^dc + a_a delta^c_b - a_b delta^c_a; Jacobi n^ab a_b = 0"
        protected["structure_constant_transcription"] = a == expected
        if a != expected: errors.append("explicit structure-constant expansion is not the corrected native convention")
    else:
        errors.append("missing exact R166 protected-field baseline")
    result = {"status":"PASS" if not errors else "FAIL",
              "scope":"document/graph identity only; no physics execution or product admission",
              "contract_version":contract["version"],"nodes":len(nodes),"requirements":len(req_ids),
              "validation_rows":len(known_rows),"protected_comparisons":protected,"errors":errors}
    if authorized_exception is not None:
        result["authorized_exception"] = authorized_exception
    return result

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[1])
    ap.add_argument("--output",type=Path)
    args=ap.parse_args()
    try:
        result=check(args.root)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        result={"status":"BLOCKED","error":str(exc),"scope":"input/schema failure; no science checks ran"}
    text=json.dumps(result,indent=2,ensure_ascii=False)
    if args.output:
        args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(text+"\n")
    print(text)
    return 0 if result["status"]=="PASS" else 1
if __name__=="__main__":
    sys.exit(main())
