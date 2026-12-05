"""Test the coordinator with the checked-in graph and isolated Git fixtures."""

import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts/tri_repo_plan.py"
FBC = Path("research/r162_full_boltzmann_completion")
REV = Path("research/rkte_bhif_upgrade_20261205")
PLAN = Path("docs/superpowers/plans/2026-12-02-full-boltzmann-completion.md")
CORE = FBC / "DAG.yaml"
MATRIX = FBC / "VALIDATION_MATRIX.md"
CONTRACT = Path("docs/full-boltzmann-contract.json")
NATIVE = Path("docs/native-compute-contract.json")
BASELINE = REV / "R166_CONTRACT_BASELINE.json"
REQUIREMENTS = REV / "THEORY_TRANSFER_REQUIREMENTS.json"
OWNERS = ("bass", "rec_bianchi", "rei_bianchi")
ENTRY = Path("DEVELOPMENT-DAG.json")
NODES = Path("nodes.json")
OLD_APPROVAL = "changes to the pinned rec_bianchi or rei_bianchi revisions or to those repositories"
NEW_APPROVAL = (
    "changes to the pinned rec_bianchi or rei_bianchi production revisions; "
    "scoped repository development is authorized by the 2026-12-05 co-development request"
)
LITERAL_COMMAND = "  printf '%s\\n' \"$RKTE_TEST\"  "


def cli(root, *args):
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--root", str(root), *map(str, args)],
        capture_output=True, text=True, check=False,
    )
    return result.returncode, json.loads(result.stdout)


def json_write(path, value):
    path.write_text(json.dumps(value, indent=2), encoding="utf-8")


def json_read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def new_task(task_id, owner, depends=None):
    return {
        "id": task_id,
        "title": f"Fixture task {task_id}",
        "owner_repo": owner,
        "depends": depends or [],
        "original_tasks": [],
        "inputs": ["Input reference"],
        "outputs": ["Output description"],
        "owned_paths": ["src/implementation.py"],
        "acceptance": ["Record the observed baseline."],
        "commands": [{"status": "proposed", "command": LITERAL_COMMAND}],
    }


def git(path, *args):
    return subprocess.run(
        ["git", "-C", str(path), "-c", "user.name=Planner Test",
         "-c", "user.email=planner-test@example.invalid", *args],
        capture_output=True, check=True, text=True,
    ).stdout.strip()


def commit_record(status="complete", **overrides):
    return {"status": status, "commit": "a" * 40, "evidence": ["results/acceptance.json"],
            "acceptance_satisfied": True, **overrides}


class ActualGraphTest(unittest.TestCase):
    def test_every_original_node_inherits_native_contract(self):
        # Synthetic predecessor receipts exercise packet generation without changing real progress.
        sys.path.insert(0, str(ROOT / "scripts"))
        try:
            import tri_repo_plan
        finally:
            sys.path.pop(0)
        plan = tri_repo_plan.load_plan(ROOT)
        self.assertEqual(len(plan.nodes), 90)
        with tempfile.TemporaryDirectory() as workspace:
            for task_id, node in plan.nodes.items():
                with self.subTest(task_id=task_id):
                    output = Path(workspace) / task_id
                    parents = {dep: commit_record() for dep in node["depends"]}
                    tri_repo_plan.write_packet(ROOT, plan, parents, task_id, output)
                    self.assertEqual(json_read(output / "task.json")["native_compute_contract"],
                                     json_read(ROOT / NATIVE))
                    self.assertIn("independent lanes", (output / "brief.md").read_text())

    def test_actual_graph_and_parallel_initial_wave(self):
        code, result = cli(ROOT, "validate")
        self.assertEqual(code, 0, result)
        self.assertEqual(result["core_nodes"], 69)
        self.assertEqual(sum(result["nodes_by_owner"].values()), result["nodes"])
        self.assertGreater(result["nodes_by_owner"]["rec_bianchi"], 0)
        self.assertGreater(result["nodes_by_owner"]["rei_bianchi"], 0)
        self.assertTrue(result["fbc"]["protected_comparisons"]["coverage"])
        code, ready = cli(ROOT, "ready")
        self.assertEqual(code, 0, ready)
        self.assertEqual(ready["complete_count"], 0)
        self.assertEqual(ready["pending_count"], result["nodes"])
        self.assertEqual(set(ready["parallel_wave"]), {"X0.1", "REC.R1", "REI.R1"})


class CoordinatorTest(unittest.TestCase):
    def setUp(self):
        tempdir = tempfile.TemporaryDirectory()
        self.addCleanup(tempdir.cleanup)
        self.root = Path(tempdir.name)
        for source in (CORE, MATRIX, PLAN, CONTRACT, NATIVE, BASELINE, REQUIREMENTS):
            target = self.root / source
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / source, target)
        original = json_read(self.root / BASELINE)
        contract = json_read(self.root / CONTRACT)
        contract["approval_boundary"] = original["approval_boundary"]
        json_write(self.root / CONTRACT, contract)
        self.entry = {
            "schema": "bass.tri_repo_development.v1",
            "core": {"path": str(CORE), "expected_node_count": 69},
            "native_compute_contract": str(NATIVE),
            "node_sets": [str(NODES)],
            "repositories": {
                owner: {"baseline_commit": "a" * 40, "default_path": f"/fixture/{owner}"}
                for owner in OWNERS
            },
            "dependency_extensions": {},
            "dispatch_priority": ["REI.A", "REC.B", "REC.A", "BASS.NEW"],
        }
        self.nodes = [
            new_task("REC.A", "rec_bianchi"),
            new_task("REC.B", "rec_bianchi"),
            new_task("REI.A", "rei_bianchi"),
            new_task("BASS.NEW", "bass"),
            new_task("REI.AFTER", "rei_bianchi", ["REC.A"]),
        ]
        self.nodes[3]["soft_depends"] = ["REI.AFTER"]
        self.write_graph()

    def write_graph(self):
        json_write(self.root / ENTRY, self.entry)
        json_write(self.root / NODES, {"nodes": self.nodes})

    def progress(self, tasks):
        path = self.root / "progress.json"
        json_write(path, {"tasks": tasks})
        return path

    def assert_failure(self, operation, message, *args):
        code, result = cli(self.root, operation, *args)
        self.assertEqual(code, 1, result)
        self.assertIn(message, result.get("error", ""))
        return result

    def test_native_backend_policy_failures(self):
        policy = json_read(self.root / NATIVE)
        for key, value in (("numeric_backend", "numpy"), ("python_role", "solver"),
                           ("allow_python_compute_fallback", True)):
            with self.subTest(key=key):
                json_write(self.root / NATIVE, {**policy, key: value})
                self.assert_failure("validate", "requires Rust")
        for key in ("vectorization", "parallelism", "memory"):
            with self.subTest(key=key):
                weakened = {**policy, "requirements": {**policy["requirements"], key: ""}}
                json_write(self.root / NATIVE, weakened)
                self.assert_failure("validate", f"missing native compute requirement {key}")

    def test_native_contract_in_all_owner_packets(self):
        expect = json_read(self.root / NATIVE)
        for task_id in ("X0.1", "REC.A", "REI.A"):
            output = self.root / task_id
            code, result = cli(self.root, "packet", task_id, "--output-dir", output)
            self.assertEqual(code, 0, result)
            packet = json_read(output / "task.json")
            self.assertEqual(packet["native_compute_contract"], expect)
            self.assertIn(str(NATIVE), packet["parent_root_plan_paths"])
            brief = (output / "brief.md").read_text()
            for rule in expect["requirements"].values():
                self.assertIn(rule, brief)

    def test_cycle_from_dependency_extension(self):
        self.entry["dependency_extensions"] = {"REC.A": ["REI.AFTER"]}
        self.write_graph()
        self.assert_failure("validate", "hard dependency cycle")

    def test_unknown_soft_and_hard_dependencies(self):
        for key in ("depends", "soft_depends"):
            with self.subTest(edge=key):
                self.nodes[0][key] = ["NOT.A.TASK"]
                self.write_graph()
                self.assert_failure("validate", "unknown dependency NOT.A.TASK")
                self.nodes[0][key] = []

    def test_unknown_owner_duplicate_ids_and_traversal(self):
        cases = [
            ("owner_repo", "unsupported", "unknown owner"),
            ("id", "X0.1", "duplicate task ID"),
            ("owned_paths", ["src/../outside"], "without traversal"),
            ("owned_paths", ["/src/outside"], "without traversal"),
            ("outputs", [], "must contain nonempty strings"),
            ("acceptance", [], "must contain nonempty strings"),
        ]
        for key, value, message in cases:
            with self.subTest(key=key, value=value):
                original = self.nodes[0][key]
                self.nodes[0][key] = value
                self.write_graph()
                self.assert_failure("validate", message)
                self.nodes[0][key] = original

    def test_rejects_unknown_partial_and_malformed_completion(self):
        cases = [
            ({"UNKNOWN": commit_record()}, "unknown task"),
            ({"REC.A": commit_record(status="partial")}, "invalid progress status"),
            ({"REC.A": commit_record(commit="bad")}, "40-hex commit"),
            ({"REC.A": commit_record(evidence=[])}, "completion evidence"),
            ({"REC.A": commit_record(evidence=[" "])}, "completion evidence"),
            ({"REC.A": commit_record(acceptance_satisfied=1)}, "acceptance_satisfied=true"),
        ]
        for tasks, message in cases:
            with self.subTest(tasks=tasks):
                self.assert_failure("ready", message, "--progress", self.progress(tasks))

    def test_done_requires_each_hard_predecessor(self):
        for pending in ({}, {"REC.A": commit_record(status="blocked")}):
            with self.subTest(pending=pending):
                path = self.progress({**pending, "REI.AFTER": commit_record()})
                self.assert_failure("ready", "incomplete predecessors: REC.A", "--progress", path)

    def test_deterministic_wave_and_incomplete_statuses(self):
        code, result = cli(self.root, "ready")
        self.assertEqual(code, 0, result)
        self.assertEqual(result["ready"], ["REI.A", "REC.B", "REC.A", "BASS.NEW", "X0.1"])
        self.assertEqual(result["parallel_wave"], ["REI.A", "REC.B", "BASS.NEW"])
        tasks = {
            "REC.A": commit_record(),
            "REC.B": {"status": "blocked"},
            "REI.A": {"status": "in_progress"},
            "BASS.NEW": {"status": "failed"},
        }
        code, result = cli(self.root, "ready", "--progress", self.progress(tasks))
        self.assertEqual(code, 0, result)
        self.assertEqual(result["ready"], ["X0.1", "REI.AFTER"])
        self.assertEqual(result["parallel_wave"], result["ready"])

    def test_preserves_original_and_extended_edges_in_core_packet(self):
        self.entry["dependency_extensions"] = {"X0.2": ["REC.A"]}
        self.write_graph()
        path = self.progress({"X0.1": commit_record(), "REC.A": commit_record()})
        output = self.root / "core"
        code, result = cli(self.root, "packet", "X0.2", "--output-dir", output, "--progress", path)
        self.assertEqual(code, 0, result)
        task = json_read(output / "task.json")
        self.assertEqual(task["original_depends"], ["X0.1"])
        self.assertEqual(task["depends"], ["X0.1", "REC.A"])
        self.assertEqual(task["dependency_evidence"]["REC.A"], commit_record())
        original = task["original_plan"]
        self.assertTrue(original["section"].startswith("### Task X0.2: Contract registry loaders"))
        self.assertNotIn("### Task X0.3", original["section"])
        self.assertEqual([row["id"] for row in original["validation_rows"]], ["SW2", "ADP4"])
        self.assertEqual(original["path"], str(PLAN))

    def test_packet_literals_and_refusal_to_overwrite(self):
        output = self.root / "packets" / "rec"
        code, result = cli(self.root, "packet", "REC.A", "--output-dir", output)
        self.assertEqual(code, 0, result)
        brief = (output / "brief.md").read_text(encoding="utf-8")
        task = json_read(output / "task.json")
        self.assertEqual(task["commands"][0]["command"], LITERAL_COMMAND)
        self.assertIn(f"\n{LITERAL_COMMAND}\n", brief)
        self.assertIn("Do not overwrite", brief)
        self.assertEqual(task["source_baseline"], "a" * 40)
        self.assertEqual(task["science_status"], "planned")
        self.assert_failure("packet", "destination already exists", "REC.A", "--output-dir", output)
        self.assertEqual((output / "brief.md").read_text(encoding="utf-8"), brief)
        unready = output.parent / "unready"
        self.assert_failure("packet", "is not ready", "REI.AFTER", "--output-dir", unready)
        self.assertFalse(unready.exists())

    def create_workspaces(self):
        paths = {}
        for owner in OWNERS:
            path = self.root / owner
            path.mkdir()
            git(path, "init", "--quiet", "--initial-branch=main")
            (path / "PLAN-NEXT.md").write_text(f"{owner} test current plan\n", encoding="utf-8")
            git(path, "add", "PLAN-NEXT.md")
            git(path, "commit", "--quiet", "-m", f"{owner} initial commit")
            self.entry["repositories"][owner]["baseline_commit"] = git(path, "rev-parse", "HEAD")
            paths[owner] = path
        self.write_graph()
        return paths

    def test_inspect_reports_descendant_and_dirty_without_writing(self):
        paths = self.create_workspaces()
        git(paths["rec_bianchi"], "commit", "--quiet", "--allow-empty", "-m", "new plan commit")
        dirty = paths["rec_bianchi"] / "dirty.txt"
        dirty.write_text("local notes\n", encoding="utf-8")
        flags = [arg for owner, path in paths.items() for arg in ("--workspace", f"{owner}={path}")]
        code, result = cli(self.root, "inspect", *flags)
        self.assertEqual(code, 0, result)
        reports = result["workspaces"]
        self.assertEqual(reports["bass"]["baseline_relation"], "exact")
        self.assertEqual(reports["rec_bianchi"]["baseline_relation"], "descendant")
        self.assertEqual(reports["rec_bianchi"]["head"], git(paths["rec_bianchi"], "rev-parse", "HEAD"))
        self.assertEqual(reports["rec_bianchi"]["branch"], "main")
        self.assertFalse(reports["rec_bianchi"]["clean"])
        self.assertTrue(reports["rei_bianchi"]["current_plan_exists"])
        self.assertEqual(dirty.read_text(encoding="utf-8"), "local notes\n")

    def test_inspect_blocks_missing_unrelated_and_missing_assignment(self):
        paths = self.create_workspaces()
        unrelated = paths["rec_bianchi"]
        git(unrelated, "checkout", "--quiet", "--orphan", "another")
        git(unrelated, "commit", "--quiet", "--allow-empty", "-m", "unrelated root")
        flags = [
            "--workspace", f"bass={self.root / 'missing'}",
            "--workspace", f"rec_bianchi={unrelated}",
        ]
        code, result = cli(self.root, "inspect", *flags)
        self.assertEqual(code, 1, result)
        self.assertEqual(result["status"], "BLOCKED")
        self.assertIn("directory is missing", result["workspaces"]["bass"]["error"])
        self.assertIn("unrelated", result["workspaces"]["rec_bianchi"]["error"])
        self.assertIn("missing --workspace", result["workspaces"]["rei_bianchi"]["error"])

    def test_existing_checker_rejects_target_and_coverage_changes(self):
        path = self.root / CONTRACT
        data = json_read(path)
        data["targets"]["l_max"] = 2500
        data["coverage"][0]["fixture_change"] = True
        json_write(path, data)
        code, result = cli(self.root, "validate")
        self.assertEqual(code, 1, result)
        self.assertIn("adaptive target was replaced by a fixed cap", result["fbc"]["errors"])
        self.assertFalse(result["fbc"]["protected_comparisons"]["coverage"])
        code, ready = cli(self.root, "ready")
        self.assertEqual(code, 1, ready)
        self.assertEqual(ready["status"], "BLOCKED")

    def test_milestone_title_exactness_and_unknown_fields(self):
        code, result = cli(self.root, "validate")
        self.assertEqual(code, 0, result)
        self.assertNotIn("authorized_exception", result["fbc"])
        path = self.root / CORE
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
        data["milestones"]["M2"]["title"] = "tilt"
        data["milestones"]["M5"]["exact bases"] = None
        data["milestones"]["M6"]["title"] = "performance, API"
        path.write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")
        code, result = cli(self.root, "validate")
        self.assertEqual(code, 1, result)
        errors = result["fbc"]["errors"]
        self.assertIn("M2: milestone title differs from complete title", errors)
        self.assertIn("M6: milestone title differs from complete title", errors)
        self.assertTrue(any("M5: unknown milestone fields" in error for error in errors))

    def test_approval_exception_exact_only(self):
        path = self.root / CONTRACT
        data = json_read(path)
        index = data["approval_boundary"].index(OLD_APPROVAL)
        data["approval_boundary"][index] = NEW_APPROVAL
        json_write(path, data)
        code, result = cli(self.root, "validate")
        self.assertEqual(code, 0, result)
        self.assertTrue(result["fbc"]["protected_comparisons"]["approval_boundary"])
        self.assertEqual(result["fbc"]["authorized_exception"], NEW_APPROVAL)
        allowed = list(data["approval_boundary"])
        for changed in (allowed[::-1], [*allowed, "new approval"], [
            value + "." if offset == index else value for offset, value in enumerate(allowed)
        ]):
            with self.subTest(changed=changed):
                data["approval_boundary"] = changed
                json_write(path, data)
                code, result = cli(self.root, "validate")
                self.assertEqual(code, 1, result)
                self.assertFalse(result["fbc"]["protected_comparisons"]["approval_boundary"])
                self.assertNotIn("authorized_exception", result["fbc"])


if __name__ == "__main__":
    unittest.main()
