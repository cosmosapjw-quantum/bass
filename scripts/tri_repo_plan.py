"""Validate and coordinate the BASS, REC, and REI development plan."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from graphlib import CycleError, TopologicalSorter
import json
from pathlib import Path, PurePosixPath, PureWindowsPath
import re
import subprocess
import sys

from check_rkte_fbc_contract import FBC, PLAN, check as check_fbc, yaml


ENTRY_FILE = Path("DEVELOPMENT-DAG.json")
NATIVE_CONTRACT = Path("docs/native-compute-contract.json")
CORE_FILE = FBC / "DAG.yaml"
CORE_COUNT = 69
OWNERS = ("bass", "rec_bianchi", "rei_bianchi")
COMMIT = re.compile(r"[0-9a-fA-F]{40}")
PROGRESS_STATUSES = {"planned", "in_progress", "blocked", "failed", "complete"}
SCOPE = "development coordination only"
DISPATCH_INSTRUCTIONS = (
    "This brief prepares the controller's native-agent dispatch. The controller launches the agent.",
    "Use lower-tier coding agents for native implementation tasks. The controller supplies fixed "
    "scientific instructions and handles scientific decisions. Assign one writer per repository.",
    "Inspect the worktree before editing. Preserve existing modifications and untracked files. "
    "Do not overwrite them, and limit edits to the task's owned paths or original plan section.",
)


@dataclass
class Plan:
    nodes: dict
    repositories: dict
    dispatch_priority: list[str]
    parent_plan_paths: list[str]
    native_compute: dict


def read_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def as_object(value, label: str) -> dict:
    if not isinstance(value, dict):
        raise ValueError(f"{label} must be an object")
    return value


def as_list(value, label: str) -> list:
    if not isinstance(value, list):
        raise ValueError(f"{label} must be an array")
    return value


def nonempty_string(value) -> bool:
    return isinstance(value, str) and bool(value.strip())


def strings(value, label: str, *, required=False) -> list[str]:
    items = as_list(value, label)
    if (required and not items) or any(not nonempty_string(item) for item in items):
        raise ValueError(f"{label} must contain nonempty strings")
    return items


def repository_path(value, label: str) -> Path:
    if not nonempty_string(value):
        raise ValueError(f"{label} must be a nonempty repository-relative path")
    path = PurePosixPath(value)
    if not path.parts or path.is_absolute() or ".." in path.parts or (
        "\\" in value or PureWindowsPath(value).drive or "\0" in value
    ):
        raise ValueError(f"{label} must be a repository-relative path without traversal: {value!r}")
    return Path(path)


def command_text(command):
    return command.get("command") if isinstance(command, dict) else command


def load_plan(root: Path) -> Plan:
    entry = as_object(read_json(root / ENTRY_FILE), str(ENTRY_FILE))
    if entry.get("schema") != "bass.tri_repo_development.v1":
        raise ValueError("unsupported development DAG schema")
    policy_path = repository_path(entry.get("native_compute_contract"), "native_compute_contract")
    if policy_path != NATIVE_CONTRACT:
        raise ValueError(f"native_compute_contract must point to {NATIVE_CONTRACT}")
    policy = as_object(read_json(root / policy_path), str(policy_path))
    expected = {"schema": "tri_repo.native_compute.v1", "numeric_backend": "rust",
                "python_role": "frontend_only", "fbc": "2.0.0"}
    if any(policy.get(key) != value for key, value in expected.items()) or (
        policy.get("allow_python_compute_fallback") is not False
    ):
        raise ValueError("native compute contract requires Rust and frontend-only Python")
    requirements = as_object(policy.get("requirements"), "native compute requirements")
    for key in ("ownership", "vectorization", "parallelism", "memory", "validation", "physics"):
        if not nonempty_string(requirements.get(key)):
            raise ValueError(f"missing native compute requirement {key}")
    core = as_object(entry.get("core"), "core")
    if repository_path(core.get("path"), "core.path") != CORE_FILE:
        raise ValueError(f"core.path must point to {CORE_FILE}")
    if core.get("expected_node_count") != CORE_COUNT:
        raise ValueError(f"core.expected_node_count must be {CORE_COUNT}")

    repositories = as_object(entry.get("repositories"), "repositories")
    if set(repositories) != set(OWNERS):
        raise ValueError(f"repositories must define {', '.join(OWNERS)}")
    parent_paths = ["PLAN-NEXT.md", str(ENTRY_FILE), str(NATIVE_CONTRACT)]
    if "plan_path" in entry:
        parent_paths.append(str(repository_path(entry["plan_path"], "plan_path")))
    for owner, config in repositories.items():
        config = as_object(config, owner)
        baseline = config.get("baseline_commit")
        if not isinstance(baseline, str) or not COMMIT.fullmatch(baseline):
            raise ValueError(f"{owner}.baseline_commit must be a 40-hex commit")
        if not nonempty_string(config.get("default_path")):
            raise ValueError(f"{owner}.default_path must be nonempty")
        for key in ("current_plan_path", "parent_plan_path"):
            if key in config:
                repository_path(config[key], f"{owner}.{key}")

    core_dag = as_object(yaml.safe_load((root / CORE_FILE).read_text(encoding="utf-8")), "core DAG")
    core_rows = as_list(core_dag.get("nodes"), "core nodes")
    if len(core_rows) != CORE_COUNT:
        raise ValueError(f"expected {CORE_COUNT} imported core nodes, got {len(core_rows)}")
    sources = [(CORE_FILE, core_rows)]
    for value in strings(entry.get("node_sets"), "node_sets", required=True):
        path = repository_path(value, "node_sets")
        node_set = as_object(read_json(root / path), str(path))
        sources.append((path, as_list(node_set.get("nodes"), f"{path}.nodes")))

    nodes = {}
    for source, rows in sources:
        for raw in rows:
            node = dict(as_object(raw, f"{source} node"))
            task_id = node.get("id")
            if not nonempty_string(task_id):
                raise ValueError(f"{source}: node IDs must be nonempty strings")
            if task_id in nodes:
                raise ValueError(f"duplicate task ID {task_id}")
            if not nonempty_string(node.get("title")):
                raise ValueError(f"{task_id}.title must be nonempty")
            node["source_path"] = str(source)
            if source == CORE_FILE:
                node["owner_repo"] = "bass"
                node["original_depends"] = node.get("depends", [])
                for key in ("original_tasks", "inputs", "outputs", "owned_paths", "commands"):
                    node[key] = []
            if node.get("owner_repo") not in OWNERS:
                raise ValueError(f"{task_id}: unknown owner {node.get('owner_repo')!r}")
            for key in ("depends", "original_tasks", "inputs", "outputs", "owned_paths", "acceptance"):
                strings(node.get(key), f"{task_id}.{key}",
                        required=key == "acceptance" or (key == "outputs" and source != CORE_FILE))
            node["soft_depends"] = strings(node.get("soft_depends", []), f"{task_id}.soft_depends")
            for path in node["owned_paths"]:
                repository_path(path, f"{task_id}.owned_paths")
            for command in as_list(node.get("commands"), f"{task_id}.commands"):
                if not nonempty_string(command_text(command)):
                    raise ValueError(f"{task_id}.commands must give a nonempty literal command")
            node.setdefault("science_status", "planned")
            nodes[task_id] = node

    extensions = as_object(entry.get("dependency_extensions"), "dependency_extensions")
    for task_id, deps in extensions.items():
        if task_id not in nodes:
            raise ValueError(f"dependency extension references unknown task {task_id}")
        extra = strings(deps, f"dependency_extensions.{task_id}")
        nodes[task_id]["depends"] = list(dict.fromkeys(nodes[task_id]["depends"] + extra))
    for task_id, node in nodes.items():
        for dep in node["depends"] + node["soft_depends"]:
            if dep not in nodes:
                raise ValueError(f"{task_id}: unknown dependency {dep}")

    try:
        TopologicalSorter({key: row["depends"] for key, row in nodes.items()}).prepare()
    except CycleError as exc:
        raise ValueError("hard dependency cycle: " + " -> ".join(exc.args[1])) from exc
    priority = strings(entry.get("dispatch_priority"), "dispatch_priority")
    if len(set(priority)) != len(priority):
        raise ValueError("dispatch_priority contains duplicate IDs")
    for task_id in priority:
        if task_id not in nodes:
            raise ValueError(f"dispatch_priority references unknown task {task_id}")

    return Plan(nodes, repositories, priority, parent_paths, policy)


def read_progress(path: Path | None, plan: Plan) -> dict:
    if path is None:
        return {}
    root = as_object(read_json(path), "progress")
    tasks = as_object(root.get("tasks"), "progress.tasks")
    for task_id, record in tasks.items():
        if task_id not in plan.nodes:
            raise ValueError(f"progress references unknown task {task_id}")
        record = as_object(record, task_id)
        status = record.get("status")
        if not isinstance(status, str) or status not in PROGRESS_STATUSES:
            raise ValueError(f"{task_id}: invalid progress status {status!r}")
        if status == "complete":
            commit = record.get("commit")
            if not isinstance(commit, str) or not COMMIT.fullmatch(commit):
                raise ValueError(f"{task_id}: completion requires a 40-hex commit")
            strings(record.get("evidence"), f"{task_id}: completion evidence", required=True)
            if record.get("acceptance_satisfied") is not True:
                raise ValueError(f"{task_id}: completion requires acceptance_satisfied=true")

    complete = {key for key, row in tasks.items() if row["status"] == "complete"}
    for task_id in tasks:
        if task_id in complete:
            missing = [dep for dep in plan.nodes[task_id]["depends"] if dep not in complete]
            if missing:
                raise ValueError(f"{task_id}: complete with incomplete predecessors: {', '.join(missing)}")
    return tasks


def readiness(plan: Plan, progress: dict) -> dict:
    order = dict.fromkeys(plan.dispatch_priority + list(plan.nodes))
    complete = {key for key, row in progress.items() if row["status"] == "complete"}
    ready = [
        key for key in order
        if progress.get(key, {}).get("status", "planned") == "planned"
        and all(dep in complete for dep in plan.nodes[key]["depends"])
    ]
    wave = {}
    for key in ready:
        wave.setdefault(plan.nodes[key]["owner_repo"], key)
    return {
        "ready": ready,
        "parallel_wave": list(wave.values()),
        "complete_count": len(complete),
        "pending_count": len(plan.nodes) - len(complete),
    }


def git_at(path: Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["git", "--no-optional-locks", "-C", str(path), *args],
        capture_output=True, text=True, check=False,
    )


def git_output(path: Path, *args: str) -> str:
    result = git_at(path, *args)
    if result.returncode:
        raise ValueError(result.stderr.strip() or f"git {' '.join(args)} exited {result.returncode}")
    return result.stdout.rstrip("\n")


def inspect_workspaces(plan: Plan, assignments: list[str]) -> dict:
    workspaces = {}
    for assignment in assignments:
        owner, sep, path = assignment.partition("=")
        if not sep or owner not in OWNERS or not path.strip() or owner in workspaces:
            raise ValueError(f"expected one --workspace OWNER=PATH per repository, got {assignment!r}")
        workspaces[owner] = Path(path).expanduser().resolve()

    reports = {}
    for owner in OWNERS:
        config = plan.repositories[owner]
        baseline = config["baseline_commit"]
        current_plan = config.get("current_plan_path", "PLAN-NEXT.md")
        report = {"status": "BLOCKED", "baseline_commit": baseline,
                  "current_plan_path": current_plan, "default_path": config["default_path"]}
        reports[owner] = report
        if owner not in workspaces:
            report["error"] = f"missing --workspace {owner}=PATH"
            continue
        path = workspaces[owner]
        report["path"] = str(path)
        try:
            if not path.is_dir():
                raise ValueError("workspace directory is missing")
            if Path(git_output(path, "rev-parse", "--show-toplevel")).resolve() != path:
                raise ValueError("workspace path must be the Git worktree root")
            head = git_output(path, "rev-parse", "--verify", "HEAD")
            branch = git_output(path, "rev-parse", "--abbrev-ref", "HEAD")
            report.update(
                head=head,
                branch=None if branch == "HEAD" else branch,
                clean=not bool(git_output(path, "status", "--porcelain=v1", "--untracked-files=normal")),
                current_plan_exists=(path / current_plan).is_file(),
            )
            ancestry = git_at(path, "merge-base", "--is-ancestor", baseline, head)
            if ancestry.returncode == 1:
                raise ValueError("workspace HEAD is unrelated to or older than the configured baseline")
            if ancestry.returncode != 0:
                raise ValueError(ancestry.stderr.strip() or "could not verify baseline ancestry")
            report.update(status="OK", baseline_relation="exact" if head == baseline.lower() else "descendant")
        except (OSError, ValueError) as exc:
            report["error"] = str(exc)
    return reports


def core_plan_section(root: Path, task: dict) -> dict:
    plan = (root / PLAN).read_text(encoding="utf-8")
    heading = re.search(rf"^### Task {re.escape(task['id'])}: [^\n]+$", plan, flags=re.M)
    if heading is None:
        raise ValueError(f"missing original plan section for {task['id']}")
    rest = plan[heading.end():]
    next_heading = re.search(r"^#{1,3} ", rest, flags=re.M)
    section = rest if next_heading is None else rest[:next_heading.start()]
    matrix_path = FBC / "VALIDATION_MATRIX.md"
    row_lines = {}
    for line_no, line in enumerate((root / matrix_path).read_text(encoding="utf-8").splitlines(), 1):
        match = re.match(r"^\|\s*([A-Z][A-Z0-9-]*)\s*\|", line)
        if match:
            row_lines[match[1]] = line_no
    return {
        "path": str(PLAN),
        "line": plan.count("\n", 0, heading.start()) + 1,
        "section": (heading[0] + section).rstrip(),
        "validation_rows": [
            {"id": row, "path": str(matrix_path), "line": row_lines[row]}
            for row in task["acceptance"]
        ],
    }


def packet_markdown(task: dict) -> str:
    lines = [
        f"# {task['id']} · {task['title']}", "",
        f"Owner repository **{task['owner_repo']}**", "",
        f"Source baseline **{task['source_baseline']}**", "",
        *[f"{instruction}\n" for instruction in DISPATCH_INSTRUCTIONS],
        "## Native computation contract", "",
        task["native_compute_contract"]["scope"], "",
        *[f"- {value}" for value in task["native_compute_contract"]["requirements"].values()], "",
        "## Plan sources", "",
        *[f"- BASS root / {path}" for path in task["parent_root_plan_paths"]],
        f"- {task['owner_repo']} root / {task['native_plan_path']}",
        f"- BASS root / {task['source_path']}", "",
        "## Completed hard predecessors", "",
    ]
    for task_id, evidence in task["dependency_evidence"].items():
        lines.append(f"- {task_id} at {evidence['commit']}")
        lines.extend(f"  - {ref}" for ref in evidence["evidence"])
    if not task["dependency_evidence"]:
        lines.append("None.")
    lines.append("")
    for title, key in (
        ("Inputs", "inputs"), ("Outputs", "outputs"), ("Owned paths", "owned_paths"),
        ("Acceptance", "acceptance"),
    ):
        if task[key]:
            lines.extend([f"## {title}", "", *[f"- {item}" for item in task[key]], ""])
    if task["commands"]:
        lines.extend(["## Commands for controller review", ""])
        for command in task["commands"]:
            literal = command_text(command)
            fence = "~" * (1 + max([2, *[len(run) for run in re.findall(r"~+", literal)]]))
            lines.extend([fence, literal, fence, ""])
    if "original_plan" in task:
        original = task["original_plan"]
        lines.extend([
            "## Original Full Boltzmann Completion task", "",
            f"BASS root / {original['path']} at line {original['line']}", "",
            *[f"- {row['id']} in {row['path']} at line {row['line']}" for row in original["validation_rows"]],
            "", original["section"], "",
        ])
    return "\n".join(lines)


def write_packet(root: Path, plan: Plan, progress: dict, task_id: str, destination: Path) -> dict:
    if task_id not in plan.nodes:
        raise ValueError(f"unknown task {task_id}")
    if task_id not in readiness(plan, progress)["ready"]:
        raise ValueError(f"{task_id} is not ready")
    task = dict(plan.nodes[task_id])
    owner = plan.repositories[task["owner_repo"]]
    parent_paths = list(plan.parent_plan_paths)
    if "parent_plan_path" in owner and owner["parent_plan_path"] not in parent_paths:
        parent_paths.append(owner["parent_plan_path"])
    task.update(
        source_baseline=owner["baseline_commit"],
        native_compute_contract=plan.native_compute,
        parent_root_plan_paths=parent_paths,
        native_plan_path=owner.get("current_plan_path", "PLAN-NEXT.md"),
        dependency_evidence={dep: progress[dep] for dep in task["depends"]},
        dispatch_instructions=list(DISPATCH_INSTRUCTIONS),
    )
    if task["source_path"] == str(CORE_FILE):
        task["original_plan"] = core_plan_section(root, task)
    brief = packet_markdown(task)
    task_json = json.dumps(task, indent=2, ensure_ascii=False) + "\n"
    try:
        destination.mkdir(parents=True)
    except FileExistsError as exc:
        raise ValueError(f"packet destination already exists: {destination}") from exc
    paths = []
    try:
        for name, content in (("brief.md", brief), ("task.json", task_json)):
            path = destination / name
            with path.open("x", encoding="utf-8") as handle:
                paths.append(path)
                handle.write(content)
    except OSError:
        for path in paths:
            path.unlink()
        destination.rmdir()
        raise
    return {"task_id": task_id, "owner_repo": task["owner_repo"], "output_dir": str(destination)}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    sub = parser.add_subparsers(dest="operation", required=True)
    sub.add_parser("validate")
    ready = sub.add_parser("ready")
    ready.add_argument("--progress", type=Path)
    inspect = sub.add_parser("inspect")
    inspect.add_argument("--workspace", action="append", default=[], metavar="OWNER=PATH")
    packet = sub.add_parser("packet")
    packet.add_argument("task_id")
    packet.add_argument("--output-dir", required=True, type=Path)
    packet.add_argument("--progress", type=Path)
    args = parser.parse_args(argv)

    result = {"status": "OK", "scope": SCOPE}
    try:
        plan = load_plan(args.root)
        fbc = check_fbc(args.root)
        if args.operation == "validate":
            result.update(
                status=fbc["status"],
                core_nodes=CORE_COUNT,
                nodes=len(plan.nodes),
                nodes_by_owner={owner: sum(row["owner_repo"] == owner for row in plan.nodes.values())
                                for owner in OWNERS},
                effective_edges={edge_type: sum(len(set(row[field])) for row in plan.nodes.values())
                                 for edge_type, field in (("hard", "depends"), ("soft", "soft_depends"))},
                native_compute_contract=str(NATIVE_CONTRACT),
                fbc=fbc,
            )
        elif fbc["status"] != "PASS":
            result.update(status="BLOCKED", fbc=fbc)
        elif args.operation == "inspect":
            reports = inspect_workspaces(plan, args.workspace)
            result["workspaces"] = reports
            if any(report["status"] == "BLOCKED" for report in reports.values()):
                result["status"] = "BLOCKED"
        else:
            progress = read_progress(args.progress, plan)
            if args.operation == "ready":
                result.update(readiness(plan, progress))
            else:
                result.update(write_packet(args.root, plan, progress, args.task_id, args.output_dir))
    except (OSError, ValueError, KeyError, TypeError, AttributeError, yaml.YAMLError) as exc:
        result.update(status="FAIL" if args.operation == "validate" else "BLOCKED", error=str(exc))
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return 0 if result["status"] in {"OK", "PASS"} else 1


if __name__ == "__main__":
    sys.exit(main())
