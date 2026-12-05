"""Effective FBC v2 numerical qualification remains separate from a product admission."""
import copy
import importlib.util
import json
from pathlib import Path
import shutil
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("fbc_checker", ROOT / "scripts/check_rkte_fbc_contract.py")
checker = importlib.util.module_from_spec(spec)
spec.loader.exec_module(checker)
CONTRACT = Path("docs/full-boltzmann-contract.json")
BASELINE = checker.REV / "R166_CONTRACT_BASELINE.json"


class NumericalContract(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        for relative in (CONTRACT, BASELINE, checker.PLAN, checker.FBC / "DAG.yaml",
                         checker.FBC / "VALIDATION_MATRIX.md", checker.REV / "THEORY_TRANSFER_REQUIREMENTS.json"):
            target = self.root / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / relative, target)
        self.contract = json.loads((self.root / CONTRACT).read_text())

    def test_effective_graph_accepts_policy_only(self):
        result = checker.check(self.root)
        self.assertEqual(result["status"], "PASS", result["errors"])
        self.assertEqual(result["contract_version"], "2.0.0")
        self.assertEqual(self.contract["status"], "HANDOFF_DRAFT_NOT_IMPLEMENTED")
        self.assertTrue(all(result["protected_comparisons"].values()))

    def test_unauthorized_numerics_changes_are_rejected(self):
        for keys, new in [
            (("approximation_policy", "forbidden", 0, "name"), "allow tight coupling"),
            (("approximation_policy", "forbidden", 4, "name"), "allow arbitrary switches"),
            (("external_dependencies", "vigilode", "pin", "commit"), "ffffffff"),
            (("method_qualification", "default"), "all auto controllers admitted"),
            (("method_qualification", "implementation"), "Python owns final scoring"),
            (("failure_semantics", "triggers", 7), "accept failed trials"),
            (("coverage", 2, "status"), "SUPPORTED"),
        ]:
            with self.subTest(keys=keys):
                changed = copy.deepcopy(self.contract)
                location = changed
                for key in keys[:-1]:
                    location = location[key]
                location[keys[-1]] = new
                (self.root / CONTRACT).write_text(json.dumps(changed))
                result = checker.check(self.root)
                self.assertEqual(result["status"], "FAIL")
                self.assertFalse(result["protected_comparisons"][keys[0]])

    def test_changing_policy_cannot_admit_a_product(self):
        self.contract["status"] = "SUPPORTED"
        (self.root / CONTRACT).write_text(json.dumps(self.contract))
        result = checker.check(self.root)
        self.assertIn("numerical policy revision grants no product admission", result["errors"])

    def test_frozen_r166_bytes_cannot_be_redefined(self):
        original = self.root / BASELINE
        original.write_bytes(original.read_bytes() + b"\n")
        result = checker.check(self.root)
        self.assertIn("R166 reference bytes differ from the immutable baseline", result["errors"])


if __name__ == "__main__":
    unittest.main()
