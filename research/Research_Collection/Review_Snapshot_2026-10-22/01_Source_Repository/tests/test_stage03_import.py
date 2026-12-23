"""Independent controls and provenance corruption tests for Stage 3 import."""
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"analysis"))
from stage03_import import (audit_import, evaluate_extended, sha256, verify_hash,
                            _mode_audit, _select_sector, write_csv)


def _json(path, value):
    path.write_text(json.dumps(value, indent=2)+"\n")


def make_fixture(project):
    """Two analytically known stationary states with complete manifest chain."""
    base = project/"runs/stage02_equilibrium"
    review = project/"runs/stage02_review"
    (review/"tables").mkdir(parents=True)
    rows, artifacts = [], {}
    for ident, n, j, g, u in (("N4_jp0_g0d01__000_uniform", 4, 0, .01, np.zeros(4)),
                              ("N4_jp1_g0__000_free_exact", 4, 1, 0., np.arange(4)/4)):
        sid = ident.split("__")[0]
        directory = base/"attempts"/ident
        directory.mkdir(parents=True)
        val = evaluate_extended(u, j, g)
        du = np.roll(u, -1)-u
        du[-1] = u[0]+j-u[-1]
        force = du-np.roll(du, 1)-2*np.pi*g*np.sin(2*np.pi*u)
        write_csv(directory/"final.csv", [{"index": i, "u": float(u[i]),
            "x": float(i+u[i]), "bond": float(1+du[i]), "force": float(force[i])}
            for i in range(n)])
        matrix = np.diag(np.full(n, 2+4*np.pi*np.pi*g))
        for i in range(n):
            matrix[i, (i+1)%n] -= 1
            matrix[(i+1)%n, i] -= 1
        eigenvalues, eigenvectors = np.linalg.eigh(matrix)
        stable = "positive_curvature" if g else "soft_unresolved"
        initialization = {"attempt_id": ident, "sector_id": sid, "N": n, "M": n+j,
            "j": j, "g": g, "delta": 0., "parent_id": ""}
        raw = {**initialization, "energy": val["energy"], "spring": val["spring"],
            "substrate": val["substrate"], "max_force": val["max_force"],
            "force_tolerance": 1e-10}
        row = {**raw, "seed_family": "uniform", "stage": "survey", "converged": 1,
            "stability": stable, "lambda_min": float(eigenvalues[0]),
            "state_path": f"../stage02_equilibrium/attempts/{ident}/final.csv",
            "campaign_id": "stage02_equilibrium"}
        _json(directory/"result.json", raw)
        _json(directory/"initialization.json", initialization)
        _json(directory/"stability.json", {"classification": stable,
                                             "lambda_min": float(eigenvalues[0])})
        np.savez(directory/"lowest_modes.npz", eigenvalues=eigenvalues, eigenvectors=eigenvectors)
        hashes = {p.name: sha256(p) for p in directory.iterdir()}
        _json(directory/"attempt_record.json", {"row": row, "hashes": hashes})
        for p in directory.iterdir():
            artifacts[p.relative_to(base).as_posix()] = sha256(p)
        rows.append(row)
    _json(base/"provenance.json", {"artifacts_sha256": artifacts})
    for name in ("attempts", "best_found", "coverage", "selection_audit"):
        write_csv(review/"tables"/f"{name}.csv", rows)
    _json(review/"provenance.json", {
        "parent_provenance_sha256": {"stage02_equilibrium": sha256(base/"provenance.json")},
        "artifacts_sha256": {p.relative_to(review).as_posix(): sha256(p)
                              for p in (review/"tables").iterdir()}})


class ImportControls(unittest.TestCase):
    def test_free_chain_and_exact_reweight(self):
        n, j = 11, 2
        u = np.arange(n)*j/n
        for delta in (0, .013, -.017):
            state = evaluate_extended(u, j, 0, delta)
            exact = n/2*(j/n-delta)**2
            self.assertAlmostEqual(state["energy"], exact, places=15)
            self.assertLess(state["max_force"], 1e-14)
            self.assertLess(abs(state["winding_error"]), 1e-17)

    def test_locked_chain(self):
        n, g = 128, .01
        state = evaluate_extended(np.zeros(n), 0, g, .013)
        self.assertAlmostEqual(state["energy"], n*.013**2/2, places=17)
        self.assertEqual(state["max_force"], 0)
        self.assertEqual(state["min_bond"], 1)

    def test_n2_two_spring_curvature(self):
        vectors = np.array([[1, 1], [1, -1]])/np.sqrt(2)
        audit = _mode_audit(np.zeros(2), 0, [0, 4], vectors)
        self.assertEqual(audit["residual_max"], 0)
        wrong = _mode_audit(np.zeros(2), 0, [0, 2], vectors)
        self.assertGreater(wrong["residual_max"], 1)

    def test_signed_unstable_eigenvalue_is_preserved(self):
        n, g = 8, .01
        u = np.full(n, .5)
        lam = -4*np.pi*np.pi*g
        audit = _mode_audit(u, g, [lam], np.ones((n, 1))/np.sqrt(n))
        self.assertLess(audit["lambda_min"], 0)
        self.assertLess(audit["residual_max"], 1e-15)
        wrong = _mode_audit(u, g, [abs(lam)], np.ones((n, 1))/np.sqrt(n))
        self.assertGreater(wrong["residual_max"], .5)

    def test_corrupt_hash_fails_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)/"state"
            p.write_text("original")
            expected = sha256(p)
            p.write_text("changed")
            with self.assertRaisesRegex(ValueError, "SHA256 mismatch"):
                verify_hash(p, expected)

    def test_full_import_and_table_corruption(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_fixture(root/"project")
            report = audit_import(root/"project", root/"out")
            self.assertEqual(report["summary"]["attempt_count"], 2)
            self.assertEqual(report["summary"]["sector_count"], 2)
            self.assertEqual(report["summary"]["failed_check_count"], 0)
            self.assertTrue(all(not r["global_minimum_certified"] for r in report["sectors"]))
            for sector in report["sectors"]:
                self.assertEqual(sha256(root/"out"/sector["state_path"]), sector["state_sha256"])
            table = root/"project/runs/stage02_review/tables/attempts.csv"
            table.write_text(table.read_text()+"\n")
            with self.assertRaisesRegex(ValueError, "SHA256 mismatch"):
                audit_import(root/"project", root/"out2")

    def test_raw_state_corruption_before_physics(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_fixture(root/"project")
            state = next((root/"project/runs/stage02_equilibrium/attempts").glob("*/final.csv"))
            state.write_text(state.read_text().replace("0.0", "0.1", 1))
            with self.assertRaisesRegex(ValueError, "SHA256 mismatch"):
                audit_import(root/"project", root/"out")

    def test_parent_manifest_corruption_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_fixture(root/"project")
            provenance = root/"project/runs/stage02_equilibrium/provenance.json"
            provenance.write_text(provenance.read_text()+"\n")
            with self.assertRaisesRegex(ValueError, "SHA256 mismatch"):
                audit_import(root/"project", root/"out")

    def test_refinement_tie_is_not_metastable_spread(self):
        def candidate(ident, energy, force, tolerance, parent="", stage="survey"):
            return {"attempt_id": ident, "sector_id": "N4_jp1_g0d01", "energy_decimal": energy,
                "energy": float(energy), "force_converged": True, "stability": "positive_curvature",
                "min_bond": 1., "parent_id": parent, "stage": stage, "force_tolerance": tolerance,
                "arithmetic_resolution": 4e-15, "max_force": force}
        base = candidate("base", "1.0", 1e-11, 1e-10)
        tight = candidate("tight", "1.0000000000000002", 1e-13, 1e-12, "base", "refine")
        other = candidate("other", "1.1", 1e-14, 1e-12)
        items = [base, tight, other]
        coords = {r["attempt_id"]: np.zeros(4) for r in items}
        chosen, audit = _select_sector(items, coords)
        self.assertEqual(chosen["attempt_id"], "tight")
        self.assertGreater(audit["selection_energy_change"], 0)
        self.assertLess(chosen["energy_resolution"], 1e-13)
        self.assertLess(other["energy_resolution"], 1e-13)

    def test_selected_budget_covers_tie_offset(self):
        items = []
        for ident, energy, force, resolution in (("minimum", "1.0", 1e-11, 1e-12),
                ("chosen", "1.0000000000001", 1e-13, 4e-15)):
            items.append({"attempt_id": ident, "sector_id": "sector", "energy_decimal": energy,
                "energy": float(energy), "force_converged": True, "stability": "positive_curvature",
                "min_bond": 1., "parent_id": "", "stage": "survey", "force_tolerance": 1e-10,
                "arithmetic_resolution": resolution, "max_force": force})
        chosen, audit = _select_sector(items, {r["attempt_id"]: np.zeros(4) for r in items})
        self.assertEqual(chosen["attempt_id"], "chosen")
        self.assertGreaterEqual(chosen["energy_resolution"], audit["selection_energy_change"])
        self.assertEqual(chosen["selection_offset_allowance"], audit["selection_energy_change"])

    def test_selected_budget_covers_competing_candidate_lower_edge(self):
        items = []
        for ident, energy, force, resolution in (("minimum", "1.0", 1e-11, .01),
                ("chosen", "1.009", 1e-13, .002)):
            items.append({"attempt_id": ident, "sector_id": "sector", "energy_decimal": energy,
                "energy": float(energy), "force_converged": True, "stability": "positive_curvature",
                "min_bond": 1., "parent_id": "", "stage": "survey", "force_tolerance": 1e-10,
                "arithmetic_resolution": resolution, "max_force": force})
        chosen, audit = _select_sector(items, {r["attempt_id"]: np.zeros(4) for r in items})
        self.assertEqual(chosen["attempt_id"], "chosen")
        self.assertGreaterEqual(chosen["energy_resolution"]+1e-17, .019)
        self.assertAlmostEqual(float(audit["known_candidate_lower_envelope_decimal"]), .99)


if __name__ == "__main__":
    unittest.main()
