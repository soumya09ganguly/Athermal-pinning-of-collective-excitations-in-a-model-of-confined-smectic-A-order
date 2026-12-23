"""Audit the immutable Stage 2 library before Stage 3 energy competition.

The import verifies the parent manifest chain, independently evaluates all saved
attempts, and checks the saved signed low eigenpairs for each chosen state.
It makes no global-minimum assertion. Long-double differences and accumulation
reduce cancellation; input coordinates and trigonometric functions remain
float64. The empirical energy-resolution allowance is a numerical diagnostic,
not an interval proof, confidence interval, or estimate of unsearched minima.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import shutil
import time

import numpy as np


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_csv(path):
    with Path(path).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def evaluate_extended(u, j, g, delta=0.0):
    """Return independently accumulated energy and local physical diagnostics.

    Integer-reduced phase and 2*g*sin(pi*phase)**2 avoid subtracting cosines
    near substrate minima. Decimal strings preserve the accumulated precision.
    The float64 transcendental calls do not become arbitrary precision merely
    because the differences, products, and sums use long double.
    """
    u = np.asarray(u, dtype=np.float64)
    if u.ndim != 1 or len(u) < 2 or not np.all(np.isfinite(u)):
        raise ValueError("coordinates must be a finite vector with N>=2")
    if isinstance(j, (bool, np.bool_)) or not isinstance(j, (int, np.integer)):
        raise ValueError("j must be an integer")
    if len(u)+j <= 0 or not np.isfinite(g) or g < 0 or not np.isfinite(delta):
        raise ValueError("invalid physical parameters")
    ld = np.longdouble
    ul = u.astype(ld)
    strain = np.roll(ul, -1)-ul
    strain[-1] = ul[0]+ld(j)-ul[-1]
    phase = u-np.rint(u)
    substrate_terms = 2*ld(g)*np.sin(np.pi*phase).astype(ld)**2
    elastic0 = np.sum(ld(0.5)*strain**2, dtype=ld)
    substrate = np.sum(substrate_terms, dtype=ld)
    energy0 = elastic0+substrate
    spring = np.sum(ld(0.5)*(strain-ld(delta))**2, dtype=ld)
    energy = spring+substrate
    # Independent float64 local force; constant mismatch cancels from gradient.
    du = np.roll(u, -1)-u
    du[-1] = (u[0]+j)-u[-1]
    force = du-np.roll(du, 1)-2*np.pi*g*np.sin(2*np.pi*phase)
    arithmetic = (16*np.finfo(float).eps+32*np.finfo(ld).eps)*abs(energy0)
    return {
        "energy": float(energy), "energy_decimal": str(energy),
        "energy0": float(energy0), "energy0_decimal": str(energy0),
        "spring": float(spring), "substrate": float(substrate),
        "max_force": float(np.max(np.abs(force))),
        "rms_force": float(np.linalg.norm(force)/np.sqrt(len(u))),
        "min_bond": float(np.min(1+strain)),
        "max_bond": float(np.max(1+strain)),
        "winding_error": float(np.sum(strain, dtype=ld)-j),
        "arithmetic_resolution": float(arithmetic),
    }


def _local_force(u, j, g):
    du = np.roll(u, -1)-u
    du[-1] = (u[0]+j)-u[-1]
    return du-np.roll(du, 1)-2*np.pi*g*np.sin(2*np.pi*(u-np.rint(u)))


def verify_hash(path, expected):
    """Hash mismatches fail closed; they are never a numerical tolerance."""
    actual = sha256(path)
    if actual != expected:
        raise ValueError(f"SHA256 mismatch: {path}: expected {expected}, got {actual}")
    return actual


def _check(checks, name, value, tolerance, detail=""):
    passed = bool(value <= tolerance)
    checks.append({"name": name, "passed": passed, "value": float(value),
                   "tolerance": float(tolerance), "detail": detail})
    return passed


def _metadata_matches(row, raw, name):
    for key in ("N", "M", "j"):
        if int(row[key]) != int(raw[key]):
            raise ValueError(f"{name}: table/raw {key} disagree")
    for key in ("g", "delta"):
        if float(row[key]) != float(raw[key]):
            raise ValueError(f"{name}: table/raw {key} disagree")
    if int(row["M"]) != int(row["N"])+int(row["j"]):
        raise ValueError(f"{name}: M != N+j")


def _mode_audit(u, g, values, vectors):
    values = np.asarray(values, dtype=float)
    vectors = np.asarray(vectors, dtype=float)
    if (values.ndim != 1 or vectors.shape != (len(u), len(values))
            or len(values) < 1 or not np.all(np.isfinite(values))
            or not np.all(np.isfinite(vectors))
            or np.any(np.diff(values) < 0)):
        raise ValueError("saved low eigenpairs have invalid shape/order/values")
    curvature = 4*np.pi**2*g*np.cos(2*np.pi*(u-np.rint(u)))
    hv = ((2+curvature[:, None])*vectors-np.roll(vectors, 1, axis=0)
          -np.roll(vectors, -1, axis=0))
    residual = np.linalg.norm(hv-vectors*values, axis=0)
    scale = max(1.0, float(np.max(np.abs(2+curvature))+2))
    return {"residual_max": float(np.max(residual)),
            "scaled_residual_max": float(np.max(residual)/scale),
            "orthogonality_error": float(np.max(np.abs(vectors.T@vectors-np.eye(len(values))))),
            "lambda_min": float(values[0]), "saved_eigenpairs": len(values)}


def _select_sector(items, coordinate_cache):
    """Prefer achieved force among arithmetic/refinement-tied candidates.

    Only tight, same-sector, nearby refinement edges contribute to the empirical
    energy allowance. Differences between unrelated initial starts measure search
    outcomes, not numerical error. Large profile changes are excluded.
    """
    eligible = [c for c in items if c["force_converged"]
                and c["stability"] in ("positive_curvature", "soft_unresolved")
                and c["min_bond"] > 0]
    if not eligible:
        raise ValueError(f"no audited eligible candidate for sector {items[0]['sector_id']}")
    lookup = {c["attempt_id"]: c for c in items}
    edge_changes = defaultdict(list)
    for child in eligible:
        parent = lookup.get(child["parent_id"])
        if (child["stage"] != "refine" or parent not in eligible
                or child["force_tolerance"] > 1e-11
                or child["force_tolerance"] >= parent["force_tolerance"]):
            continue
        if np.max(np.abs(coordinate_cache[child["attempt_id"]]
                         -coordinate_cache[parent["attempt_id"]])) > 1e-3:
            continue
        difference = float(abs(np.longdouble(child["energy_decimal"])
                               -np.longdouble(parent["energy_decimal"])))
        edge_changes[child["attempt_id"]].append(difference)
        edge_changes[parent["attempt_id"]].append(difference)
    # Propagate edge changes along the same refinement lineage (not across starts).
    for item in eligible:
        changes = list(edge_changes[item["attempt_id"]])
        visited = set()
        node = item
        while node["parent_id"] in lookup and node["stage"] == "refine":
            if node["attempt_id"] in visited:
                raise ValueError("cycle in refinement ancestry")
            visited.add(node["attempt_id"])
            changes.extend(edge_changes[node["parent_id"]])
            node = lookup[node["parent_id"]]
        item["lineage_refinement_change"] = max(changes, default=0.0)
        item["energy_resolution"] = max(item["arithmetic_resolution"],
                                         item["lineage_refinement_change"])
    strict = min(eligible, key=lambda c: np.longdouble(c["energy_decimal"]))
    minimum = np.longdouble(strict["energy_decimal"])
    tied = [c for c in eligible if np.longdouble(c["energy_decimal"])-minimum
            <= max(c["energy_resolution"], strict["energy_resolution"])]
    chosen = min(tied, key=lambda c: (c["max_force"], c["force_tolerance"],
                                    np.longdouble(c["energy_decimal"]), c["attempt_id"]))
    change = float(np.longdouble(chosen["energy_decimal"])-minimum)
    lower_envelope = min(np.longdouble(c["energy_decimal"])-np.longdouble(c["energy_resolution"])
                         for c in eligible)
    candidate_resolution = chosen["energy_resolution"]
    chosen["selection_offset_allowance"] = change
    chosen["candidate_energy_resolution_before_selection"] = candidate_resolution
    chosen["energy_resolution"] = max(candidate_resolution,
        float(np.longdouble(chosen["energy_decimal"])-lower_envelope))
    note = ("minimum independently recomputed eligible energy" if chosen is strict else
            "achieved-force preference among empirical-resolution tied candidates; "
            f"chosen energy is {change:.17g} above strict saved-coordinate minimum")
    return chosen, {"strict_minimum_attempt_id": strict["attempt_id"],
                    "strict_minimum_energy_decimal": strict["energy_decimal"],
                    "selection_energy_change": change, "numerically_tied_candidates": len(tied),
                    "selection_offset_allowance": change,
                    "known_candidate_lower_envelope_decimal": str(lower_envelope),
                    "candidate_energy_resolution_before_selection": candidate_resolution,
                    "selection_recentered_resolution": chosen["energy_resolution"],
                    "eligible_attempts": len(eligible), "selection_note": note}


def audit_import(project_root, out, recompute_modes=False):
    """Audit all review attempts; save a traceable 206-sector selected library.

    The returned dict contains JSON-compatible ``candidates``, ``sectors``,
    ``checks`` and ``summary``. State paths are relative to ``out``. Optional
    recomputation uses the validated CPU banded backend, never an implicit GPU.
    """
    started = time.perf_counter()
    project = Path(project_root).resolve()
    out = Path(out).resolve()
    review = project/"runs/stage02_review"
    review_manifest = json.loads((review/"provenance.json").read_text())
    parents = {}
    verified = {}

    def manifest_verify(base, manifest, relative):
        # Avoid repeatedly resolving every parent component of ~27k Windows
        # files. The reviewed campaign bases were resolved once; lexical path
        # containment and the content hash establish artifact identity here.
        path = Path(os.path.normpath(str(base/relative)))
        try:
            path.relative_to(base)
        except ValueError as error:
            raise ValueError(f"manifest path escapes campaign: {relative}") from error
        expected = manifest["artifacts_sha256"].get(relative)
        if expected is None:
            raise ValueError(f"untracked source artifact: {path}")
        if str(path) not in verified:
            verified[str(path)] = verify_hash(path, expected)
        return path

    for name, expected in review_manifest["parent_provenance_sha256"].items():
        base = (project/"runs"/name).resolve()
        verify_hash(base/"provenance.json", expected)
        parents[name] = (base, json.loads((base/"provenance.json").read_text()))
    for table in ("attempts", "best_found", "coverage", "selection_audit"):
        manifest_verify(review, review_manifest, f"tables/{table}.csv")
    rows = read_csv(review/"tables/attempts.csv")
    old_selected = read_csv(review/"tables/best_found.csv")
    target_ids = {row["sector_id"] for row in old_selected}
    if len(target_ids) != len(old_selected):
        raise ValueError("duplicate sector in previous best_found table")
    candidates, checks, coordinates, mode_paths = [], [], {}, {}
    ids = set()
    for row in rows:
        ident = row["attempt_id"]
        if ident in ids:
            raise ValueError(f"duplicate attempt ID: {ident}")
        ids.add(ident)
        name = row["campaign_id"]
        if name not in parents:
            raise ValueError(f"attempt has unverified campaign: {name}")
        base, manifest = parents[name]
        state_path = (review/row["state_path"]).resolve()
        relative_state = state_path.relative_to(base).as_posix()
        manifest_verify(base, manifest, relative_state)
        attempt_dir = state_path.parent
        relative_dir = attempt_dir.relative_to(base).as_posix()
        raw_paths = {leaf: manifest_verify(base, manifest, f"{relative_dir}/{leaf}")
                     for leaf in ("result.json", "initialization.json", "attempt_record.json")}
        result = json.loads(raw_paths["result.json"].read_text())
        initialization = json.loads(raw_paths["initialization.json"].read_text())
        record = json.loads(raw_paths["attempt_record.json"].read_text())
        for raw, label in ((result, "result"), (initialization, "initialization"),
                           (record["row"], "attempt_record")):
            _metadata_matches(row, raw, f"{ident}/{label}")
        if initialization["attempt_id"] != ident or initialization["parent_id"] != row["parent_id"]:
            raise ValueError(f"attempt lineage metadata mismatch: {ident}")
        if record["row"]["attempt_id"] != ident or record["row"]["parent_id"] != row["parent_id"]:
            raise ValueError(f"attempt-record identity/lineage mismatch: {ident}")
        for field in ("energy", "spring", "substrate", "max_force", "force_tolerance"):
            if float(row[field]) != float(result[field]):
                raise ValueError(f"table/raw {field} mismatch: {ident}")
        for leaf in ("stability.json", "lowest_modes.npz"):
            if leaf in record["hashes"]:
                path = manifest_verify(base, manifest, f"{relative_dir}/{leaf}")
                if verified[str(path)] != record["hashes"][leaf]:
                    raise ValueError(f"SHA256 mismatch between parent/attempt manifests: {path}")
        for leaf in ("final.csv", "result.json", "initialization.json"):
            if verified[str(attempt_dir/leaf)] != record["hashes"][leaf]:
                raise ValueError(f"SHA256 mismatch between parent/attempt manifests: {attempt_dir/leaf}")
        table = np.genfromtxt(state_path, delimiter=",", names=True)
        if len(table) != int(row["N"]) or not np.array_equal(table["index"], np.arange(int(row["N"]))):
            raise ValueError(f"coordinate count/index mismatch: {ident}")
        u = np.asarray(table["u"], dtype=float)
        coordinates[ident] = u
        values = evaluate_extended(u, int(row["j"]), float(row["g"]), float(row["delta"]))
        energy_error = abs(values["energy"]-float(result["energy"]))
        force_error = abs(values["max_force"]-float(result["max_force"]))
        _check(checks, f"{ident}:energy", energy_error,
               max(2e-14*max(abs(values["energy"]), abs(float(result["energy"]))), 1e-27),
               "independent extended accumulation against raw C result")
        _check(checks, f"{ident}:force", force_error, 5e-13,
               "force independently reconstructed from coordinates")
        _check(checks, f"{ident}:winding", abs(values["winding_error"]), 1e-12,
               "telescoping consistency with externally verified sector labels")
        _check(checks, f"{ident}:positive_bonds", max(0.0, -values["min_bond"]), 0.0)
        _check(checks, f"{ident}:coordinate_x", float(np.max(np.abs(table["x"]-(np.arange(len(u))+u)))), 2e-12)
        _check(checks, f"{ident}:saved_local_force", float(np.max(np.abs(
            table["force"]-_local_force(u, int(row["j"]), float(row["g"]))))), 5e-13,
               "all saved local forces including both twisted-boundary springs")
        max_reweight_error = 0.0
        base_energy = np.longdouble(values["energy0_decimal"])
        for delta in (0.0, 0.013, -0.017):
            direct = evaluate_extended(u, int(row["j"]), float(row["g"]), delta)
            d = np.longdouble(delta)
            exact = base_energy-d*int(row["j"])+np.longdouble(len(u))*d*d/2
            error = abs(np.longdouble(direct["energy_decimal"])-exact)
            scale = max(abs(exact), abs(base_energy), np.longdouble(1e-30))
            max_reweight_error = max(max_reweight_error, float(error/scale))
        _check(checks, f"{ident}:exact_reweight", max_reweight_error, 5e-17,
               "direct energy at delta=0,0.013,-0.017 vs fixed-winding identity")
        stability = {"classification": "not_assessed", "lambda_min": None}
        if (attempt_dir/"stability.json").exists():
            stability = json.loads((attempt_dir/"stability.json").read_text())
            if stability["classification"] != row["stability"]:
                raise ValueError(f"stability/table mismatch: {ident}")
            if row["lambda_min"] and float(row["lambda_min"]) != stability["lambda_min"]:
                raise ValueError(f"signed lambda/table mismatch: {ident}")
            mode_paths[ident] = attempt_dir/"lowest_modes.npz"
        candidate = {
            "attempt_id": ident, "sector_id": row["sector_id"], "N": int(row["N"]),
            "M": int(row["M"]), "j": int(row["j"]), "g": float(row["g"]),
            "source_delta": float(row["delta"]), "source_campaign": name,
            "source_state_path": state_path.relative_to(project).as_posix(),
            "source_state_sha256": verified[str(state_path)],
            "parent_id": row["parent_id"], "stage": row["stage"],
            "seed_family": row["seed_family"], "force_tolerance": float(row["force_tolerance"]),
            "force_converged": bool(values["max_force"] <= float(row["force_tolerance"])*(1+1e-6)+1e-15
                                     and int(row["converged"]) == 1),
            "stability": stability["classification"], "lambda_min": stability["lambda_min"],
            "energy": values["energy0"], "energy_decimal": values["energy0_decimal"],
            "energy_resolution": values["arithmetic_resolution"],
            "lineage_refinement_change": 0.0,
            "arithmetic_resolution": values["arithmetic_resolution"],
            "max_force": values["max_force"], "min_bond": values["min_bond"],
            "winding_error": values["winding_error"], "raw_energy_error": energy_error,
            "raw_force_error": force_error,
        }
        candidates.append(candidate)
    missing_parents = [c["attempt_id"] for c in candidates if c["parent_id"] and c["parent_id"] not in ids]
    if missing_parents:
        raise ValueError(f"missing imported parent attempts: {missing_parents[:5]}")
    grouped = defaultdict(list)
    for candidate in candidates:
        grouped[candidate["sector_id"]].append(candidate)
    sectors = []
    destination = out/"imported_library"
    (destination/"states").mkdir(parents=True, exist_ok=True)
    previous = {row["sector_id"]: row for row in old_selected}
    for sector_id in sorted(target_ids, key=lambda key: (int(previous[key]["N"]),
                                                       float(previous[key]["g"]), int(previous[key]["j"]))):
        chosen, selection = _select_sector(grouped[sector_id], coordinates)
        u = coordinates[chosen["attempt_id"]]
        with np.load(mode_paths[chosen["attempt_id"]], allow_pickle=False) as saved:
            saved_values = saved["eigenvalues"].copy()
            modes = _mode_audit(u, chosen["g"], saved_values, saved["eigenvectors"])
        _check(checks, f"{sector_id}:saved_eigenpair_residual", modes["scaled_residual_max"], 5e-12,
               "independent cyclic operator, signed saved eigenvalues; no diagonalization rerun")
        _check(checks, f"{sector_id}:saved_eigenpair_orthogonality", modes["orthogonality_error"], 5e-12)
        _check(checks, f"{sector_id}:saved_signed_lambda", abs(modes["lambda_min"]-chosen["lambda_min"]), 0)
        if recompute_modes:
            from hessian_backends import solve
            fresh = solve(u, chosen["j"], chosen["g"], backend="sparse_cpu", k=modes["saved_eigenpairs"])
            _check(checks, f"{sector_id}:recomputed_eigenvalues", float(np.max(np.abs(
                fresh["eigenvalues"]-saved_values))), 5e-11)
        state_out = destination/"states"/f"{sector_id}.csv"
        shutil.copy2(project/chosen["source_state_path"], state_out)
        sector = {key: chosen[key] for key in (
            "sector_id", "N", "M", "j", "g", "energy", "energy_decimal", "energy_resolution",
            "arithmetic_resolution", "lineage_refinement_change", "attempt_id", "max_force",
            "lambda_min", "stability", "source_campaign", "source_state_path", "min_bond")}
        sector.update(selection)
        sector.update({"state_path": state_out.relative_to(out).as_posix(),
                       "state_sha256": sha256(state_out), "search_attempts": len(grouped[sector_id]),
                       "previous_selected_attempt_id": previous[sector_id]["attempt_id"],
                       "saved_mode_residual": modes["residual_max"],
                       "saved_mode_scaled_residual": modes["scaled_residual_max"],
                       "energy_resolution_kind": "empirical arithmetic/nearby-lineage allowances recentered to cover known-candidate lower envelope; conditional, no unsearched-minimum bound",
                       "global_minimum_certified": False})
        sectors.append(sector)
    failed = [check for check in checks if not check["passed"]]
    summary = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "status": "passed" if not failed else "failed",
        "attempt_count": len(candidates), "sector_count": len(sectors),
        "verified_artifact_count": len(verified), "check_count": len(checks),
        "failed_check_count": len(failed), "checks_passed": len(checks)-len(failed),
        "stability_counts": dict(Counter(s["stability"] for s in sectors)),
        "changed_selections": sum(s["attempt_id"] != s["previous_selected_attempt_id"] for s in sectors),
        "max_energy_resolution": max(s["energy_resolution"] for s in sectors),
        "max_saved_mode_scaled_residual": max(s["saved_mode_scaled_residual"] for s in sectors),
        "recomputed_modes": bool(recompute_modes),
        "precision_note": "float64 stored coordinates and trigonometry; long-double differences/products/accumulation",
        "resolution_note": "empirical numerical allowance; no rigorous enclosure and no bound on unsearched minima",
        "scope": "best-found fixed-winding equilibria; local stability screen, no global-minimum certificate",
        "wall_seconds": time.perf_counter()-started,
        "review_provenance_sha256": sha256(review/"provenance.json"),
        "parent_provenance_sha256": review_manifest["parent_provenance_sha256"],
    }
    write_csv(destination/"candidates.csv", candidates)
    write_csv(destination/"sectors.csv", sectors)
    write_csv(destination/"checks.csv", checks)
    result = {"candidates": candidates, "sectors": sectors, "checks": checks, "summary": summary}
    (destination/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    manifest = {"schema_version": 1, "kind": "stage03_audited_stage02_import", **summary,
                "verified_inputs_sha256": verified,
                "artifacts_sha256": {p.relative_to(destination).as_posix(): sha256(p)
                    for p in sorted(destination.rglob("*")) if p.is_file() and p.name != "manifest.json"}}
    (destination/"manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False)+"\n")
    (out/"import_result.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    if failed:
        raise ValueError(f"Stage 2 import physics checks failed: {len(failed)}; first: {failed[0]}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--recompute-modes", action="store_true")
    args = parser.parse_args()
    result = audit_import(args.project, args.output, args.recompute_modes)
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
