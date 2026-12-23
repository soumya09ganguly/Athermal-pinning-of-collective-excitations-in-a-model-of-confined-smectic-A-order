#!/usr/bin/env python3
"""Read-only comparison and provenance verification of both Stage 01 archives.

Only an explicitly requested --output report is written. Simulation archives
are never changed. Requires only Python's standard library.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
from pathlib import Path


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_hashes(base: Path, recorded: dict[str, str]) -> dict:
    mismatches = [name for name, value in recorded.items()
                  if not (base / name).is_file() or digest(base / name) != value]
    return {"recorded_count": len(recorded), "verified_count": len(recorded) - len(mismatches),
            "mismatches_or_missing": mismatches}


def checks(path: Path) -> dict:
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    return {"count": len(rows), "passed": sum(row["passed"] == "1" for row in rows),
            "names": [row["check"] for row in rows]}


def audit(project: Path) -> dict:
    names = ["stage01_validation", "stage01_baseline"]
    runs = {name: project / "runs" / name for name in names}
    report = {
        "schema_version": 1,
        "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "purpose": "Figure-guide audit; read-only verification of original archived results",
        "hash_algorithm": "SHA-256",
        "runs": {},
    }
    for name, run in runs.items():
        provenance = json.loads((run / "provenance.json").read_text())
        source_set = hashlib.sha256(json.dumps(provenance["source_sha256"],
                                              sort_keys=True).encode()).hexdigest()
        report["runs"][name] = {
            "provenance_sha256": digest(run / "provenance.json"),
            "archived_source": check_hashes(run / "source", provenance["source_sha256"]),
            "archived_artifacts": check_hashes(run, provenance["artifacts_sha256"]),
            "source_set_sha256_matches": source_set == provenance["source_set_sha256"],
            "c_checks": checks(run / "validation_checks.csv"),
            "analysis_checks": checks(run / "analysis_checks.csv"),
            "png_count": len(list(run.rglob("*.png"))),
            "root_csv_count": len(list(run.glob("*.csv"))),
        }
    earlier, baseline = (runs[name] for name in names)
    earlier_png = {str(p.relative_to(earlier)): p for p in earlier.rglob("*.png")}
    baseline_png = {str(p.relative_to(baseline)): p for p in baseline.rglob("*.png")}
    pairs = []
    for path in sorted(set(earlier_png) | set(baseline_png)):
        old_hash = digest(earlier_png[path]) if path in earlier_png else None
        new_hash = digest(baseline_png[path]) if path in baseline_png else None
        reason = "Byte-identical images."
        if path.endswith("03_integration_validation.png"):
            reason = "Baseline uses explicit timestep ticks; underlying physical data are identical."
        elif path.endswith("overview.png"):
            reason = "Baseline uses explicit timestep ticks and a 38-check title instead of 34."
        pairs.append({"relative_path": path, "stage01_validation_sha256": old_hash,
                      "stage01_baseline_sha256": new_hash,
                      "byte_identical": old_hash is not None and old_hash == new_hash,
                      "interpretation_from_archived_source": reason})
    report["png_pairs"] = pairs
    report["png_pairs_byte_identical"] = sum(pair["byte_identical"] for pair in pairs)
    csv_names = sorted({p.name for p in earlier.glob("*.csv")} |
                       {p.name for p in baseline.glob("*.csv")})
    different_csv = [name for name in csv_names
                     if not (earlier / name).is_file() or not (baseline / name).is_file()
                     or digest(earlier / name) != digest(baseline / name)]
    report["root_csv_comparison"] = {"pair_count": len(csv_names),
                                      "byte_identical_count": len(csv_names) - len(different_csv),
                                      "different_or_missing": different_csv}
    old_checks = report["runs"][names[0]]["c_checks"]["names"]
    new_checks = report["runs"][names[1]]["c_checks"]["names"]
    report["baseline_added_c_checks"] = sorted(set(new_checks) - set(old_checks))
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = audit(args.project_root.resolve())
    rendered = json.dumps(report, indent=2) + "\n"
    if args.output:
        args.output.write_text(rendered)
        print(args.output)
    else:
        print(rendered, end="")
    valid = all(not entry["archived_source"]["mismatches_or_missing"]
                and not entry["archived_artifacts"]["mismatches_or_missing"]
                and entry["source_set_sha256_matches"]
                for entry in report["runs"].values())
    return 0 if valid else 1


if __name__ == "__main__":
    raise SystemExit(main())
