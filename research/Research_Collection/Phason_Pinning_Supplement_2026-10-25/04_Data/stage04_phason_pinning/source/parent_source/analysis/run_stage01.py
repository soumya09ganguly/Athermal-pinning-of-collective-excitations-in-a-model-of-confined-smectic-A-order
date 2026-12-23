#!/usr/bin/env python3
"""Build, run and document the fixed Stage 01 validation experiment.

All simulation numbers come from the C executable. Python records provenance
and renders the figures; it does not replace the C calculations.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def provenance() -> dict:
    files = sorted(set(ROOT.glob("src/*.c")) | set(ROOT.glob("include/*.h")) |
                   set(ROOT.glob("tests/*.c")) | set(ROOT.glob("analysis/*.py")) |
                   set(ROOT.glob("docs/*.md")) |
                   {ROOT / "Makefile", ROOT / "configs/stage01.json", ROOT / "README.md",
                    ROOT / "requirements.txt", ROOT / "requirements-lock.txt"})
    hashes = {str(p.relative_to(ROOT)): sha256(p) for p in files if p.is_file()}
    combined = hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()
    compiler = subprocess.run(["make", "--no-print-directory", "-s", "compiler-info"], cwd=ROOT,
                              capture_output=True, text=True, check=True).stdout.splitlines()[0]
    try:
        packages = subprocess.run([sys.executable, "-m", "pip", "freeze"],
                                  capture_output=True, text=True, check=True).stdout.splitlines()
    except subprocess.CalledProcessError:
        packages = []
    return {
        "schema_version": 1,
        "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "project": "FK chain / Stage 01",
        "source_sha256": hashes,
        "source_set_sha256": combined,
        "compiler": compiler,
        "build_command": "make all (see archived Makefile and build.log)",
        "platform": platform.platform(),
        "python": sys.version,
        "python_packages": packages,
        "units": {"length": "b", "energy": "K b^2", "time": "sqrt(m/K)"},
        "status": "started",
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="New run directory; existing directories are rejected")
    args = parser.parse_args()
    stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out = args.output or ROOT / "runs" / ("stage01_" + stamp)
    if not out.is_absolute():
        out = ROOT / out
    out.mkdir(parents=True, exist_ok=False)
    manifest = provenance()
    manifest["run_id"] = out.name
    manifest["command"] = [sys.executable, *sys.argv]
    manifest["resolved_config"] = json.loads((ROOT / "configs/stage01.json").read_text())
    (out / "config.json").write_text(json.dumps(manifest["resolved_config"], indent=2) + "\n")
    snapshot = out / "source"
    for name in manifest["source_sha256"]:
        dst = snapshot / name
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_bytes((ROOT / name).read_bytes())
    start = time.perf_counter()
    try:
        with (out / "build.log").open("w") as log:
            subprocess.run(["make", "all"], cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=True)
        binary = ROOT / "build/fk_validate"
        manifest["executable_sha256"] = sha256(binary)
        with (out / "validation.log").open("w") as log:
            result = subprocess.run([str(binary), str(out)], cwd=ROOT,
                                    stdout=log, stderr=subprocess.STDOUT, check=False)
        manifest["validation_exit_code"] = result.returncode
        manifest["status"] = "numerical_checks_passed" if result.returncode == 0 else "numerical_checks_failed"
        (out / "provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")
        subprocess.run([sys.executable, str(ROOT / "analysis/plot_stage01.py"), str(out)],
                       cwd=ROOT, check=True)
        manifest["status"] = "complete" if result.returncode == 0 else "failed"
        manifest["wall_seconds"] = time.perf_counter() - start
        manifest["completed_utc"] = dt.datetime.now(dt.timezone.utc).isoformat()
        manifest["artifacts_sha256"] = {
            str(p.relative_to(out)): sha256(p) for p in sorted(out.rglob("*"))
            if p.is_file() and p.name not in ("provenance.json",)
        }
        (out / "provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")
        print(f"Run: {out}")
        print(f"Status: {manifest['status']}")
        print(f"Visual guide: {out / 'index.html'}")
        print(f"Scientific report: {out / 'REPORT.md'}")
        return result.returncode
    except (OSError, subprocess.CalledProcessError) as exc:
        manifest["status"] = "incomplete"
        manifest["error"] = str(exc)
        manifest["wall_seconds"] = time.perf_counter() - start
        (out / "provenance.json").write_text(json.dumps(manifest, indent=2) + "\n")
        print(f"Run failed; details retained at {out}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
