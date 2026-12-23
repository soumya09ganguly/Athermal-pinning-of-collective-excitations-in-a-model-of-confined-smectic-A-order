#!/usr/bin/env python3
"""Verify archived hashes, sector accounting, saved states and low eigenpairs."""
from __future__ import annotations
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from stage02_physics import evaluate


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def audit(root, states=False):
    manifest=json.loads((root/"provenance.json").read_text())
    errors=[]
    for name,digest in manifest["source_sha256"].items():
        if not (root/"source"/name).is_file() or sha(root/"source"/name)!=digest:
            errors.append("source:"+name)
    for name,digest in manifest["artifacts_sha256"].items():
        if not (root/name).is_file() or sha(root/name)!=digest:
            errors.append("artifact:"+name)
    combined=hashlib.sha256(json.dumps(manifest["source_sha256"],sort_keys=True).encode()).hexdigest()
    if combined!=manifest["source_set_sha256"]:
        errors.append("combined source hash")
    if sha(root/"bin/fk_equilibrium")!=manifest["executable_sha256"]:
        errors.append("executable")
    attempts=table(root/"tables/attempts.csv")
    best=table(root/"tables/best_found.csv")
    checks=table(root/"tables/checks.csv")
    if len({row["attempt_id"] for row in attempts})!=len(attempts):
        errors.append("duplicate attempt ID")
    config=json.loads((root/"config_resolved.json").read_text())
    expected=set()
    for n in config["sizes"]:
        charges=config.get("charges",[])
        if "max_charge_fraction" in config:
            charges=list(range(int(n*config["max_charge_fraction"])+1))
        for j in set(charges+config.get("negative_audits",[])):
            for g in config["g_values"]:
                expected.add((n,j,float(g)))
    actual={(int(r["N"]),int(r["j"]),float(r["g"])) for r in best}
    if actual!=expected:
        errors.append("configured sector accounting")
    max_energy_error=max_force_error=max_mode_residual=0.
    for row in best:
        if row.get("stability") not in ("positive_curvature","soft_unresolved"):
            errors.append("unusable best:"+row["sector_id"])
    if states:
        for row in attempts:
            data=np.genfromtxt(root/row["state_path"],delimiter=",",names=True)
            u=np.atleast_1d(data["u"])
            j,g,delta=int(row["j"]),float(row["g"]),float(row["delta"])
            state=evaluate(u,j,g,delta)
            max_energy_error=max(max_energy_error,abs(state["energy"]-float(row["energy"])))
            max_force_error=max(max_force_error,float(np.max(abs(state["force"]-data["force"]))))
            modes_path=root/"attempts"/row["attempt_id"]/"lowest_modes.npz"
            if modes_path.exists():
                with np.load(modes_path) as modes:
                    vectors=modes["eigenvectors"];values=modes["eigenvalues"]
                curvature=4*np.pi**2*g*np.cos(2*np.pi*(u-np.rint(u)))
                product=(2+curvature[:,None])*vectors-np.roll(vectors,1,axis=0)-np.roll(vectors,-1,axis=0)
                residual=float(np.max(np.linalg.norm(product-vectors*values,axis=0)))
                max_mode_residual=max(max_mode_residual,residual)
            if int(row["eligible"]) and (state["min_bond"]<=0 or state["max_force"]>float(row["force_tolerance"])+1e-12):
                errors.append("eligibility:"+row["attempt_id"])
        if max_energy_error>1e-10 or max_force_error>1e-10 or max_mode_residual>1e-10:
            errors.append("independent state/eigenpair residual check")
    return {"schema_version":1,"run_id":root.name,"status":manifest["status"],
            "recorded_artifacts_verified":len(manifest["artifacts_sha256"]),
            "recorded_source_files_verified":len(manifest["source_sha256"]),
            "attempts":len(attempts),"configured_sectors":len(expected),"saved_sectors":len(best),
            "checks_passed":sum(r["passed"]=="1" for r in checks),"checks_total":len(checks),
            "independent_states_recomputed":states,"max_energy_error":max_energy_error,
            "max_force_error":max_force_error,"max_low_mode_residual":max_mode_residual,
            "errors":errors,"passed":not errors and all(r["passed"]=="1" for r in checks)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("--states",action="store_true")
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    report=audit(args.run.resolve(),args.states)
    result=json.dumps(report,indent=2)+"\n"
    if args.output:
        args.output.write_text(result)
    print(result,end="")
    return 0 if report["passed"] else 1


if __name__=="__main__":
    raise SystemExit(main())
