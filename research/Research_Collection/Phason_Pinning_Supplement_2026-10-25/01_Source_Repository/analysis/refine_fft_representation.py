#!/usr/bin/env python3
"""Append an independently checked fourth physical-density FFT grid.

Run only after the equilibrium/mode writers stop.  The direct Fourier spectrum
and all existing grid arrays are preserved numerically.  This supplements the
representation test; it does not relax coordinates or change gap decisions.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import time

import numpy as np

from structure_factor import cic_structure_factor, physical_positions


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def atomic_json(path,value):
    path=Path(path);temp=path.with_name(path.name+".tmp")
    temp.write_text(json.dumps(value,indent=2,allow_nan=False)+"\n");temp.replace(path)


def table(path,rows):
    fields=list(dict.fromkeys(key for row in rows for key in row))
    with Path(path).open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=fields);writer.writeheader()
        writer.writerows(rows)


def refine(run):
    run=Path(run);path=run/"results.json";raw=path.read_bytes();before=hashlib.sha256(raw).hexdigest()
    result=json.loads(raw);archive=run/"validation"/"development"/"fft_before_factor128"
    marker=run/"validation"/"fft_factor128.json"
    if marker.exists():
        record=json.loads(marker.read_text())
        if record["updated_results_sha256"]!=sha(path):
            raise ValueError("Existing fourth-grid record does not match current results; inspect before re-running")
        return record
    if archive.exists():raise ValueError("An interrupted fourth-grid refinement is already recorded; inspect before recovery")
    archive.mkdir(parents=True)
    (archive/"results.json").write_bytes(raw)
    for filename in ("checks.csv","fft_convergence.csv"):
        if (run/"tables"/filename).exists():shutil.copy2(run/"tables"/filename,archive/filename)
    original_spectra=[dict(path=row["spectrum_path"],sha256=sha(run/row["spectrum_path"])) for row in result["states"]]
    atomic_json(archive/"spectra_before.json",original_spectra)
    started=time.perf_counter();rows=[];newchecks=[];existing=[]
    for state in result["states"]:
        source=run/state["spectrum_path"]
        with np.load(source,allow_pickle=False) as data:arrays={key:data[key].copy() for key in data.files}
        x,length=physical_positions(arrays["u"],state["j"])
        grid=2**int(np.ceil(np.log2(128*length)))
        if "fft_S_128" in arrays:
            matches=[row for row in result["fft_rows"] if row["id"]==state["id"] and row["grid_size"]==grid]
            if len(matches)!=1:raise ValueError("Existing fourth-grid array lacks one matching numerical row")
            existing.append(dict(id=state["id"],grid_size=grid,
                amplitude_error_corrected=matches[0]["amplitude_error_corrected"],
                spectrum_sha256=sha(source),action="existing factor128 retained without recomputation"))
            state["fft_final_error"]=matches[0]["amplitude_error_corrected"]
            state["fft_final_grid_size"]=grid;state["fft_final_grid_factor"]=128
            continue
        refined=cic_structure_factor(x,length,arrays["k"],grid)
        # Enforce the immutable direct-spectrum reference rather than silently
        # changing its coordinates, normalization or summation convention.
        direct_difference=float(np.max(abs(refined["direct_S"]-arrays["particle_S"]))/state["N"])
        amplitude=float(np.max(refined["normalized_amplitude_error_corrected"]))
        power=float(np.max(refined["normalized_power_error_corrected"]))
        rows.append(dict(id=state["id"],N=state["N"],j=state["j"],g=state["g"],grid_size=grid,
            grid_spacing=length/grid,grid_factor=128,amplitude_error_corrected=amplitude,power_error_corrected=power))
        coarse=min((row for row in result["fft_rows"] if row["id"]==state["id"]),key=lambda row:row["grid_size"])
        for suffix,value,tolerance,detail in [
            ("CIC_mass_128",abs(float(refined["mass_residual"])),1e-9,"Fourth grid retains total particle count"),
            ("FFT_direct_reference_128",direct_difference,2e-14,"Saved direct spectrum remains numerically unchanged"),
            ("FFT_factor128_absolute_amplitude",amplitude,.002,"Fourth-grid normalized amplitude error over the full saved reciprocal range"),
            ("FFT_factor128_vs_factor16_convergence",amplitude/max(coarse["amplitude_error_corrected"],1e-30),.15,"Fourth-grid amplitude error / coarsest-grid error; power maxima need not be monotone")]:
            newchecks.append(dict(name=state["id"]+":"+suffix,passed=bool(np.isfinite(value) and abs(value)<=tolerance),value=float(value),tolerance=tolerance,detail=detail))
        arrays["fft_S_128"]=refined["S_corrected"]
        temp=source.with_name(source.name+".tmp")
        with temp.open("wb") as stream:np.savez_compressed(stream,**arrays)
        # All old arrays must survive the representation-only supplement.
        with np.load(temp,allow_pickle=False) as check:
            if any(not np.array_equal(check[key],value) for key,value in arrays.items()):
                raise ValueError("Numerical array changed during the fourth-grid write")
        temp.replace(source)
        state["fft_final_error"]=amplitude
        state["fft_final_grid_size"]=grid;state["fft_final_grid_factor"]=128
    if sha(path)!=before:raise RuntimeError("Production results changed during FFT refinement; stop and reconcile writers")
    result["fft_rows"].extend(rows);result["checks"].extend(newchecks)
    result["summary"].update(checks=len(result["checks"]),passed=sum(r["passed"] for r in result["checks"]),
        all_pass=all(r["passed"] for r in result["checks"]))
    atomic_json(path,result)
    table(run/"tables"/"fft_convergence.csv",result["fft_rows"])
    table(run/"tables"/"checks.csv",result["checks"])
    record=dict(schema_version=1,source_sha256=sha(__file__),prior_results_sha256=before,
        updated_results_sha256=sha(path),new_grid_factor=128,states=len(result["states"]),
        states_refined=len(rows),states_preexisting=len(existing),existing=existing,rows=rows,checks=newchecks,
        all_pass=all(r["passed"] for r in newchecks),wall_seconds=time.perf_counter()-started,
        scope="Representation-only fourth CIC FFT grid; direct spectra, coordinates and all gap classifications retained")
    atomic_json(marker,record)
    return record


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--run",required=True,type=Path)
    args=parser.parse_args();record=refine(args.run)
    print(json.dumps({key:record[key] for key in ("states","all_pass","wall_seconds","updated_results_sha256")},indent=2))
    if not record["all_pass"]:raise SystemExit(2)
