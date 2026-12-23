#!/usr/bin/env python3
"""Reproducible runtime-configured, stability-screened FK equilibrium campaigns."""
from __future__ import annotations

import os
for _variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_variable] = "1"
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time

import numpy as np
from stage02_physics import evaluate, stability, equivalent, diagnostics

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def atomic_json(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False, default=lambda item: item.tolist() if isinstance(item, np.ndarray) else item.item()) + "\n")
    temporary.replace(path)


def write_table(path, rows, fields=None):
    if fields is None:
        fields = list(dict.fromkeys(key for row in rows for key in row))
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields or ["status"])
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def load_u(path):
    values = np.genfromtxt(path, delimiter=",", names=True)
    return np.atleast_1d(values["u"]).astype(float)


def save_input(path, u):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["index", "u"])
        writer.writerows((i, format(float(value), ".17g")) for i, value in enumerate(u))


def sector_id(n, j, g):
    strength = format(g, ".17g").replace(".", "d").replace("-", "m").replace("+", "p")
    return f"N{n}_j{'p' if j >= 0 else 'm'}{abs(j)}_g{strength}"


def valid_integer(value, name, minimum=None):
    if type(value) is not int or (minimum is not None and value < minimum):
        raise ValueError(f"invalid integer {name}")
    return value


def resolve_config(path):
    config = json.loads(path.read_text())
    allowed={"schema_version","stage","sizes","g_values","charges","max_charge_fraction",
             "negative_audits","cold_starts","extra_random_starts","random_seed","solver",
             "refinement_tolerances","saddle_escape","continuation","run_controls","notes",
             "units","boundary","delta_relaxation","seed_algorithm"}
    if set(config)-allowed:
        raise ValueError("unknown configuration fields: "+", ".join(sorted(set(config)-allowed)))
    if not config.get("charges") and "max_charge_fraction" not in config:
        raise ValueError("at least one winding sector must be requested")
    if config.get("schema_version") != 1:
        raise ValueError("unsupported configuration schema")
    if not config["sizes"] or not config["g_values"]:
        raise ValueError("size and g lists must be nonempty")
    if len(set(config["sizes"])) != len(config["sizes"]) or len(set(config["g_values"])) != len(config["g_values"]):
        raise ValueError("duplicate size or g values")
    for n in config["sizes"]:
        valid_integer(n, "N", 2)
        if n > 2048:
            raise ValueError("N exceeds this campaign's validated allocation limit")
    for g in config["g_values"]:
        if isinstance(g, bool) or not isinstance(g, (int, float)) or not math.isfinite(g) or g < 0:
            raise ValueError("invalid g")
    for j in config.get("charges", []) + config.get("negative_audits", []):
        valid_integer(j, "j")
    fraction = config.get("max_charge_fraction")
    if fraction is not None and (not isinstance(fraction, (int, float)) or
                                 not math.isfinite(fraction) or fraction < 0 or fraction > 1):
        raise ValueError("invalid maximum charge fraction")
    for n in config["sizes"]:
        if any(n + j <= 0 for j in config.get("charges", []) + config.get("negative_audits", [])):
            raise ValueError("M=N+j must be positive")
    solver = config["solver"]
    for name in ("history", "max_iterations"):
        valid_integer(solver[name], name, 1)
    if solver["history"] > 100:
        raise ValueError("excessive L-BFGS memory")
    if not math.isfinite(solver["force_tolerance"]) or solver["force_tolerance"] <= 0:
        raise ValueError("invalid force tolerance")
    valid_integer(config["random_seed"], "random seed", 0)
    valid_integer(config.get("cold_starts", 12), "cold starts", 1)
    valid_integer(config.get("extra_random_starts", 2), "extra starts", 0)
    if config.get("cold_starts", 12) > 12:
        raise ValueError("at most twelve named cold recipes; use extra_random_starts")
    for tolerance in config.get("refinement_tolerances", [1e-11, 1e-12]):
        if not isinstance(tolerance, (int, float)) or not math.isfinite(tolerance) or tolerance <= 0:
            raise ValueError("invalid refinement tolerance")
    config["units"] = {"length": "b", "energy": "K b^2", "force": "K b",
                       "time": "sqrt(m/K)", "eigenvalues": "K/m in physical units"}
    config["boundary"] = "u[n+N]=u[n]+j; perturbations periodic; no fixed coordinate"
    config["delta_relaxation"] = 0.0
    config["seed_algorithm"] = "stage02-periodic-bond-v1; PCG64; initial arrays archived"
    return config


def periodic_train(n, signs, centers, g):
    width = 1 / (2 * np.pi * np.sqrt(max(g, 1e-12)))
    coordinate = np.arange(n, dtype=float) + .5
    if width > n:
        return sum(signs)*np.arange(n,dtype=float)/n + .173
    increments = np.zeros(n)
    images = max(2, int(math.ceil(12 * width / n)))
    for sign, center in zip(signs, centers):
        weight = np.zeros(n)
        for image in range(-images, images + 1):
            argument = np.abs((coordinate - center + image * n) / width)
            weight += 2 * np.exp(-argument) / (1 + np.exp(-2 * argument))
        increments += sign * weight / weight.sum()
    j = int(sum(signs))
    u = np.r_[0., np.cumsum(increments[:-1])]
    first_center = float(centers[0]) % n
    phase_at_center = np.interp(first_center, np.arange(n + 1), np.r_[u, float(j)])
    u += .5 * signs[0] - phase_at_center
    return u


def seed_state(n, j, g, recipe, seed):
    rng = np.random.Generator(np.random.PCG64(seed))
    coordinate = np.arange(n, dtype=float)
    family = recipe["family"]
    if g == 0:
        return j*coordinate/n + recipe.get("phase",0.) + recipe.get("noise",0.)*rng.standard_normal(n)
    if family == "uniform":
        u = j * coordinate / n + recipe.get("phase", 0.)
    else:
        charge = 1 if j >= 0 else -1
        signs = [charge] * abs(j)
        if family == "pair" or not signs:
            signs += [1, -1]
        count = len(signs)
        centers = (np.arange(count) + .5) * n / count
        centers += recipe.get("offset", 0.)
        if family == "uneven":
            centers += .25 * n / count * np.sin(2 * np.pi * (np.arange(count) + .3) / count)
        if family == "cluster":
            centers = n / 2 + (np.arange(count) - (count - 1) / 2) * max(2., n / (5 * count))
        if family == "random":
            centers = np.sort(rng.uniform(0, n, count))
        centers %= n
        order = np.argsort(centers)
        u = periodic_train(n, [signs[i] for i in order], centers[order], g)
        u += recipe.get("phase", 0.)
    noise = recipe.get("noise", 0.)
    if noise:
        u += noise * rng.standard_normal(n)
    return u


COLD_RECIPES = [
    {"family": "uniform", "phase": .0},
    {"family": "uniform", "phase": .25},
    {"family": "uniform", "phase": .5},
    {"family": "uniform", "phase": .173, "noise": .03},
    {"family": "even", "offset": 0.},
    {"family": "even", "offset": .5},
    {"family": "uneven", "offset": .17},
    {"family": "cluster", "offset": .33},
    {"family": "random", "noise": .01},
    {"family": "random", "noise": .1},
    {"family": "pair", "offset": .23, "noise": .01},
    {"family": "even", "offset": .31, "phase": .07, "noise": .03},
]


class Campaign:
    def __init__(self, out, config, resume=False):
        self.out, self.config = out, config
        self.rows, self.sectors, self.checks, self.escapes = [], {}, [], []
        self.started = time.perf_counter()
        self.cache = {}
        selected = sorted(p for pattern in ("src/*.c", "include/*.h", "analysis/*.py",
                                             "configs/*.json", "tests/*", "docs/*.md")
                          for p in ROOT.glob(pattern) if p.is_file())
        selected += [ROOT / name for name in ("Makefile", "README.md", "requirements.txt",
                                               "requirements-lock.txt")]
        hashes = {str(p.relative_to(ROOT)): sha(p) for p in sorted(set(selected))}
        if resume:
            self.provenance = json.loads((out / "provenance.json").read_text())
            if self.provenance["source_sha256"] != hashes or json.loads((out / "config_resolved.json").read_text()) != config:
                raise ValueError("resume rejected: source or resolved configuration changed")
            for relative, digest in self.provenance.get("artifacts_sha256", {}).items():
                if not (out/relative).is_file() or sha(out/relative) != digest:
                    raise ValueError("resume rejected: artifact hash mismatch: " + relative)
            if sha(out / "bin/fk_equilibrium") != self.provenance["executable_sha256"]:
                raise ValueError("resume rejected: executable hash changed")
        else:
            out.mkdir(parents=True, exist_ok=False)
            for name in ("attempts", "inputs", "logs", "tables", "figures", "bin", "source"):
                (out / name).mkdir()
            atomic_json(out / "config_resolved.json", config)
            for relative in hashes:
                dest = out / "source" / relative
                dest.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(ROOT / relative, dest)
            command = ["cc", "-O2", "-std=c11", "-Wall", "-Wextra", "-Wpedantic", "-Werror",
                       "-I" + str(out / "source/include"), str(out / "source/src/fk.c"),
                       str(out / "source/src/relax.c"), str(out / "source/src/equilibrium.c"),
                       "-lm", "-o", str(out / "bin/fk_equilibrium")]
            with (out / "build.log").open("w") as log:
                subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
            packages = subprocess.run([sys.executable, "-m", "pip", "freeze"], text=True, capture_output=True, check=True).stdout.splitlines()
            self.provenance = {
                "schema_version": 1, "run_id": out.name, "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
                "source_sha256": hashes, "source_set_sha256": hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest(),
                "build_command": command, "compiler": subprocess.run(["cc", "--version"], text=True, capture_output=True, check=True).stdout.splitlines()[0],
                "executable_sha256": sha(out / "bin/fk_equilibrium"), "platform": platform.platform(),
                "python": sys.version, "python_packages": packages, "command": sys.argv,
                "status": "running", "scope": "best-found finite-sector equilibrium library; no transition-order or phason conclusion",
            }
        self.provenance["status"] = "running"
        atomic_json(out / "provenance.json", self.provenance)

    def check(self, name, value, limit):
        value = float(value)
        self.checks.append({"check": name, "metric": value if math.isfinite(value) else None,
                            "limit": float(limit), "passed": int(math.isfinite(value) and value <= limit)})

    def attempt(self, n, j, g, u, family, stage="survey", parent="", tolerance=None, metadata=None, delta=0., evaluate_only=False):
        sid = sector_id(n, j, g)
        number = sum(row["sector_id"] == sid for row in self.rows)
        task_id = f"{sid}__{number:03d}_{family}"
        task_path = self.out / "inputs" / (task_id + ".task.json")
        task = json.loads(task_path.read_text()) if task_path.exists() else {"attempt_id": task_id, "interrupted_predecessors": []}
        aid = task["attempt_id"]
        folder = self.out / "attempts" / aid
        if folder.exists() and not (folder / "attempt_record.json").exists():
            task["interrupted_predecessors"].append(aid)
            aid = task_id + "_retry" + str(len(task["interrupted_predecessors"]))
            task["attempt_id"] = aid
            folder = self.out / "attempts" / aid
        atomic_json(task_path, task)
        tolerance = tolerance or self.config["solver"]["force_tolerance"]
        initialization = {"attempt_id": aid, "sector_id": sid, "N": n, "j": j, "M": n + j, "g": g,
                          "delta": delta, "seed_family": family, "stage": stage, "parent_id": parent,
                          "tolerance": tolerance, "metadata": metadata or {},
                          "interrupted_predecessors": task["interrupted_predecessors"],
                          "restart_kind": "cold_task_restart" if task["interrupted_predecessors"] else "new_attempt",
                          "input_sha256": hashlib.sha256(np.asarray(u, dtype="<f8").tobytes()).hexdigest()}
        record = folder / "attempt_record.json"
        if record.exists():
            prior = json.loads(record.read_text())
            if prior["initialization"] != initialization:
                raise ValueError("resume input identity mismatch: " + aid)
            for relative, digest in prior["hashes"].items():
                if sha(folder / relative) != digest:
                    raise ValueError("resume artifact mismatch: " + aid)
            row = prior["row"]
            self.rows.append(row)
            self.cache[aid] = load_u(folder / "final.csv")
            return row
        folder.mkdir()
        input_path = self.out / "inputs" / (aid + ".csv")
        save_input(input_path, u)
        atomic_json(self.out / "inputs" / (aid + ".initialization.json"), initialization)
        command = [str(self.out / "bin/fk_equilibrium"), "--n", str(n), "--j", str(j),
                   "--g", repr(float(g)), "--delta", repr(float(delta)), "--input", str(input_path),
                   "--output", str(folder), "--tolerance", repr(tolerance),
                   "--max-iterations", str(self.config["solver"]["max_iterations"]),
                   "--history", str(self.config["solver"]["history"])]
        if evaluate_only:
            command.append("--evaluate-only")
        start = time.perf_counter()
        log_path = self.out / "logs" / (aid + ".log")
        with log_path.open("w") as log:
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, timeout=180)
        shutil.copy2(log_path, folder / "stdout.log")
        if not (folder / "result.json").exists():
            raise RuntimeError(f"driver produced no result: {aid}; exit {result.returncode}; see {log_path}")
        raw = json.loads((folder / "result.json").read_text())
        final = load_u(folder / "final.csv")
        independent = evaluate(final, j, g, delta)
        state = np.genfromtxt(folder / "final.csv", delimiter=",", names=True)
        energy_error = abs(independent["energy"] - raw["energy"])
        force_error = float(np.max(np.abs(independent["force"] - state["force"])))
        finite = np.isfinite(final).all() and math.isfinite(raw["energy"])
        converged = bool(raw["converged"])
        classification, lam, residual = "not_assessed", None, None
        if converged and not evaluate_only:
            modes = stability(final, j, g, force_tolerance=tolerance)
            vectors = modes.pop("eigenvectors")
            values = modes.pop("eigenvalues")
            np.savez_compressed(folder / "lowest_modes.npz", eigenvalues=values, eigenvectors=vectors)
            classification = modes["classification"]
            lam, residual = float(modes["lambda_min"]), float(modes["residual_max"])
            atomic_json(folder / "stability.json", modes)
        eligible = bool(converged and finite and independent["min_bond"] > 0 and
                        raw["max_force"] <= tolerance and classification in ("positive_curvature", "soft_unresolved")
                        and energy_error <= 1e-10 * max(1., abs(raw["energy"])) and force_error <= 1e-10)
        row = {
            "attempt_id": aid, "sector_id": sid, "N": n, "M": n + j, "j": j, "g": g, "delta": delta,
            "seed_family": family, "stage": stage, "parent_id": parent, "converged": int(converged),
            "termination": raw["termination"], "exit_code": result.returncode, "energy": raw["energy"],
            "spring": raw["spring"], "substrate": raw["substrate"], "max_force": raw["max_force"],
            "rms_force": raw["rms_force"], "force_tolerance": tolerance, "lambda_min": lam,
            "eigen_residual": residual, "stability": classification, "eligible": int(eligible),
            "min_bond": independent["min_bond"], "max_bond": independent["max_bond"],
            "winding_error": independent["winding_error"], "iterations": raw["iterations"],
            "evaluations": raw["evaluations"], "wall_seconds": time.perf_counter() - start,
            "state_path": str((folder / "final.csv").relative_to(self.out)), "cluster_id": "",
            "independent_energy_error": energy_error, "independent_force_error": force_error,
        }
        atomic_json(folder / "initialization.json", initialization)
        atomic_json(record, {"initialization": initialization, "row": row,
                            "hashes": {str(p.relative_to(folder)): sha(p) for p in sorted(folder.iterdir()) if p.is_file()}})
        self.rows.append(row)
        self.cache[aid] = final
        return row

    def best(self, sid):
        usable = [r for r in self.rows if r["sector_id"] == sid and r["eligible"] and r["stage"] != "validation_evaluate"]
        return min(usable, key=lambda r: r["energy"]) if usable else None

    def random_seed(self, sid, index):
        content = f"{self.config['random_seed']}:{sid}:{index}".encode()
        return int.from_bytes(hashlib.sha256(content).digest()[:8], "little")

    def controls(self):
        for n, j in ((2, 1), (11, -2), (32, 4), (64, 0)):
            u = j * np.arange(n) / n + .173
            row = self.attempt(n, j, 0., u, "free_exact", "validation", metadata={"exact_energy": j*j/(2*n)})
            self.check(f"free_energy_N{n}_j{j}", abs(row["energy"] - j*j/(2*n)), 1e-11)
            if row["lambda_min"] is not None:
                self.check(f"free_translation_curvature_N{n}", abs(row["lambda_min"]), 1e-11)
        n, j, g = 11, 2, .013
        u = .173 + j*np.arange(n)/n + .19*np.sin(.73*np.arange(n))
        for delta in (-.17, 0., .23):
            row = self.attempt(n, j, g, u, "reweight_" + str(delta).replace("-", "m").replace(".", "d"),
                               "validation_evaluate", delta=delta, evaluate_only=True)
            independent = evaluate(u, j, g, 0)
            self.check(f"direct_reweight_delta_{delta}", abs(row["energy"] - independent["energy"] + delta*j - n*delta*delta/2), 1e-11)
        row0 = self.attempt(32, 1, .001, .173+np.arange(32)/32, "nonzero_delta_reference", "validation")
        rowd = self.attempt(32, 1, .001, .173+np.arange(32)/32, "nonzero_delta_relax", "validation", delta=.19)
        self.check("nonzero_delta_relax_energy", abs(rowd["energy"] - row0["energy"] + .19 - 32*.19**2/2), 1e-10)
        self.check("nonzero_delta_relax_coordinates", float(np.max(abs(self.cache[row0["attempt_id"]] - self.cache[rowd["attempt_id"]]))), 1e-5)
        for family, center in (("site_saddle", 128.), ("bond_stable", 128.5)):
            z = 2*np.pi*np.sqrt(.01)*(np.arange(256)-center)
            u = np.where(z >= 0, 1-2/np.pi*np.arctan(np.exp(-abs(z))), 2/np.pi*np.arctan(np.exp(-abs(z))))
            row = self.attempt(256, 1, .01, u, family, "validation")
            if family == "site_saddle":
                self.check("known_saddle_has_negative_curvature", 0 if row["stability"] == "unstable" else 1, 0)
                self.escape(row)
            else:
                self.check("known_bond_candidate_positive", 0 if row["stability"] == "positive_curvature" else 1, 0)

    def escape(self, parent):
        if parent["stability"] != "unstable":
            return
        u = self.cache[parent["attempt_id"]]
        vectors = np.load(self.out / "attempts" / parent["attempt_id"] / "lowest_modes.npz")["eigenvectors"]
        direction = vectors[:, 0] / np.max(abs(vectors[:, 0]))
        for amplitude in (.001, .01):
            for sign in (-1, 1):
                perturbed = u + sign*amplitude*direction
                change = evaluate(perturbed, parent["j"], parent["g"])["energy"] - parent["energy"]
                child = self.attempt(parent["N"], parent["j"], parent["g"], perturbed,
                                     "escape", "escape", parent["attempt_id"],
                                     metadata={"sign": sign, "maximum_displacement": amplitude, "initial_energy_change": change})
                self.escapes.append({"parent_id": parent["attempt_id"], "child_id": child["attempt_id"],
                                     "sign": sign, "amplitude": amplitude, "initial_energy_change": change,
                                     "final_energy_change": child["energy"]-parent["energy"]})

    def run_sector(self, n, j, g):
        sid = sector_id(n, j, g)
        prior_count = len(self.rows)
        for index, recipe in enumerate(COLD_RECIPES[:self.config.get("cold_starts", 12)]):
            seed = self.random_seed(sid, index)
            u = seed_state(n, j, g, recipe, seed)
            self.attempt(n, j, g, u, recipe["family"], metadata={"recipe": recipe, "rng": "PCG64", "seed": seed})
        # Forward continuation at the same N,j from the preceding substrate strength.
        lower = [key for key in self.sectors if key[0] == n and key[1] == j and key[2] < g]
        if self.config.get("continuation", True) and lower:
            parent = self.best(self.sectors[max(lower, key=lambda key: key[2])])
            if parent:
                self.attempt(n, j, g, self.cache[parent["attempt_id"]], "continuation_g", "continuation", parent["attempt_id"])
        leading_cold = self.best(sid)
        cold_energy = leading_cold["energy"] if leading_cold else None
        for index in range(self.config.get("extra_random_starts", 2)):
            seed = self.random_seed(sid, 100 + index)
            recipe = {"family": "random", "noise": .03 + .07*index}
            self.attempt(n, j, g, seed_state(n, j, g, recipe, seed), "extra_random", "extra",
                         metadata={"recipe": recipe, "rng": "PCG64", "seed": seed})
        unstable = [r for r in self.rows[prior_count:] if r["stability"] == "unstable"]
        if unstable and self.config.get("saddle_escape", True):
            self.escape(min(unstable, key=lambda r: r["energy"]))
        original = self.best(sid)
        refinement_change = None
        if original:
            parent = original
            for tolerance in self.config.get("refinement_tolerances", [1e-11, 1e-12]):
                parent = self.attempt(n, j, g, self.cache[parent["attempt_id"]], "refine", "refine",
                                      parent["attempt_id"], tolerance=tolerance)
            refinement_change = abs(parent["energy"] - original["energy"])
        final = self.best(sid)
        self.sectors[n, j, g] = sid
        self.sector_metadata[sid] = {
            "energy_refinement_change": refinement_change,
            "search_improvement": max(0., cold_energy-final["energy"]) if final and cold_energy is not None else None}
        print(f"sector {sid}: {len(self.rows)-prior_count} attempts, "
              f"{final['stability'] if final else 'NO USABLE CANDIDATE'}", flush=True)
        self.tables()

    def tables(self, full=False):
        best_rows, distinct, convergence, defect_rows = [], [], [], []
        for key, sid in self.sectors.items():
            candidates = [r for r in self.rows if r["sector_id"] == sid and r["converged"]]
            representatives = []
            for row in (sorted(candidates, key=lambda r: r["energy"]) if full else []):
                match = None
                for representative in representatives:
                    if abs(row["energy"] - representative["energy"]) > 1e-8*max(1., abs(row["energy"])):
                        continue
                    # Identity under exact discrete symmetries only.
                    if equivalent(self.cache[row["attempt_id"]], self.cache[representative["attempt_id"]],
                                  row["j"], coordinate_tolerance=2e-5)["equivalent"]:
                        match = representative["cluster_id"]
                        break
                if match is None:
                    match = sid + "_c" + str(len(representatives))
                    representatives.append(row)
                row["cluster_id"] = match
            distinct.extend(dict(r) for r in representatives)
            best = self.best(sid)
            n, j, g = key
            if best is None:
                best_rows.append({"sector_id": sid, "N": n, "M": n+j, "j": j, "g": g,
                                  "status": "no_usable_candidate", "starts": len(candidates)})
                continue
            chosen = {k: best[k] for k in ("sector_id", "N", "M", "j", "g", "energy", "attempt_id",
                                          "state_path", "lambda_min", "stability", "max_force")}
            chosen.update(self.sector_metadata.get(sid, {}))
            chosen.update(starts=sum(r["sector_id"] == sid for r in self.rows), distinct_minima=len(representatives),
                          status=best["stability"], s=j/n, w=(n+j)/n, filling=n/(n+j))
            tied = [r for r in representatives if r["eligible"] and abs(r["energy"]-best["energy"]) <= 1e-10*max(1., abs(best["energy"]))]
            chosen["energy_tied_distinct_candidates"] = len(tied)
            best_rows.append(chosen)
            xi = 1/(2*np.pi*np.sqrt(g)) if g else None
            convergence.append({"N": n, "j": j, "g": g, "energy": best["energy"],
                                "energy_per_defect": best["energy"]/abs(j) if j else None,
                                "xi": xi, "N_over_xi": n/xi if xi else None, "s": j/n, "attempt_id": best["attempt_id"]})
            if not full:
                continue
            diag = diagnostics(self.cache[best["attempt_id"]], j, g)
            # Save diagnostics separately; JSON scalar metadata remains compact.
            scalar = {k: v for k, v in diag.items() if not isinstance(v, np.ndarray)}
            atomic_json(self.out / "attempts" / best["attempt_id"] / "physical_diagnostics.json", scalar)
            for defect in diag.get("defects", []):
                defect_rows.append({"sector_id": sid, "attempt_id": best["attempt_id"], **defect})
        write_table(self.out/"tables/attempts.csv", self.rows)
        write_table(self.out/"tables/distinct_minima.csv", distinct)
        write_table(self.out/"tables/best_found.csv", best_rows)
        write_table(self.out/"tables/convergence.csv", convergence)
        write_table(self.out/"tables/defects.csv", defect_rows)
        write_table(self.out/"tables/coverage.csv", best_rows)
        write_table(self.out/"tables/checks.csv", self.checks, ["check", "metric", "limit", "passed"])
        write_table(self.out/"tables/saddle_escape.csv", self.escapes)
        interrupted = [{"attempt_id":p.name,"status":"interrupted_task_retained","directory":str(p.relative_to(self.out))}
                       for p in (self.out/"attempts").iterdir() if p.is_dir() and not (p/"attempt_record.json").exists()]
        write_table(self.out/"tables/interrupted.csv", interrupted)

    def run(self):
        self.sector_metadata = {}
        if self.config.get("run_controls", True):
            self.controls()
        for n in self.config["sizes"]:
            charges = self.config.get("charges", [])
            if "max_charge_fraction" in self.config:
                charges = list(range(int(n*self.config["max_charge_fraction"])+1))
            charges = sorted(set(charges + self.config.get("negative_audits", [])))
            for g in sorted(self.config["g_values"]):
                for j in charges:
                    self.run_sector(n, j, g)
        if self.config.get("continuation", True):
            for n, j, g in sorted(self.sectors, key=lambda key: (key[0], key[1], -key[2])):
                higher = [key for key in self.sectors if key[0] == n and key[1] == j and key[2] > g]
                if higher:
                    parent = self.best(self.sectors[min(higher, key=lambda key: key[2])])
                    if parent:
                        self.attempt(n, j, g, self.cache[parent["attempt_id"]], "continuation_reverse",
                                     "continuation", parent["attempt_id"])
        # Aggregate independent implementation checks across all attempts.
        self.check("all_c_python_energy_agreement", max(r["independent_energy_error"]/max(1.,abs(r["energy"])) for r in self.rows), 1e-10)
        self.check("all_c_python_force_agreement", max(r["independent_force_error"] for r in self.rows), 1e-10)
        self.check("all_twisted_winding_checks", max(abs(r["winding_error"]) for r in self.rows), 1e-10)
        self.check("all_bond_ordering", 0 if min(r["min_bond"] for r in self.rows) > 0 else 1, 0)
        for key, sid in self.sectors.items():
            n,j,g = key
            best = self.best(sid)
            self.check("usable_"+sid, 0 if best else 1, 0)
            if best:
                self.check("energy_lower_bound_"+sid, max(0., j*j/(2*n)-best["energy"]), 1e-10)
                if j == 0:
                    self.check("commensurate_zero_"+sid, abs(best["energy"]), 1e-10)
                if j > 0 and (n,-j,g) in self.sectors:
                    opposite = self.best(self.sectors[n,-j,g])
                    if opposite:
                        self.check("charge_symmetry_"+sid, abs(best["energy"]-opposite["energy"]), 1e-8)
        self.tables(full=True)
        self.provenance["status"] = "numerical_checks_passed" if all(c["passed"] for c in self.checks) else "numerical_checks_failed"
        self.provenance["wall_seconds"] = time.perf_counter()-self.started
        self.provenance["attempt_count"] = len(self.rows)
        self.provenance["sector_count"] = len(self.sectors)
        atomic_json(self.out/"provenance.json", self.provenance)

    def seal(self):
        for folder in (self.out/"attempts").iterdir():
            record = folder/"attempt_record.json"
            if record.exists():
                data=json.loads(record.read_text())
                data["hashes"]={str(p.relative_to(folder)):sha(p) for p in folder.iterdir() if p.is_file() and p.name!="attempt_record.json"}
                atomic_json(record,data)
        self.provenance["completed_utc"] = dt.datetime.now(dt.timezone.utc).isoformat()
        self.provenance["artifacts_sha256"] = {
            str(p.relative_to(self.out)):sha(p) for p in sorted(self.out.rglob("*"))
            if p.is_file() and p != self.out/"provenance.json"}
        if self.provenance["status"] == "numerical_checks_passed":
            self.provenance["status"] = "complete"
        atomic_json(self.out/"provenance.json",self.provenance)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config",type=Path,default=ROOT/"configs/stage02_pilot.json")
    parser.add_argument("--output",type=Path)
    parser.add_argument("--resume",action="store_true")
    parser.add_argument("--no-plots",action="store_true")
    args=parser.parse_args()
    config=resolve_config(args.config.resolve())
    out=(args.output or ROOT/"runs"/("stage02_"+dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ"))).resolve()
    campaign=Campaign(out,config,args.resume)
    if not args.resume:
        shutil.copy2(args.config,out/"config_original.json")
    try:
        campaign.run()
        if not args.no_plots and not (out/"STAGE02_REPORT.pdf").exists():
            subprocess.run([sys.executable,str(out/"source/analysis/plot_stage02.py"),str(out)],check=True,env=os.environ.copy())
        campaign.seal()
    except Exception as error:
        campaign.provenance["status"]="incomplete"
        campaign.provenance["error"]=repr(error)
        atomic_json(out/"provenance.json",campaign.provenance)
        raise
    print(f"Run {out}: {campaign.provenance['status']}; {len(campaign.rows)} attempts",flush=True)
    return 0 if campaign.provenance["status"]=="complete" else 1


if __name__=="__main__":
    raise SystemExit(main())
