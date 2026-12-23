#!/usr/bin/env python3
"""Render a Stage 02 equilibrium campaign from its saved tables and configurations.

Usage: python analysis/plot_stage02.py RUN_DIRECTORY
Creates figures/{PNG,PDF,SVG}, an illustrated multipage report, a Markdown report
and figure guide, and a local HTML gallery. No archived simulation input is edited.
"""
from __future__ import annotations

import argparse
import csv
import html
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile
import textwrap
from collections import Counter, defaultdict

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "smectic-fk-matplotlib"))
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap, BoundaryNorm
import numpy as np

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 11, "axes.labelsize": 10,
    "figure.dpi": 120, "savefig.dpi": 190,
    "pdf.fonttype": 42, "svg.fonttype": "none",
    "axes.prop_cycle": matplotlib.cycler(color=["#17687b", "#bd5a35", "#577a41", "#745e98", "#c39827", "#387fb4"]),
})
COLORS = ["#17687b", "#bd5a35", "#577a41", "#745e98", "#c39827", "#387fb4", "#8e4c68", "#555555"]


def rows(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def number(record: dict, key: str, default: float = math.nan) -> float:
    try:
        return float(record.get(key, default))
    except (TypeError, ValueError):
        return default


def integer(record: dict, key: str, default: int = 0) -> int:
    value = number(record, key)
    return int(value) if math.isfinite(value) else default


def truth(value) -> bool:
    return str(value).lower() in {"1", "true", "yes", "passed"}


def field(records: list[dict], key: str) -> np.ndarray:
    return np.array([number(record, key) for record in records])


def key(record: dict) -> tuple:
    return integer(record, "N"), integer(record, "j"), number(record, "g")


def note(ax, message: str):
    ax.text(0.5, 0.5, message, transform=ax.transAxes, ha="center", va="center", wrap=True, color="#555555")
    ax.set_xticks([])
    ax.set_yticks([])


def label(record: dict) -> str:
    return f"N={integer(record, 'N')}, j={integer(record, 'j')}, g={number(record, 'g'):g}"


class Campaign:
    def __init__(self, root: Path, output: Path | None = None):
        self.root = root.resolve()
        self.output = output.resolve() if output else self.root
        if self.output != self.root:
            self.output.mkdir(parents=True, exist_ok=False)
        if (self.output / "STAGE02_REPORT.pdf").exists():
            raise ValueError("Analysis already exists; choose a new --output-directory")
        self.figures = self.output / "figures"
        self.figures.mkdir(exist_ok=True)
        self.attempts = rows(self.root / "tables/attempts.csv")
        self.best = rows(self.root / "tables/best_found.csv")
        self.checks = rows(self.root / "tables/checks.csv")
        self.distinct = rows(self.root / "tables/distinct_minima.csv")
        self.convergence = rows(self.root / "tables/convergence.csv")
        self.by_id = {r.get("attempt_id"): r for r in self.attempts}
        self.best_ids = {r.get("attempt_id") for r in self.best}
        self.entries = []
        self.state_cache = {}
        self.pdf = None

    def state(self, record: dict, initial=False) -> list[dict]:
        relative = record.get("state_path", "") or f"attempts/{record.get('attempt_id', '')}/final.csv"
        path = self.root / relative
        if initial:
            path = path.with_name("initial.csv")
        if str(path) not in self.state_cache:
            self.state_cache[str(path)] = rows(path)
        return self.state_cache[str(path)]

    def attempt_directory(self, record: dict) -> Path:
        relative = record.get("state_path", "") or f"attempts/{record.get('attempt_id', '')}/final.csv"
        return (self.root / relative).parent

    def choose(self, count=6) -> list[dict]:
        usable = [r for r in self.best if self.state(r)]
        # Prefer positive winding states, span g and N, and retain the zero-sector reference.
        choices = []
        for predicate in [lambda r: integer(r,"j")==0,lambda r: integer(r,"j")==1,
                          lambda r: integer(r,"j")==2,lambda r: integer(r,"j")>=3]:
            subset=sorted((r for r in usable if predicate(r)),key=lambda r:(number(r,"g"),integer(r,"N"),integer(r,"j")))
            if subset:
                choice=min(subset,key=lambda r:(integer(r,"j"),-number(r,"g"),-integer(r,"N"))) if integer(subset[0],"j")>=3 else subset[0]
                if choice not in choices: choices.append(choice)
        for choice in sorted(usable,key=lambda r:(number(r,"g"),integer(r,"N")),reverse=True):
            if choice not in choices: choices.append(choice)
            if len(choices)>=count: break
        return choices[:count]

    def save(self, fig, stem: str, title: str, paragraphs: list[str], source: str):
        fig.suptitle(title, fontsize=15)
        fig.tight_layout(rect=(0, 0.015, 1, 0.95))
        for extension in ("png", "pdf", "svg"):
            fig.savefig(self.figures / f"{stem}.{extension}", bbox_inches="tight")
        self.pdf.savefig(fig, bbox_inches="tight")
        plt.close(fig)
        entry = {"stem": stem, "title": title, "paragraphs": paragraphs, "source": source}
        self.entries.append(entry)
        self.text_pages(title + " — interpretation", paragraphs + ["Data: " + source])

    def text_pages(self, title: str, paragraphs: list[str]):
        lines = []
        for paragraph in paragraphs:
            lines.extend(textwrap.wrap(paragraph, width=91, break_long_words=False, break_on_hyphens=False))
            lines.append("")
        for start in range(0, len(lines), 46):
            fig = plt.figure(figsize=(8.27, 11.69))
            fig.text(0.085, 0.945, title, fontsize=15, va="top", weight="bold", wrap=True)
            fig.text(0.085, 0.895, "\n".join(lines[start:start + 46]), fontsize=10.6, va="top", linespacing=1.45)
            fig.text(0.085, 0.045, "Stage 02 equilibrium library | saved numerical data | zero temperature", fontsize=8, color="#666666")
            self.pdf.savefig(fig)
            plt.close(fig)

    def exact_controls(self):
        fig, axes = plt.subplots(2, 2, figsize=(12, 9))
        good = sum(truth(r.get("passed")) for r in self.checks)
        checked = [r for r in self.checks if math.isfinite(number(r, "metric")) and number(r, "limit") > 0]
        checked.sort(key=lambda r: abs(number(r, "metric")) / number(r, "limit"), reverse=True)
        checked = checked[:20]
        if checked:
            ratios = np.array([max(abs(number(r, "metric")) / number(r, "limit"), 1e-18) for r in checked])
            colors = ["#17687b" if truth(r.get("passed")) else "#bd5a35" for r in checked]
            axes[0, 0].barh(np.arange(len(checked)), ratios, color=colors)
            axes[0, 0].set_yticks(np.arange(len(checked)), [r.get("check", "")[:36] for r in checked], fontsize=6.8)
            axes[0, 0].set_xscale("log")
            axes[0, 0].axvline(1, color="black", ls="--", lw=1)
            axes[0, 0].set(xlabel="Absolute reported metric / positive limit", title="Up to 20 largest normalized check metrics")
        else:
            note(axes[0, 0], "No finite positive-limit check metrics were saved")
        axes[0, 1].bar(["Passed", "Failed"], [good, len(self.checks)-good], color=["#17687b", "#bd5a35"])
        axes[0, 1].set(ylabel="Number of recorded checks", title=f"Recorded checks: {good}/{len(self.checks)} passed")
        # Show actual initial states of one common sector, so differences are interpretable.
        groups = defaultdict(list)
        for r in self.attempts:
            if (self.attempt_directory(r) / "initial.csv").is_file():
                groups[key(r)].append(r)
        candidates = [group for k, group in groups.items() if k[1] > 0]
        multiple=[group for group in candidates if integer(group[0],"j")>=3]
        candidates=multiple or candidates
        group = max(candidates, key=lambda group: len({r.get("seed_family") for r in group}), default=[])
        selected, families = [], set()
        for r in group:
            family = r.get("seed_family", "unknown")
            if family not in families:
                selected.append(r)
                families.add(family)
            if len(selected) == 6:
                break
        for r in selected:
            state = self.state(r, True)
            n, u = field(state, "index"), field(state, "u")
            if not np.all(np.isfinite(n)):
                n = np.arange(len(u))
            j = integer(r, "j")
            axes[1, 0].plot(np.r_[n, len(u)], np.r_[u-u[0], j], label=r.get("seed_family"), lw=1)
            bond = field(state, "bond")
            if not np.all(np.isfinite(bond)):
                bond = 1 + np.diff(np.r_[u, u[0]+j])
            axes[1, 1].plot(n, bond, lw=1)
        if selected:
            axes[1, 0].legend(fontsize=7, ncol=2)
            axes[1, 0].set(title="Actual initial displacement shapes: " + label(selected[0]))
            axes[1, 1].set(title="Actual initial physical bond lengths")
        else:
            note(axes[1, 0], "Initial configuration files unavailable")
            note(axes[1, 1], "Initial configuration files unavailable")
        axes[1, 0].set(xlabel="Particle index n", ylabel=r"$u_n-u_0$ (display origin only)")
        axes[1, 1].set(xlabel="Bond index n", ylabel=r"$(x_{n+1}-x_n)/b$")
        self.save(fig, "01_controls_and_initial_states", "Exact controls and freely relaxed initial states", [
            f"Recorded result: {good} of {len(self.checks)} saved checks pass. The upper-left panel shows up to twenty largest absolute metric/positive-limit ratios. A zero is displayed at 1e-18 on the logarithmic axis. The passed field in checks.csv remains the authoritative result; a generic ratio does not replace each check's mathematical acceptance rule.",
            "Physics: with substrate strength g=0, a uniformly strained chain has sector minimum C=j^2/(2N). For any g>=0, positivity of substrate energy and the quadratic bond inequality give C>=j^2/(2N). Integer displacements preserve substrate registry. At fixed winding, changing mismatch changes energy by -delta*j+N*delta^2/2 and leaves forces and the Hessian unchanged. The checks exercise these relations where listed in the saved check table.",
            "Numerics and algorithm: the lower panels read the actual initial.csv files for several seed families in one common positive-winding sector. For visual comparison only, u[0] is subtracted from the displacement curves; the solver did not impose that origin or constrain the center of mass. The appended endpoint encodes u[N]=u[0]+j and is not another particle. The physical bond includes the reference spacing: 1+u[n+1]-u[n]. Unequal, clustered, and nearly uniform seeds test different basins while retaining the same net winding. Every coordinate is free during optimization.",
            "Interpretation limits: seed diversity is evidence of search coverage, not a proof of a global minimum. Failed checks remain visible and must be resolved or explicitly qualified before a physical claim is made."
        ], "tables/checks.csv; attempts/*/initial.csv")

    def competition(self):
        fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))
        minima = {}
        for r in self.attempts:
            if math.isfinite(number(r, "energy")) and truth(r.get("converged")) and number(r,"delta",0.)==0.:
                minima[key(r)] = min(minima.get(key(r), math.inf), number(r, "energy"))
        families = sorted({r.get("seed_family", "unknown") for r in self.attempts if number(r,"delta",0.)==0.})
        family_index = {name: i for i, name in enumerate(families)}
        for i, family in enumerate(families):
            subset = [r for r in self.attempts if r.get("seed_family", "unknown") == family and key(r) in minima and truth(r.get("converged")) and number(r,"delta",0.)==0.]
            if not subset:
                continue
            # Tiny deterministic offsets reveal coincident repeated attempts without random jitter.
            x = i + np.linspace(-0.16, 0.16, len(subset))
            excess = np.array([max(0, number(r, "energy")-minima[key(r)]) for r in subset])
            axes[0].scatter(x, excess, s=12, alpha=.55, color=COLORS[i % len(COLORS)])
        axes[0].set_yscale("symlog", linthresh=1e-13)
        axes[0].set_xticks(range(len(families)), families, rotation=48, ha="right", fontsize=7)
        axes[0].set(ylabel="Energy minus lowest force-converged sector energy", title="Initial-state competition; all saved sectors")
        if not families:
            note(axes[0], "No attempt records")
        for i, g in enumerate(sorted({number(r, "g") for r in self.best})):
            subset = [r for r in self.best if number(r, "g") == g]
            axes[1].scatter(field(subset, "j"), field(subset, "distinct_minima"), label=f"g={g:g}", color=COLORS[i % len(COLORS)], s=25, alpha=.7)
        axes[1].set(xlabel="Net winding j", ylabel="Recorded distinct configurations per sector", title="Structural alternatives retained")
        if self.best:
            axes[1].legend(fontsize=8)
        self.save(fig, "02_candidate_competition", "Competing starts and distinct stationary configurations", [
            f"Recorded result: {len(self.attempts)} attempts across {len({key(r) for r in self.attempts})} sectors; {len(self.distinct)} entries in the distinct-configuration table. The left panel includes only zero-mismatch, force-converged attempts with finite energy. Nonzero-mismatch controls are excluded because their total energies contain a different exact branch offset. Every point is compared with the lowest force-converged energy in its own (N,j,g) sector, including unresolved and unstable stationary states. Thus its zero is a comparison reference, not a certificate of stability or global optimality.",
            "Physics: different seed families can relax to the same minimum, different local minima, or a symmetry-trapped saddle. Energy barriers may preserve metastable arrangements. A family that reaches higher energy in one sector has not failed as a numerical procedure; it has found a competing stationary state that may illuminate the landscape.",
            "Numerics and algorithm: small deterministic horizontal offsets distinguish overlapping attempts. The signed logarithmic energy axis retains exact zeros and resolves tiny positive excesses; its linear interval is 1e-13 in reduced energy. The right panel reads the campaign's structural clustering counts; equal energies alone do not imply identical configurations. Exact integer substrate translations and twisted cyclic relabeling can identify physically equivalent states, whereas arbitrary continuous phase alignment can erase a real pinning distinction and is not justified.",
            "Interpretation limits: this figure mixes sectors only after subtracting each sector's own energy reference. It therefore cannot rank winding sectors, determine transition order, or provide a statistical confidence interval for the true ground-state energy."
        ], "tables/attempts.csv; tables/best_found.csv; tables/distinct_minima.csv")

    def relaxation(self):
        fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))
        selected = self.choose(5)
        negatives = [r for r in self.attempts if number(r, "lambda_min") < -1e-9]
        if negatives:
            selected.append(negatives[0])
        energy_counts = 0
        for i, r in enumerate(selected):
            history = rows(self.attempt_directory(r) / "relaxation.csv")
            if not history:
                continue
            iteration = field(history, "iteration")
            forces = field(history, "max_force")
            energies = field(history, "energy")
            text = label(r) + (" saddle" if number(r, "lambda_min") < -1e-9 else "")
            axes[0].semilogy(iteration, np.maximum(forces, 1e-18), label=text, color=COLORS[i % len(COLORS)])
            axes[1].plot(iteration, energies-energies[-1], color=COLORS[i % len(COLORS)])
            energy_counts += 1
        axes[0].axhline(1e-10, ls="--", color="black", lw=1, label="Initial survey force target 1e-10")
        axes[0].set(xlabel="L-BFGS iteration", ylabel=r"$\max_n |F_n|$", title="Stationarity convergence")
        axes[1].set_yscale("symlog", linthresh=1e-13)
        axes[1].set(xlabel="L-BFGS iteration", ylabel="Energy minus this attempt's final energy", title="Optimization energy histories")
        if energy_counts:
            axes[0].legend(fontsize=7)
        else:
            note(axes[1], "No relaxation history files")
        self.save(fig, "03_relaxation_histories", "Relaxation histories: stationarity is a separate test from stability", [
            f"Recorded result: {energy_counts} representative saved histories are shown. The dashed 1e-10 force level is the initial survey target; individual refined attempts may request smaller targets, and their true stopping settings are recorded with the attempt. Values equal to zero receive a 1e-18 plotting floor on the logarithmic force axis.",
            "Physics: these are paths through configuration space chosen by an optimizer. Their horizontal axis is iteration count, not physical time, so the curves do not describe damping, relaxation rates, heat release, or a dynamical mode. A small force establishes a stationary point and must be followed by a Hessian stability assessment.",
            "Numerics and algorithm: the common analytic-gradient L-BFGS solver uses twelve displacement/gradient history pairs to approximate inverse-curvature action. Backtracking accepts an energy-decreasing Armijo step; near rounding limits a documented gradient-reduction fallback can be used. The maximum component of the force need not fall monotonically even while the objective decreases. Energy curves are shifted by each attempt's own final value solely for plotting. Their symlog linear interval is 1e-13; very small changes can be dominated by numerical precision.",
            "Interpretation limits: a smooth convergence curve does not prove the global minimum. Resolved negative curvature can survive a perfectly small force, particularly for a seed trapped by an exact symmetry. Failed and unconverged attempts are retained in the source table even when not among the representative curves."
        ], "attempts/*/relaxation.csv; tables/attempts.csv")

    def stability(self):
        fig, axes = plt.subplots(1, 3, figsize=(15, 5.2))
        classes = sorted({r.get("stability", "unknown") for r in self.attempts})
        for i, classification in enumerate(classes):
            subset = [r for r in self.attempts if r.get("stability", "unknown") == classification and math.isfinite(number(r, "lambda_min"))]
            axes[0].scatter(np.maximum(field(subset, "max_force"), 1e-18), field(subset, "lambda_min"), s=13, alpha=.55, label=classification, color=COLORS[i % len(COLORS)])
        axes[0].set_xscale("log")
        axes[0].set_yscale("symlog", linthresh=1e-9)
        axes[0].axhline(0, color="black", lw=.6)
        axes[0].set(xlabel="Maximum residual force", ylabel=r"Smallest curvature $\lambda_{min}=\Omega^2$", title="Signed local stability")
        if classes:
            axes[0].legend(fontsize=6)
        negative = sorted((r for r in self.attempts if number(r, "lambda_min") < -1e-9), key=lambda r: number(r, "lambda_min"))
        candidate = next((r for r in negative if r.get("seed_family") == "site_saddle"), negative[0] if negative else None)
        plotted_mode = False
        if candidate:
            path = self.attempt_directory(candidate) / "lowest_modes.npz"
            if path.is_file():
                with np.load(path) as modes:
                    vectors = modes.get("eigenvectors")
                    eigenvalues = modes.get("eigenvalues")
                    if vectors is not None and eigenvalues is not None:
                        u = field(self.state(candidate), "u")
                        vectors = np.asarray(vectors)
                        index = int(np.argmin(eigenvalues))
                        if vectors.ndim == 2 and vectors.shape[0] == len(u):
                            vector = vectors[:, index]
                        elif vectors.ndim == 2 and vectors.shape[1] == len(u):
                            vector = vectors[index]
                        else:
                            vector = None
                        if vector is not None and len(u):
                            axes[1].plot(np.arange(len(u)), vector, lw=1.3)
                            axes[1].set(xlabel="Particle index n", ylabel="Unit-normalized displacement eigenvector", title="Resolved unstable mode\n" + label(candidate))
                            amplitudes = np.linspace(-.01, .01, 101)
                            energies = []
                            j, g = integer(candidate, "j"), number(candidate, "g")
                            def energy(q):
                                strain = np.diff(np.r_[q, q[0]+j])
                                return float(np.sum(.5*strain**2 + 2*g*np.sin(np.pi*q)**2))
                            reference = energy(u)
                            energies = [energy(u+a*vector)-reference for a in amplitudes]
                            axes[2].plot(amplitudes, energies, label="Direct energy along saved mode")
                            axes[2].plot(amplitudes, .5*float(eigenvalues[index])*amplitudes**2, ls="--", label="Local quadratic prediction")
                            axes[2].set(xlabel="Displacement amplitude along unit eigenvector", ylabel="Energy minus stationary-point energy", title="Unstable direction lowers the energy")
                            axes[2].legend(fontsize=7)
                            plotted_mode = True
        if not plotted_mode:
            note(axes[1], "No resolved unstable eigenvector available")
            note(axes[2], "Saddle-direction experiment unavailable\nin this campaign")
        escape = [r for r in self.attempts if r.get("stage") == "escape" or "escape" in r.get("seed_family", "")]
        finite = [number(r, "lambda_min") for r in self.attempts if math.isfinite(number(r, "lambda_min"))]
        span = f"{min(finite):.6g} to {max(finite):.6g}" if finite else "unavailable"
        self.save(fig, "04_stability_and_saddle_escape", "Stationary points, signed curvature, and saddle escape", [
            f"Recorded result: smallest-curvature values span {span}; {len(negative)} saved attempts have lambda_min below -1e-9, and {len(escape)} attempt records are marked as escape descendants. The left panel plots every finite saved curvature against its force residual. Classification text comes from the actual campaign table; the 1e-9 symlog interval is a visual reference, not a replacement for residual-aware classification.",
            "Physics: for equal reduced masses, a Hessian eigenvalue is a squared small-oscillation frequency. Positive values give restoring curvature, negative values produce exponential linear instability, and an unresolved value near zero cannot distinguish a very soft gap from a zero mode. Small force and positive curvature are different conditions. An eigenvector describes the spatial displacement pattern associated with the curvature.",
            "Numerics and algorithm: if a resolved saddle and its saved eigenvector are available, the middle panel shows the eigenvector with Euclidean norm one. The right panel independently evaluates the FK energy on the straight path u+a*e using the saved coordinates, winding and g; it compares that energy with one-half*lambda*a^2. This is a local direction test, not a minimized barrier path. Escape attempts perturb both signs of an unstable eigenvector and then free all coordinates again; their final configurations and parent IDs remain in the archive.",
            "Interpretation limits: eigen-equation residuals, eigensolver repeatability and equilibrium precision must accompany near-zero eigenvalues. This plot does not identify a phason merely from a small eigenvalue. A complete pinning barrier would require a separate path calculation, and local positive curvature does not certify a global minimum."
        ], "tables/attempts.csv; attempts/*/lowest_modes.npz; attempts/*/stability.json; attempts/*/final.csv")

    def atlas(self):
        fig, axes = plt.subplots(2, 2, figsize=(12, 9))
        selected = self.choose(6)
        for i, r in enumerate(selected):
            state = self.state(r)
            n, u = np.arange(len(state)), field(state, "u")
            j, g = integer(r, "j"), number(r, "g")
            # Only an exact integer substrate translation is used for display.
            origin = np.round(u[0])
            color = COLORS[i % len(COLORS)]
            axes[0, 0].plot(np.r_[n, len(u)], np.r_[u-origin, u[0]+j-origin], color=color, label=label(r), lw=1.1)
            bond = field(state, "bond")
            if not np.all(np.isfinite(bond)):
                bond = 1+np.diff(np.r_[u, u[0]+j])
            axes[0, 1].plot(n, bond, color=color, lw=1)
            axes[1, 0].plot(n, np.cos(2*np.pi*u), color=color, lw=1)
            local = field(state, "spring_energy")+field(state, "substrate_energy")
            if not np.all(np.isfinite(local)):
                local = .5*(bond-1)**2 + 2*g*np.sin(np.pi*u)**2
            axes[1, 1].plot(n, local, color=color, lw=1)
        axes[0, 0].set(xlabel="Particle index n", ylabel=r"$u_n$ (integer origin shifted)", title="Unwrapped equilibrium displacement")
        axes[0, 1].set(xlabel="Bond index n", ylabel=r"$(x_{n+1}-x_n)/b$", title="Actual longitudinal bond length")
        axes[1, 0].set(xlabel="Particle index n", ylabel=r"$\cos(2\pi u_n)$", title="Substrate registry: +1 minimum, -1 maximum")
        axes[1, 1].set(xlabel="Site / outgoing-bond index n", ylabel="Reduced energy assigned to site", title="Spring plus substrate energy localization")
        if selected:
            axes[0, 0].legend(fontsize=7)
        else:
            for ax in axes.flat:
                note(ax, "No selected equilibrium configuration available")
        self.save(fig, "05_equilibrium_atlas", "Equilibrium atlas: displacement, physical bonds, registry, and energy", [
            f"Recorded result: {len(selected)} representative best-found configurations are plotted, selected to cover zero, single, double and larger net winding where available, while spanning available sizes and couplings. The legend gives every parameter triple. Displayed selections are not a complete sector inventory; the coverage figure and tables give the full library.",
            "Physics: an approximately unit step in unwrapped u is a positive phase slip, while a downward step is a negative phase slip. Localized strain stretches or compresses physical bonds. cos(2*pi*u) distinguishes particles near substrate minima (+1) and maxima (-1). The site energy combines that site's substrate cost with the outgoing spring's elastic cost at zero mismatch, so its sum equals the saved total energy. Such a local assignment is a bookkeeping convention.",
            "Numerics and algorithm: every curve reads a saved final configuration. Only an integer global substrate translation is removed from the displacement display; it preserves energy and registry. The boundary endpoint encodes the winding and is not another particle. The coordinate is particle index, not physical distance; physical position is x/b=n+u. Positive bond length is checked separately, and crossing or overlapping particles would require explicit examination because harmonic springs alone do not impose a hard core.",
            "Interpretation limits: regularly spaced structures may emerge after relaxation but were not imposed on the final state. A smooth-looking displacement profile does not prove stability, convergence, or global optimality. Net winding is the difference between positive and negative defect counts and need not equal the total number of local defects."
        ], "tables/best_found.csv; attempts/*/final.csv")

    def search_precision(self):
        fig, axes = plt.subplots(1, 3, figsize=(15, 5.5))
        selected = self.choose(4)
        for i, best in enumerate(selected):
            subset = [r for r in self.attempts if key(r) == key(best) and math.isfinite(number(r, "energy")) and truth(r.get("converged"))]
            if not subset:
                continue
            energies = field(subset, "energy")
            running = np.minimum.accumulate(energies)
            axes[0].plot(np.arange(1, len(running)+1), running-min(energies), marker=".", ms=3, label=label(best), color=COLORS[i % len(COLORS)])
        axes[0].set_yscale("symlog", linthresh=1e-13)
        axes[0].set(xlabel="Force-converged attempts in recorded order", ylabel="Running best minus final searched energy", title="Search accumulation within selected sectors")
        if selected:
            axes[0].legend(fontsize=6.5)
        keys = ["energy_refinement_change", "search_improvement"]
        counts = []
        for ax, name, title in zip(axes[1:], keys, ["Sensitivity to tighter numerical settings", "Gain from additional search"]):
            subset = [r for r in self.best if math.isfinite(number(r, name))]
            counts.append(len(subset))
            if subset:
                for i, g in enumerate(sorted({number(r, "g") for r in subset})):
                    group = [r for r in subset if number(r, "g") == g]
                    ax.scatter(field(group, "j"), np.abs(field(group, name)), s=20, color=COLORS[i % len(COLORS)], label=f"g={g:g}", alpha=.8)
                ax.set_yscale("symlog", linthresh=1e-13)
                ax.legend(fontsize=7)
                ax.set(xlabel="Net winding j", ylabel="Absolute saved energy change", title=title)
            else:
                note(ax, "No completed comparison saved\nfor this campaign")
                ax.set_title(title)
        for ax in axes:
            bottom,top=ax.get_ylim()
            if top < 1e-13:
                ax.set_ylim(0,1e-13)
                ax.text(.02,.9,"Changes below 1e-13 display scale",transform=ax.transAxes,fontsize=7,color="#666666")
        self.save(fig, "06_search_and_precision", "Search robustness and numerical refinement", [
            f"Recorded result: {counts[0]} sectors contain a finite energy_refinement_change and {counts[1]} contain a finite search_improvement. Blank entries mean unavailable comparisons, not zero changes. The running-best curves use force-converged finite-energy attempts in the recorded table order and subtract the lowest energy observed in that same sector; they include stationary points of every stability classification.",
            "Physics: different basins can remain separated by energy barriers. Additional initial states may lower the best energy by discovering a previously missed arrangement. Tighter optimization, in contrast, tests numerical stationarity and ordering of already found competitors. These sources of uncertainty must be distinguished before interpreting an interaction energy or branch crossing.",
            "Numerics and algorithm: the left panel is a cumulative minimum, so it is nonincreasing by construction. The other panels read the campaign's saved refinement and additional-search comparisons directly and plot their absolute magnitudes. The linear interval of every symlog energy axis is 1e-13. Exact zeros remain zero; values below the demonstrated repeatability floor must be qualified. A monotone record cannot prove that all basins have been searched.",
            "Interpretation limits: initialization outcomes are deterministic search attempts rather than independent thermodynamic samples. Their spread is not a statistical error bar on the ground-state energy. An apparent plateau is useful evidence of robustness only alongside genuinely different initialization families, force checks, curvature checks and explicit missing-comparison counts."
        ], "tables/attempts.csv; tables/best_found.csv")

    def fixed_j(self):
        fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))
        series = defaultdict(list)
        for r in self.best:
            if integer(r, "j") in (1, 2) and math.isfinite(number(r, "energy")):
                series[(integer(r, "j"), number(r, "g"))].append(r)
        used = 0
        for i, ((j, g), group) in enumerate(sorted(series.items())):
            group.sort(key=lambda r: integer(r, "N"))
            if g <= 0:
                continue
            xi = 1/(2*np.pi*np.sqrt(g))
            N = field(group, "N")
            energy = field(group, "energy")/abs(j)
            axes[0].plot(N/xi, energy, marker="o", ms=4, color=COLORS[i % len(COLORS)], label=f"j={j}, g={g:g}")
            reference = number(group[-1], "energy")/abs(j)
            axes[1].plot(N/xi, np.abs(energy-reference), marker="o", ms=4, color=COLORS[i % len(COLORS)])
            used += 1
        axes[0].set(xlabel=r"$N/\xi$, $\xi=1/(2\pi\sqrt{g})$", ylabel="Reduced energy per net defect", title="Fixed j: increasing image separation")
        axes[1].set_yscale("symlog", linthresh=1e-13)
        axes[1].set(xlabel=r"$N/\xi$", ylabel="Absolute difference from largest available N", title="Finite-cell change against a numerical reference")
        if used:
            axes[0].legend(fontsize=8)
        else:
            note(axes[0], "No positive-g j=1 or j=2 configurations")
        self.save(fig, "07_fixed_winding_size", "Fixed winding: dilute-defect and periodic-image convergence", [
            f"Recorded result: {used} (j,g) series with j=1 or j=2 are shown. A single available size appears as one point and cannot establish convergence. The largest available N in each series is used as a finite numerical comparison, not as an exact infinite-chain value; its own difference is exactly zero by construction.",
            "Physics: increasing N at fixed j reduces the net defect concentration j/N and separates periodic images. This probes the isolated-defect or dilute-defect limit. The continuum scale xi=1/(2*pi*sqrt(g)) estimates the core width in particle-index units. N/xi indicates whether the cell is large relative to a core, though g=0 has no finite kink width and is excluded from this scaling.",
            "Numerics and algorithm: energy per net defect is the saved best-found sector energy divided by |j|. The right panel compares each value with the largest computed system of that same j and g. Lines connect discrete computed sizes only; they are not fits. No exponential extrapolation or error estimate is inferred from two or three points, and the smallest visible changes must be compared with solver and search repeatability.",
            "Interpretation limits: this is not a thermodynamic extrapolation at fixed nonzero density. A broad weakly pinned kink can have strong image overlap even in a large-looking chain. A low-energy configuration with unresolved stability retains that qualification in the source table."
        ], "tables/best_found.csv; tables/convergence.csv")

    def fixed_density(self):
        fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))
        series = defaultdict(list)
        for r in self.best:
            N, j = integer(r, "N"), integer(r, "j")
            if N > 0 and j > 0 and math.isfinite(number(r, "energy")):
                # Exact rational density prevents accidental grouping of neighboring fillings.
                divisor = math.gcd(N, j)
                series[(j//divisor, N//divisor, number(r, "g"))].append(r)
        matched = [(k, sorted(group, key=lambda r: integer(r, "N"))) for k, group in series.items() if len({integer(r, "N") for r in group}) >= 2]
        matched_total=len(matched)
        preferred=[item for item in matched if (item[0][0],item[0][1]) in ((1,64),(1,32),(1,16))]
        matched=(sorted(preferred)+sorted(item for item in matched if item not in preferred))[:9]
        for i, ((p, q, g), group) in enumerate(matched):
            N, energies = field(group, "N"), field(group, "energy")
            text = f"s={p}/{q}, g={g:g}"
            axes[0].plot(1/N, energies/N, marker="o", ms=4, lw=1, color=COLORS[i % len(COLORS)], label=text)
            reference = number(group[-1], "energy")/integer(group[-1], "N")
            axes[1].plot(1/N, np.abs(energies/N-reference), marker="o", ms=4, lw=1, color=COLORS[i % len(COLORS)])
        if matched:
            axes[0].legend(fontsize=6.5, ncol=2)
        else:
            note(axes[0], "No nonzero rational density repeated at two sizes")
            note(axes[1], "Fixed-density convergence requires matching j/N")
        axes[0].set(xlabel="Inverse particle number 1/N", ylabel="Reduced energy per particle C/N", title="Exactly matched nonzero winding densities")
        axes[1].set_yscale("symlog", linthresh=1e-13)
        axes[1].set(xlabel="Inverse particle number 1/N", ylabel="Absolute change from largest-N C/N", title="Size sensitivity at fixed density")
        self.save(fig, "08_fixed_density_size", "Fixed winding density: a distinct bulk-size comparison", [
            f"Recorded result: {len(matched)} of {matched_total} matched exact rational (s,g) combinations are shown, prioritizing s=1/64,1/32,1/16 for legibility. Each occurs at two or more distinct sizes. Other matched groups remain in the numerical table. Missing curves represent missing size coverage. The j=0 sector is excluded to avoid a trivial zero-energy line.",
            "Physics: the signed winding density is s=j/N, the mean spacing in substrate periods is w=1+s, the filling is nu=1/(1+s), and the positive net defect density per reduced physical length is j/(N+j). Holding s fixed holds these ratios fixed while increasing both the number of particles and defects. This is the appropriate size comparison for a bulk state at nonzero density; it answers a different question from fixed-j dilution.",
            "Numerics and algorithm: densities are grouped by exact reduced integer fractions j/N, not approximate floating-point matches. Each point uses the saved best-found energy divided by N. The right panel subtracts the largest available N in that exact group, making the final reference zero by definition. Lines only connect available computed sizes and do not imply linear 1/N scaling or a fitted thermodynamic intercept.",
            "Interpretation limits: periodic repetition of a small primitive configuration can make several supercell energies agree exactly while hiding symmetry-breaking alternatives. Diverse unconstrained starts and curvature checks remain necessary. These finite rational cells alone do not establish an irrational phase, a transition order, or a phason."
        ], "tables/best_found.csv; tables/convergence.csv")

    def defect_cost(self):
        fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))
        series = defaultdict(list)
        lookup = {key(r): r for r in self.best}
        for r in self.best:
            if integer(r, "j") > 0 and math.isfinite(number(r, "energy")):
                series[(integer(r, "N"), number(r, "g"))].append(r)
        for i, ((N, g), group) in enumerate(sorted(series.items())):
            group.sort(key=lambda r: integer(r, "j"))
            axes[0].plot(field(group, "j")/N, field(group, "energy")/field(group, "j"), marker=".", ms=5, lw=.8, color=COLORS[i % len(COLORS)], label=f"N={N}, g={g:g}")
        excesses = []
        for (N, j, g), r in sorted(lookup.items()):
            if j == 2 and (N, 1, g) in lookup:
                excesses.append({"N": N, "g": g, "excess": number(r, "energy")-2*number(lookup[(N, 1, g)], "energy")})
        for i, g in enumerate(sorted({r["g"] for r in excesses})):
            group = sorted((r for r in excesses if r["g"] == g), key=lambda r: r["N"])
            axes[1].plot([r["N"] for r in group], [r["excess"] for r in group], marker="o", ms=4, lw=1, color=COLORS[i % len(COLORS)], label=f"g={g:g}")
        axes[0].set(xlabel="Net winding density j/N", ylabel="Reduced energy per net defect C/j", title="Sector cost per net defect")
        axes[1].set_yscale("symlog", linthresh=1e-11)
        axes[1].axhline(0, color="black", lw=.7)
        axes[1].set(xlabel="Particle number N", ylabel=r"$C_{N,2}-2C_{N,1}$", title="Signed finite-cell excess; precision must be assessed")
        if series:
            axes[0].legend(fontsize=6.5, ncol=2)
        if excesses:
            axes[1].legend(fontsize=8)
        self.save(fig, "09_defect_energy_cost", "Per-defect energies and qualified finite-cell excess", [
            f"Recorded result: {len(series)} (N,g) series contribute positive-winding costs and {len(excesses)} cells contain both j=1 and j=2 for a finite-cell excess comparison. The signed excess is retained; the symlog linear interval of 1e-11 is a plotting choice and is not an uncertainty estimate.",
            "Physics: C/j measures the energy cost per net winding unit at zero mismatch. A density dependence can reflect core overlap, elastic interactions, and structural rearrangement. The quantity C[N,2]-2*C[N,1] compares two separate periodic calculations at the same N and g; the one-kink reference already interacts with its own images. It is therefore not automatically the isolated two-kink pair potential.",
            "Numerics and algorithm: all energies come directly from best_found.csv; no continuum energy is substituted. Curves connect available integer sectors. A scientifically useful interaction claim requires independent single-kink size convergence, multiple system sizes, search robustness and tighter-relaxation sensitivity. If the excess is comparable with those numerical changes, its sign remains unresolved even when plotted above or below zero.",
            "Interpretation limits: this figure supplies equilibrium-branch ingredients. Attractive or repulsive interaction, equilibrium soliton entry, and transition order cannot be concluded from one raw finite-cell difference. At fixed delta the exact -delta*j term changes sector rankings, but the full lower-envelope/transition analysis belongs to the subsequent stage."
        ], "tables/best_found.csv; tables/convergence.csv")

    def coverage(self):
        couplings = sorted({number(r, "g") for r in self.best})
        fig, axes = plt.subplots(1, max(1, len(couplings)), figsize=(max(8, 5*len(couplings)), 5.6), squeeze=False)
        codes = {"missing": 0, "failed": 1, "unstable": 2, "soft": 3, "stable": 4}
        color_map = ListedColormap(["#eeeeee", "#a84f45", "#df9d4f", "#d5cc73", "#438d7b"])
        statuses = Counter()
        for ax, g in zip(axes.flat, couplings):
            subset = [r for r in self.best if number(r, "g") == g]
            sizes = sorted({integer(r, "N") for r in subset})
            windings = sorted({integer(r, "j") for r in subset})
            array = np.zeros((len(sizes), len(windings)), dtype=int)
            text = {}
            for r in subset:
                status = (r.get("status", "") + " " + r.get("stability", "")).lower()
                if any(word in status for word in ["failed", "no_candidate", "missing", "unconverged"]):
                    group = "failed"
                elif "unstable" in status or "negative" in status:
                    group = "unstable"
                elif "soft" in status or "unresolved" in status:
                    group = "soft"
                elif any(word in status for word in ["positive", "stable", "accepted", "eligible"]):
                    group = "stable"
                else:
                    group = "soft"
                i, j = sizes.index(integer(r, "N")), windings.index(integer(r, "j"))
                array[i, j] = codes[group]
                text[(i, j)] = str(integer(r, "starts"))
                statuses[group] += 1
            ax.imshow(array, origin="lower", aspect="auto", cmap=color_map, norm=BoundaryNorm(np.arange(-.5, 5), color_map.N), interpolation="nearest")
            ax.set_xticks(range(len(windings)), windings, rotation=90 if len(windings)>18 else 0, fontsize=7)
            ax.set_yticks(range(len(sizes)), sizes)
            ax.set(xlabel="Net winding j", ylabel="Particle number N", title=f"g={g:g}")
            if len(windings) <= 40:
                for (i, j), value in text.items():
                    ax.text(j, i, value, ha="center", va="center", fontsize=6.5)
        if not couplings:
            note(axes[0, 0], "No best-found sector table available")
        handles = [Line2D([0], [0], marker="s", ls="", color=color_map(codes[name]), label=name, markersize=9) for name in codes]
        fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=8, bbox_to_anchor=(.5, -.015))
        self.save(fig, "10_sector_coverage", "Coverage and unresolved sectors; cell labels count search starts", [
            f"Recorded result: {len(self.best)} sector rows are present. Their visual categories are {dict(statuses)}. Each colored cell corresponds to one (N,j,g) row in best_found.csv, and its number is the recorded starts count. The actual status strings remain authoritative. Gray combinations have no row in the saved table; they are not evidence of a failed requested calculation.",
            "Physics: N, winding and substrate strength jointly determine the finite-cell equilibrium problem. A library that is dense in one direction can remain insufficient in another: high winding at a single N cannot establish finite-size convergence, and many sizes at j=1 cannot replace nonzero-density states. Soft curvatures are physically interesting but require a numerical resolution statement.",
            "Numerics and algorithm: status text and stability are mapped to five transparent display classes. Failed/unconverged records receive the failed category, resolved negative curvature is unstable, explicit soft or unresolved text remains soft, and positive-curvature/stable candidates receive stable. Unknown classifications are conservatively shown as soft. No missing cell is silently filled by symmetry or interpolation.",
            "Interpretation limits: the map is an accounting tool. Counts of repeated starts cannot prove basin completeness. Positive curvature is local information, and unresolved cells remain visible rather than being discarded in favor of a cleaner-looking library. Full campaign completion is judged from the requested configuration, check table and report together."
        ], "tables/best_found.csv; config_resolved.json")

    def curvature_refinement(self):
        fig,axes=plt.subplots(1,3,figsize=(15,5.3))
        records=[]
        for child in self.attempts:
            if child.get("stage")!="refine":
                continue
            parent=self.by_id.get(child.get("parent_id"))
            if not parent or not math.isfinite(number(child,"lambda_min")) or not math.isfinite(number(parent,"lambda_min")):
                continue
            a=np.genfromtxt(self.root/parent["state_path"],delimiter=",",names=True)["u"]
            b=np.genfromtxt(self.root/child["state_path"],delimiter=",",names=True)["u"]
            g=number(child,"g")
            diagonal=4*np.pi**2*g*(np.cos(2*np.pi*(a-np.rint(a)))-np.cos(2*np.pi*(b-np.rint(b))))
            records.append({"attempt_id":child["attempt_id"],"parent_id":parent["attempt_id"],
                "N":integer(child,"N"),"j":integer(child,"j"),"g":g,
                "target":number(child,"force_tolerance"),"converged":integer(child,"converged"),
                "energy_change":abs(number(child,"energy")-number(parent,"energy")),
                "lambda_change":abs(number(child,"lambda_min")-number(parent,"lambda_min")),
                "hessian_diagonal_change":float(np.max(abs(diagonal))),
                "coordinate_change":float(np.max(abs(a-b))),
                "max_force":number(child,"max_force")})
        if records:
            for i,g in enumerate(sorted({r["g"] for r in records})):
                group=[r for r in records if r["g"]==g]
                axes[0].scatter([r["max_force"] for r in group],[r["lambda_change"] for r in group],
                    s=10,alpha=.55,label=f"g={g:g}",color=COLORS[i%len(COLORS)])
                axes[1].scatter([r["hessian_diagonal_change"] for r in group],[r["lambda_change"] for r in group],
                    s=10,alpha=.55,color=COLORS[i%len(COLORS)])
                axes[2].scatter([r["j"] for r in group],[r["energy_change"] for r in group],
                    s=10,alpha=.55,color=COLORS[i%len(COLORS)])
            axes[0].set_xscale("symlog",linthresh=1e-14)
            axes[0].set_yscale("symlog",linthresh=1e-12)
            axes[1].set_xscale("symlog",linthresh=1e-12)
            axes[1].set_yscale("symlog",linthresh=1e-12)
            maximum=max(max(r["hessian_diagonal_change"],r["lambda_change"]) for r in records)
            axes[1].plot([0,maximum],[0,maximum],color="black",ls="--",lw=.8)
            axes[2].set_yscale("symlog",linthresh=1e-13)
            axes[2].set_ylim(0,max(1e-13,1.1*max(r["energy_change"] for r in records)))
            axes[0].legend(fontsize=7)
        axes[0].set(xlabel="Refined maximum force",ylabel="Absolute change in lowest signed curvature",title="Curvature sensitivity to equilibrium refinement")
        axes[1].set(xlabel="Largest Hessian diagonal change",ylabel="Absolute change in lowest signed curvature",title="Computed-operator perturbation comparison")
        axes[2].set(xlabel="Net winding j",ylabel="Absolute energy change",title="Energy repeatability in linked refinements")
        with (self.output/"precision_refinement.csv").open("w",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(records[0]) if records else ["status"])
            writer.writeheader();writer.writerows(records)
        emax=max((r["energy_change"] for r in records),default=0.)
        lmax=max((r["lambda_change"] for r in records),default=0.)
        self.save(fig,"11_curvature_refinement","Energy and curvature sensitivity under tighter relaxation",[
            f"Recorded result: {len(records)} linked refinement comparisons have saved eigenpairs. The largest absolute energy change is {emax:.6g}; the largest lowest-curvature change is {lmax:.6g}. Each comparison uses its actual parent attempt, not a different initialization selected by proximity.",
            "Physics: a small residual force can coexist with substantial displacement sensitivity along a soft mode. Tightening the equilibrium solution tests that sensitivity directly. Energy can appear converged while the smallest curvature still changes, so these diagnostics answer different questions.",
            "Numerics and algorithm: the saved parent and child coordinates independently reconstruct the substrate Hessian diagonal. Their spring off-diagonals are identical, so the largest diagonal difference is the operator-norm change between those two computed Hessians. The dashed identity line compares that scale with the lowest-eigenvalue shift; floating-point eigensolver residuals must also be considered. Zero and sub-floor differences remain in the CSV. The symlog intervals and a minimum 1e-13 energy display range avoid visually magnifying machine-level fluctuations.",
            "Interpretation limits: this measures sensitivity between computed refinements, not a rigorous bound to the exact equilibrium and not a phason-gap measurement. Unconverged stricter attempts are identified in precision_refinement.csv. Search incompleteness and finite-size effects remain separate."
        ],"tables/attempts.csv; attempts/*/final.csv; attempts/*/stability.json")

    def documents(self):
        passing = sum(truth(r.get("passed")) for r in self.checks)
        converged = sum(truth(r.get("converged")) for r in self.attempts)
        statuses = Counter(r.get("stability", "unknown") for r in self.best)
        intro = [
            "This report reads the saved Stage 02 tables and actual C-generated configurations. It does not modify or rerun equilibrium searches. Every figure is available as PNG, vector PDF and SVG. Blank comparisons and unresolved curvature retain explicit qualifications.",
            f"Inventory: {len(self.attempts)} attempts; {converged} force-converged attempt records; {len(self.best)} best-found sector rows; {passing}/{len(self.checks)} recorded checks passed. Best-found stability classifications: {dict(statuses)}.",
            "Model and units: x[n]/b=n+u[n], g=V0/(K*b^2), M=N+j, u[n+N]=u[n]+j. Energies are in K*b^2, forces in K*b, and squared frequencies in K/m. All branch-library energies are at delta=0 unless explicitly identified. At fixed winding, U(delta)=U(0)-delta*j+N*delta^2/2 exactly. Equal masses are used.",
            "Scope: the archived values are best found in a finite deterministic search, not mathematically certified global minima. Fixed-j and fixed-density size studies answer different questions. These figures prepare equilibrium branches and stable configurations; they do not establish the order of the commensurate-incommensurate transition or measure an incommensurate phason."
        ]
        guide = ["# Stage 02: physics, numerical and algorithmic figure guide", "", *sum(([p, ""] for p in intro), [])]
        for entry in self.entries:
            guide.extend([f"## {entry['stem']}.png — {entry['title']}", "", f"![{entry['title']}](figures/{entry['stem']}.png)", ""])
            for paragraph in entry["paragraphs"]:
                guide.extend([paragraph, ""])
            guide.extend(["Source files: " + entry["source"], ""])
        (self.output / "STAGE02_FIGURE_GUIDE.md").write_text("\n".join(guide))
        report = ["# Stage 02 equilibrium campaign report", "", *sum(([p, ""] for p in intro), []),
                  "## Reading the results", "", "Use the [illustrated PDF](STAGE02_REPORT.pdf), the [complete figure guide](STAGE02_FIGURE_GUIDE.md), or the [local gallery](index.html). The underlying records are in [attempts.csv](tables/attempts.csv), [best_found.csv](tables/best_found.csv), [checks.csv](tables/checks.csv), [convergence.csv](tables/convergence.csv), and [distinct_minima.csv](tables/distinct_minima.csv).", "",
                  "## Figure inventory", ""]
        for entry in self.entries:
            report.append(f"- [{entry['stem']}.png](figures/{entry['stem']}.png): {entry['title']}.")
        report.extend(["", "## Scientific limits", "", "A small residual force establishes stationarity, while signed curvature probes local stability. Neither alone establishes the ground state. Soft candidates remain unresolved until equilibrium and eigenanalysis precision support a sign. Search spread is not a statistical confidence interval. Finite-cell excess energies require a numerical floor and size checks before any interpretation as defect attraction or repulsion. Formal branch selection and transition-order inference remain a later stage.", ""])
        failures = [r for r in self.checks if not truth(r.get("passed"))]
        if failures:
            report.extend(["## Checks requiring attention", ""])
            report.extend(f"- {r.get('check')}: metric {r.get('metric')}, limit {r.get('limit')}." for r in failures)
        (self.output / "REPORT.md").write_text("\n".join(report).replace("(tables/", "(" + os.path.relpath(self.root,self.output) + "/tables/"))
        cards = []
        for entry in self.entries:
            stem, title = entry["stem"], entry["title"]
            paragraphs = "".join(f"<p>{html.escape(p)}</p>" for p in entry["paragraphs"])
            cards.append(f'<article><h2>{html.escape(stem)}.png — {html.escape(title)}</h2><a href="figures/{stem}.png"><img src="figures/{stem}.png" alt="{html.escape(title)}"></a><p><a href="figures/{stem}.pdf">Vector PDF</a> · <a href="figures/{stem}.svg">SVG</a></p><details><summary>Physics, numerical methods, algorithms and limits</summary>{paragraphs}<p>Data: {html.escape(entry["source"])}</p></details></article>')
        page = '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Stage 02 equilibrium library</title><style>body{font:17px/1.65 system-ui,sans-serif;background:#faf9f5;color:#202a31;max-width:1100px;margin:2rem auto;padding:0 1rem}h1,h2{line-height:1.25}article{background:white;border:1px solid #d9dfdf;border-radius:8px;padding:1.3rem;margin:2rem 0}img{width:100%;height:auto}a{color:#17687b}summary{cursor:pointer;font-weight:600}p{max-width:90ch}small{color:#5c666c}</style><h1>Stage 02 equilibrium library</h1><p><a href="STAGE02_REPORT.pdf">Illustrated report PDF</a> · <a href="REPORT.md">Report</a> · <a href="STAGE02_FIGURE_GUIDE.md">Detailed figure guide</a></p>'
        page += "".join(f"<p>{html.escape(p)}</p>" for p in intro)
        page += "".join(cards) + "</html>"
        (self.output / "index.html").write_text(page)
        manifest=[]
        for entry in self.entries:
            files={}
            for pattern in entry["source"].split(";"):
                for path in sorted(self.root.glob(pattern.strip())):
                    if path.is_file():
                        files[str(path.relative_to(self.root))]=hashlib.sha256(path.read_bytes()).hexdigest()
            for pattern in entry["source"].split(";"):
                pattern=pattern.strip()
                if pattern.startswith("attempts/*/"):
                    filename=pattern.split("/")[-1]
                    for row in self.attempts:
                        path=self.attempt_directory(row)/filename
                        if path.is_file():
                            files[str(path.relative_to(self.root))]=hashlib.sha256(path.read_bytes()).hexdigest()
            manifest.append({"figure":entry["stem"],"source_specification":entry["source"],
                             "source_files_sha256":files,"explanation":entry["paragraphs"]})
        (self.output/"figure_manifest.json").write_text(json.dumps({"schema_version":1,"run_id":self.root.name,
            "data_root_relative":os.path.relpath(self.root,self.output),
            "plot_source_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),"figures":manifest},indent=2))
        if self.output != self.root:
            snapshot=self.output/"plot_stage02_source.py"
            snapshot.write_bytes(Path(__file__).read_bytes())
            provenance={"schema_version":1,"run_id":self.root.name,
                        "parent_provenance_sha256":hashlib.sha256((self.root/"provenance.json").read_bytes()).hexdigest(),
                        "data_root_relative":os.path.relpath(self.root,self.output),
                        "artifacts_sha256":{str(p.relative_to(self.output)):hashlib.sha256(p.read_bytes()).hexdigest()
                            for p in sorted(self.output.rglob("*")) if p.is_file() and p.name!="provenance.json"}}
            (self.output/"provenance.json").write_text(json.dumps(provenance,indent=2)+"\n")
        return intro

    def run(self):
        with PdfPages(self.output / "STAGE02_REPORT.pdf") as pdf:
            self.pdf = pdf
            self.text_pages("Stage 02: equilibrium branch library", [
                "Illustrated numerical and scientific report. Each numerical figure is followed by its physical interpretation, algorithm, data sources and scientific limitations.",
                f"Saved campaign: {self.root.name}. {len(self.attempts)} attempts, {len(self.best)} best-found sector rows, {len(self.checks)} checks.",
                "The model has one longitudinal displacement per particle, identical masses, harmonic nearest-neighbor springs and a sinusoidal substrate. Twisted boundaries prescribe net winding. The equilibrium search varies all particle coordinates freely.",
                "The figures report finite searches and best-found energies. They retain unresolved soft curvature and missing convergence comparisons. They do not identify transition order or an incommensurate phason."
            ])
            self.exact_controls()
            self.competition()
            self.relaxation()
            self.stability()
            self.atlas()
            self.search_precision()
            self.fixed_j()
            self.fixed_density()
            self.defect_cost()
            self.coverage()
            self.curvature_refinement()
            info = self.pdf.infodict()
            info["Title"] = "Stage 02 equilibrium library: numerical and visual validation"
            info["Subject"] = "Saved numerical data, physical interpretation, algorithms and explicit scientific limits"
        self.documents()
        print(json.dumps({"figures": len(self.entries), "attempts": len(self.attempts), "sectors": len(self.best), "report": str(self.output / "STAGE02_REPORT.pdf")}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--output-directory",type=Path,help="New analysis directory; original data remain untouched")
    args = parser.parse_args()
    if not args.run_directory.is_dir():
        parser.error("run_directory does not exist")
    Campaign(args.run_directory,args.output_directory).run()


if __name__ == "__main__":
    main()
