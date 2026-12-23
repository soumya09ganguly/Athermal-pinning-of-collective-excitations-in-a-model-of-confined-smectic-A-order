#!/usr/bin/env python3
"""Render measured Hessian timings and accuracy; no simulation or solver calls."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import html
import json
import math
from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

plt.rcParams.update({"pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 10,
                     "axes.spines.top": False, "axes.spines.right": False})
COLORS = {"dense_cpu": "#355f91", "sparse_cpu": "#1c8b68", "gpu_all": "#ba5a3b", "gpu_selected": "#8a56a2"}
FROZEN_KINDS = {"frozen_stage02", "frozen_repeated_stage02"}
LABELS = {"dense_cpu": "Dense CPU", "sparse_cpu": "CPU selected banded baseline", "gpu_all": "GPU full spectrum", "gpu_selected": "GPU selected spectrum"}


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def save_figure(fig, directory, stem, caption, guide):
    fig.text(.5, .012, "Measured FP64 benchmark; frozen equilibria and exact controls. No new physics trajectories.",
             ha="center", fontsize=8, color="#555555")
    fig.tight_layout(rect=(0, .035, 1, .97))
    for suffix in ("png", "pdf", "svg"):
        fig.savefig(directory / f"{stem}.{suffix}", dpi=170, metadata={"Title": caption.split(".")[0]} if suffix == "pdf" else None)
    guide.append({"stem": stem, "caption": caption})
    plt.close(fig)


def _text_page(pdf, title, paragraphs, footer=""):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(.085, .95, title, fontsize=17, weight="bold", va="top")
    y = .895
    for paragraph in paragraphs:
        for line in textwrap.wrap(paragraph, width=91, replace_whitespace=False):
            fig.text(.085, y, line, fontsize=10.4, va="top")
            y -= .021
        y -= .018
        if y < .08:
            raise ValueError(f"Report text page overflows: {title}")
    if footer:
        fig.text(.085, .045, footer, fontsize=8, color="#555555")
    pdf.savefig(fig)
    plt.close(fig)


def _figure_page(pdf, png, title, caption):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(.07, .95, title, fontsize=15, weight="bold", va="top")
    ax = fig.add_axes([.045, .31, .91, .59])
    ax.imshow(plt.imread(png))
    ax.axis("off")
    y = .29
    for line in textwrap.wrap(caption, width=95):
        fig.text(.075, y, line, fontsize=10, va="top")
        y -= .019
    pdf.savefig(fig)
    plt.close(fig)


def _aggregate(rows, key, n):
    values = [r[key] for r in rows if r["N"] == n]
    return float(np.exp(np.mean(np.log(values)))) if values else None


def build_report(out):
    out = Path(out)
    data = read_json(out / "results.json")
    config = read_json(out / "config_resolved.json")
    checks = read_json(out / "validation_summary.json")
    policy = read_json(out / "backend_recommendation.json")
    environment = read_json(out / "environment.json")
    cases = read_json(out / "cases.json")
    records, summary = data["records"], data["summary"]
    figure_dir = out / "figures"
    figure_dir.mkdir(exist_ok=True)
    guide = []
    backends = config["backends"]
    controls = [r for r in summary if r["family"] == "commensurate" and r["N"] >= 128]
    sizes = sorted(set(r["N"] for r in controls))

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    for backend in backends:
        selected = sorted([r for r in controls if r["backend"] == backend], key=lambda r: r["N"])
        if selected:
            x = np.array([r["N"] for r in selected])
            y = np.array([r["median_task_total_s"] for r in selected])
            lo = np.array([r["min_task_total_s"] for r in selected])
            hi = np.array([r["max_task_total_s"] for r in selected])
            axes[0].plot(x, y, "o-", label=LABELS[backend], color=COLORS[backend])
            axes[0].fill_between(x, lo, hi, color=COLORS[backend], alpha=.12)
        frozen = [r for r in summary if r["kind"] in FROZEN_KINDS and r["backend"] == backend]
        if frozen:
            axes[1].plot([r["N"] for r in frozen], [r["median_task_total_s"] for r in frozen], "o", color=COLORS[backend], label=LABELS[backend], alpha=.8)
    for ax in axes:
        ax.set(xscale="log", yscale="log", xlabel="Particle count N", ylabel="Warm elapsed time per stability task [s]")
        ax.grid(alpha=.22, which="both")
    axes[0].set_title("Exact commensurate controls")
    axes[1].set_title("Frozen states and exact twisted repetitions")
    axes[0].legend(fontsize=8)
    save_figure(fig, figure_dir, "01_warm_task_time",
                "Warm task elapsed time. The left panel uses the same physical commensurate matrix family across increasing N; the right uses existing Stage 2 equilibria, a saddle, and explicitly labeled exact twisted repetitions. The repeated N=2048 inputs retain the smaller cell's configuration and winding shifts; they are not independently relaxed larger cells. Lines join medians of timed calls, and shaded intervals span the observed minimum and maximum. Each task includes force reconstruction, matrix assembly, eigensolution, backend checks, and independent residual, orthogonality, and cluster checks; file access and plotting are excluded. Both CPU and GPU paths return signed double-precision eigenpairs. Scatter at a given N reflects different frozen matrices, not a physical finite-size effect. These are timing measurements, not equilibrium transition data.", guide)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    for backend in backends:
        selected = sorted([r for r in policy["per_size"] if r["backend"] == backend and r["N"] >= 128], key=lambda r: r["N"])
        if selected:
            axes[0].plot([r["N"] for r in selected], [r["geometric_mean_speedup_vs_dense"] for r in selected], "o-", color=COLORS[backend], label=LABELS[backend])
    axes[0].axhline(1, color="black", lw=.8)
    axes[0].set(xscale="log", yscale="log", xlabel="Particle count N", ylabel="Speedup over dense CPU", title="Equal-weight geometric mean across cases at each N")
    axes[0].grid(alpha=.2, which="both")
    axes[0].legend(fontsize=8)
    names, speedups, cols = [], [], []
    for candidate in policy["candidates"]:
        if candidate["geometric_mean_speedup_vs_dense"] is not None:
            names.append(LABELS[candidate["backend"]] + (" *" if not candidate["eligible"] else ""))
            speedups.append(candidate["geometric_mean_speedup_vs_dense"])
            cols.append(COLORS[candidate["backend"]])
    axes[1].barh(names, speedups, color=cols)
    axes[1].axvline(1, color="black", lw=.8)
    axes[1].set(xscale="log", xlabel="Geometric mean speedup over dense CPU", title="Single aggregate policy, including small controls")
    save_figure(fig, figure_dir, "02_speedup_and_selection",
                "Measured speedup and backend selection. A value above one means the backend completes the full measured task faster than the existing dense CPU reference. The left panel combines matrices of each N using equal case weights; the right combines all benchmark cases, including N=2. A star marks an ineligible backend with incomplete or failed validation. The recommendation uses a validated aggregate backend and requires all calls to pass the declared checks plus at least a 15 percent aggregate improvement. It does not choose a different winner after seeing each individual matrix and does not extrapolate to unmeasured sizes. Neither GPU model name nor peak arithmetic throughput enters this decision.", guide)

    target_n = max(sizes, default=128)
    fig, ax = plt.subplots(figsize=(10.5, 5))
    component_keys = [("median_assembly_s", "Assembly", "#688eb0"),
                      ("median_transfer_s", "GPU transfers", "#d99c5c"),
                      ("median_solve_s", "Eigensolver", "#8066a2"),
                      ("median_backend_validation_s", "Backend checks", "#6f9b7e"),
                      ("median_independent_validation_s", "Independent checks", "#cf7f85")]
    visible = [r for r in controls if r["N"] == target_n]
    y = np.arange(len(visible))
    left = np.zeros(len(visible))
    for key, label, color in component_keys:
        values = np.array([r[key] for r in visible])
        ax.barh(y, values, left=left, label=label, color=color)
        left += values
    totals = np.array([r["median_task_total_s"] for r in visible])
    ax.plot(totals, y, "k|", markersize=20, label="Measured task total")
    ax.set(yticks=y, yticklabels=[LABELS[r["backend"]] for r in visible], xlabel="Elapsed time [s]", title=f"Timing components for commensurate N={target_n}")
    ax.legend(fontsize=8, loc="best")
    ax.grid(axis="x", alpha=.2)
    save_figure(fig, figure_dir, "03_timing_components",
                "Timing components at the largest control size. Each stacked segment is the median of a recorded backend or independent-validation stage. A black tick shows the separately measured median full task time. Medians of components need not sum exactly to the median total; unsegmented time includes wrapper bookkeeping and force reconstruction. CUDA stages synchronize before timing completes, so asynchronous launch overhead is not mistaken for a completed solve. Warm timing excludes initial context or library loading, which is reported separately. These bars identify whether eigensolution, transfers, or verification limits practical acceleration.", guide)

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5))
    specs = [("max_eigenvalue_error", "Absolute eigenvalue error vs dense CPU", config["thresholds"]["eigenvalue_absolute"]),
             ("max_scaled_residual", "Residual / max(1, operator scale)", config["thresholds"]["scaled_residual"]),
             ("max_orthogonality_error", "Maximum orthogonality error", config["thresholds"]["orthogonality"])]
    for ax, (key, label, threshold) in zip(axes, specs):
        for backend in backends:
            selected = [r for r in summary if r["backend"] == backend]
            ax.scatter([r["N"] for r in selected], [max(r[key], 1e-18) for r in selected], color=COLORS[backend], label=LABELS[backend], s=24, alpha=.72)
        ax.axhline(threshold, ls="--", lw=1, color="black", label="Acceptance limit")
        ax.set(xscale="log", yscale="log", xlabel="Particle count N", ylabel=label)
        ax.grid(alpha=.2, which="both")
    axes[0].legend(fontsize=7)
    save_figure(fig, figure_dir, "04_accuracy_and_residuals",
                "Independent numerical validation. Each point is the worst result among timed repetitions of one matrix/backend. Eigenvalue error compares algebraically ordered low eigenvalues to the dense CPU reference, including completion of a degenerate cluster crossing the eight-mode output boundary. The residual is computed independently by applying the physical cyclic spring operator in real space, without multiplying by the backend's assembled matrix. Orthogonality measures the largest entry of V-transpose-V minus the identity. Dashed lines are predeclared engineering acceptance thresholds, not rigorous error bounds; exact periodic analytic spectra provide an additional reference. Zeros are plotted at 1e-18 for logarithmic display.", guide)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    for backend in backends:
        selected = [r for r in summary if r["backend"] == backend]
        axes[0].scatter([r["N"] for r in selected], [max(r["max_projector_distance"], 1e-18) for r in selected], label=LABELS[backend], color=COLORS[backend], alpha=.75)
    axes[0].axhline(config["thresholds"]["projector_distance"], ls="--", color="black", lw=1)
    axes[0].set(xscale="log", yscale="log", xlabel="Particle count N", ylabel="Maximum cluster projector distance", title="Degenerate modes compared as subspaces")
    axes[0].legend(fontsize=7)
    frozen_ids = [c["id"] for c in cases if c["kind"] in FROZEN_KINDS]
    offsets = np.linspace(-.23, .23, len(backends))
    for offset, backend in zip(offsets, backends):
        selected = {r["case_id"]: r for r in summary if r["backend"] == backend}
        axes[1].scatter([i + offset for i, identifier in enumerate(frozen_ids) if identifier in selected],
                        [selected[identifier]["lambda_min"] for identifier in frozen_ids if identifier in selected],
                        color=COLORS[backend], label=LABELS[backend], s=25)
    axes[1].axhspan(-1e-9, 1e-9, color="#aaaaaa", alpha=.2, label="Baseline soft-screen interval")
    axes[1].axhline(0, color="black", lw=.8)
    axes[1].set(yscale="symlog", ylabel="Lowest signed eigenvalue", title="Existing minima, unresolved soft states, and saddle")
    axes[1].set_yscale("symlog", linthresh=1e-9)
    axes[1].set_xticks(range(len(frozen_ids)), [s.replace("frozen_", "").replace("repeated_", "repeat:") for s in frozen_ids], rotation=40, ha="right", fontsize=7.5)
    save_figure(fig, figure_dir, "05_subspaces_and_signed_stability",
                "Subspace agreement and signed stability. Real periodic modes often form degenerate pairs, so their individual eigenvectors may rotate between solvers even when the physics agrees. The left panel compares projectors onto complete low-eigenvalue clusters using small overlap matrices; additional guard eigenpairs avoid cutting the periodic pair at output mode eight. The right panel retains the sign of the lowest eigenvalue for frozen Stage 2 configurations and their explicitly labeled computational repetitions. Repetition increases the matrix size without introducing independently relaxed physics or evidence of longer correlations. The negative saddle is intentionally included. Values inside the soft screen remain unresolved; agreement among backends cannot establish a zero phason gap, and positive curvature is not a proof of a global energy minimum. The actual classification threshold also includes residual and size-dependent roundoff terms.", guide)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    cold = {r["backend"]: r for r in records if r["phase"] == "cold"}
    names = [b for b in backends if b in cold]
    first = [cold[b]["task_total_s"] for b in names]
    warm = []
    for backend in names:
        identifier = cold[backend]["case_id"]
        row = next((r for r in summary if r["backend"] == backend and r["case_id"] == identifier), None)
        warm.append(row["median_task_total_s"] if row else np.nan)
    y = np.arange(len(names))
    axes[0].barh(y-.16, first, height=.3, label="First call", color="#8760a4")
    axes[0].barh(y+.16, warm, height=.3, label="Warm median, same matrix", color="#5b9a7c")
    axes[0].set(xscale="log", yticks=y, yticklabels=[LABELS[b] for b in names], xlabel="Elapsed time [s]", title="First use includes context/library setup")
    axes[0].legend(fontsize=8)
    ns = np.array([128, 256, 512, 1024, 2048, 4096])
    axes[1].loglog(ns, 8 * ns**2 / 2**20, "o-", label="One dense FP64 matrix")
    axes[1].loglog(ns, 3 * 8 * ns / 2**20, "s-", label="Three-row banded FP64 storage")
    axes[1].loglog(ns, 12 * 8 * ns / 2**20, "^-", label="Twelve FP64 eigenvectors")
    axes[1].set(xlabel="Particle count N", ylabel="Array storage [MiB]", title="Storage formulae; solver workspace is additional")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=.2, which="both")
    save_figure(fig, figure_dir, "06_initialization_and_storage",
                "Initialization and storage. The left panel contrasts each backend's first measured call with warm calls on the same N=2 control; GPU context and library setup can dominate the first call and should not recur for every production matrix. Both GPU algorithms share one persistent CUDA session, so only whichever runs first includes context/library initialization; the second backend's first call includes its own first-use allocation but reuses the session. CPU scientific-module import time is recorded separately. The right panel shows exact storage formulae for the named arrays, including an illustrative N=4096 point even if that size was not timed. It is not a GPU memory measurement and excludes CUDA/library workspace, output copies, allocator overhead, and retained arrays. The cyclic Hessian can be permuted to bandwidth two, enabling three-row band storage without changing its spectrum.", guide)

    # A direct index permutation illustration; no new eigensolve is performed.
    representative = next((c for c in cases if c["kind"] in FROZEN_KINDS), cases[0])
    input_path = out / representative["input_path"]
    if input_path.suffix == ".csv":
        matrix_u = np.genfromtxt(input_path, delimiter=",", names=True)["u"]
    else:
        with np.load(input_path) as stored:
            matrix_u = stored["u"].copy()
    n = representative["N"]
    phase = matrix_u - np.rint(matrix_u)
    original = np.diag(2 + 4 * np.pi**2 * representative["g"] * np.cos(2 * np.pi * phase))
    for site in range(n):
        neighbor = (site + 1) % n
        original[site, neighbor] -= 1
        original[neighbor, site] -= 1
    order = [0]
    low, high = 1, n - 1
    while low <= high:
        order.append(low)
        low += 1
        if low <= high:
            order.append(high)
            high -= 1
    permuted = original[np.ix_(order, order)]
    rows, columns = np.nonzero(permuted)
    bandwidth = int(np.max(np.abs(rows - columns)))
    if bandwidth > 2:
        raise RuntimeError("Illustrated cycle permutation did not achieve bandwidth two")
    fig, axes = plt.subplots(1, 2, figsize=(11, 5.1))
    limit = max(2., float(np.max(np.abs(original))))
    for ax, array, title, label in [(axes[0], original, f"Original physical-particle order; N={n}", "Physical particle index n"),
                                    (axes[1], permuted, "Storage order 0, 1, N-1, 2, N-2, ...", "Permuted storage index")]:
        image = ax.imshow(array, cmap="RdBu", vmin=-limit, vmax=limit, interpolation="nearest", origin="lower")
        ax.set(title=title, xlabel=label, ylabel=label)
        fig.colorbar(image, ax=ax, label="Signed Hessian entry", shrink=.82, fraction=.045, pad=.04)
    caption = (f"Exact cyclic-to-banded permutation illustrated using {representative['id']}. "
               "The corner entries in the left matrix are the physical periodic springs. Reordering particle indices as 0,1,N-1,2,N-2,... moves those same couplings into a band of half-width two, shown at right. This is a computational relabeling: no particles, forces, bonds, or boundary conditions are changed. The matrices are related by an orthogonal permutation, so their spectra agree exactly in mathematics; numerical agreement is independently tested in the benchmark accuracy panels. Only the three lower-band rows need be supplied as the input matrix. DSBEVX/DSBTRD can still allocate a full O(N^2) reduction transform Q and perform cubic Givens-update work while forming it; this picture claims neither O(N) total workspace nor a subcubic eigensolver. The figure is assembled from saved coordinates without performing another eigensolution.")
    save_figure(fig, figure_dir, "07_cycle_to_banded_algorithm", caption, guide)

    total_checks = checks["checks"]
    passed_text = "PASS" if checks["all_pass"] else "FAIL / incomplete"
    candidates = policy["candidates"]
    candidate_text = "; ".join(f"{LABELS[c['backend']]}: {c['geometric_mean_speedup_vs_dense']:.3g}x" + (" (eligible)" if c["eligible"] else " (ineligible)")
                               for c in candidates if c["geometric_mean_speedup_vs_dense"] is not None)
    recommended = policy["recommended_backend"]
    worst = {key: max((r[key] for r in summary), default=float("nan")) for key in
             ("max_scaled_residual", "max_orthogonality_error", "max_eigenvalue_error", "max_projector_distance", "max_analytic_eigenvalue_error")}
    cold_text = "; ".join(f"{LABELS[b]} {cold[b]['task_total_s']:.4g} s" for b in names)
    methods = [
        "This campaign benchmarks the Hessian calculation only. Frozen Stage 2 coordinates are copied and SHA-256 checked; no relaxation, dynamics, or new transition inference is performed. Two N=2048 heterogeneous inputs are exact twisted repetitions of smaller frozen cells, not new independently relaxed equilibria or critical-correlation evidence. Analytic free and commensurate controls span the configured N values; an unstable analytic state and the actual saved site-centered saddle verify signed ordering.",
        "The physical Hessian is the periodic spring Laplacian plus 4*pi^2*g*cos(2*pi*u) on the diagonal. Each spring is accumulated physically, including the two springs between the same two particles at N=2. Perturbations remain periodic in every winding sector. Mismatch does not enter the fixed-sector Hessian.",
        "The dense CPU reference computes the full symmetric eigensystem. The selected CPU backend permutes the cycle into bandwidth two, stores three input diagonals, and solves for the lowest algebraic eigenpairs. This direct DSBEVX/DSBTRD baseline can still form full Q with O(N^2) workspace and cubic Givens-update work; selected output does not establish subcubic complexity. CUDA paths use NVIDIA cuSOLVER double-precision symmetric eigensolvers, supported by cuBLAS; full and index-selected variants are benchmarked separately. Actual methods and API/library versions are recorded per result.",
        "Eight eigenpairs are the downstream scientific output. This campaign requests four additional guards and compares complete near-degenerate eigenspaces. It deliberately avoids matching raw eigenvector columns, since the basis within a degenerate subspace is arbitrary. No positivity clipping, square-rooting, or absolute-value sorting is allowed."
    ]
    timing = [
        f"Host numerical-library threads are fixed to one before imports. Every backend is run serially in this benchmark, using the same resident displacement arrays. Each case has {config['warmup_repetitions']} warmup call(s) and {config['timed_repetitions']} timed repetitions; the first call per backend is also saved separately. Scientific-module import measured {data['backend_module_import_s']:.4g} s.",
        "Task elapsed time includes an independent force reconstruction, backend assembly and eigensolution, backend diagnostics, and independent residual/orthogonality/subspace verification. Input reading, saved NPZ writing, and report rendering are excluded. CUDA stage timers synchronize completed work; reusable contexts keep initialization outside repeated warm tasks. Stage medians and total medians need not add exactly.",
        "The independent operator check applies the two nearest-neighbor differences directly in real space, rather than trusting the backend matrix. Eigenvalues are compared to dense CPU results and to the exact periodic dispersion for analytic controls. The original stability labels are cross-checked using a conservative numerical screen; a soft label does not imply an exactly zero eigenvalue.",
        "Warm speedup is dense task median divided by candidate task median. Aggregate speedup is the equal-case geometric mean, including small controls. Eligible candidates must complete and validate all requested cases and repetitions. A global recommendation is selected only if aggregate improvement exceeds 15 percent. Size groups with at least three cases and one frozen or exactly repeated heterogeneous state can select a measured group winner using the same threshold; other sizes retain the global recommendation. The opt-in auto selector reads this policy, and sizes outside the measured range or larger mode counts use dense fallback; intermediate sizes use the nearest measured size policy. Selection does not exploit an analytic free-chain shortcut or choose after inspecting each matrix."
    ]
    limitations = [
        "The measured recommendation applies to this machine, these matrix sizes, these libraries, and the declared eight-mode workload. It does not establish performance for larger matrices, a full dispersion calculation, many simultaneous CPU workers, or concurrent GPU queues. Those workloads require separate measurements. Independent relaxation parallelism is complementary and is not timed here.",
        "GPU arithmetic and CPU arithmetic can agree well without certifying the sign of an eigenvalue smaller than the numerical screen. Residuals are engineering diagnostics, not interval-arithmetic bounds. No benchmark result proves global minimality, an incommensurate phason, or transition order. Existing soft Stage 2 states retain their interpretation.",
        "The CPU selected banded direct baseline gains accuracy robustness by obtaining the lowest algebraic spectrum, including multiplicities, without single-vector iterative-Lanczos omissions. The bandwidth-two ordering is an exact index permutation of the original ring. The selected LAPACK DSBEVX/DSBTRD solver can still allocate an O(N^2) reduction transform Q and perform cubic Givens-update work while forming it. O(N) input-band storage is neither O(N) total workspace nor a claim of subcubic solution time. Dense and GPU storage figures also exclude workspace unless explicitly recorded in backend metadata.",
        "All attempts, failed calls, warmups, timings, settings, package versions, and source hashes are retained. Representative low eigenvectors and guards are stored per matrix/backend. Output directories must be new; earlier numerical campaigns and the Oct 17 snapshot are not overwritten. The hashes in this run verify its source snapshots, input files, tables, and reports."
    ]
    outcome = [
        f"Validation status: {passed_text}. The campaign saved {len(records)} backend calls and {total_checks} individual checks across {len(cases)} matrices, including {sum(c['kind'] == 'frozen_repeated_stage02' for c in cases)} computational repetitions. Worst measured scaled residual: {worst['max_scaled_residual']:.3e}; orthogonality error: {worst['max_orthogonality_error']:.3e}; eigenvalue disagreement: {worst['max_eigenvalue_error']:.3e}; complete-cluster projector distance: {worst['max_projector_distance']:.3e}.",
        f"Aggregate warm speedups: {candidate_text}. The configured policy recommends {LABELS.get(recommended, recommended)} on the demonstrated workload. This runner records a policy for the opt-in auto selector; it does not silently rewrite the existing production configuration.",
        f"First-use full-task times: {cold_text}. The two GPU algorithms share one CUDA session; only the first includes context/library initialization. These costs must not be confused with repeated steady-state cost. CUDA library versions, memory metadata, and per-call stage timings are available in environment.json and records.jsonl.",
        "The practical decision should use both accuracy and elapsed time. A new backend is useful only if the same signed low modes are recovered, the saddle remains unstable, soft modes remain honestly unresolved, and the whole stability task becomes faster. The benchmark figures make those requirements separately visible."
    ]
    with PdfPages(out / "HESSIAN_BENCHMARK_REPORT.pdf") as pdf:
        _text_page(pdf, "Stage 3 Hessian backend assessment", outcome, datetime.now(timezone.utc).strftime("Generated %Y-%m-%d %H:%M UTC"))
        _text_page(pdf, "Physics and algorithms", methods)
        _text_page(pdf, "Timing and verification protocol", timing)
        for entry in guide:
            _figure_page(pdf, figure_dir / (entry["stem"] + ".png"), entry["stem"].replace("_", " ").capitalize(), entry["caption"])
        _text_page(pdf, "Scope, numerical limits, and reproducibility", limitations)

    lines = ["# Stage 3 Hessian backend benchmark", "", f"Validation: **{passed_text}**. Recommended measured backend: **{recommended}**.", "",
             "[Printable report](HESSIAN_BENCHMARK_REPORT.pdf) · [Offline gallery](index.html) · [Timing table](timings.csv) · [Validation checks](checks.csv)", ""]
    for title, paras in [("Measured outcome", outcome), ("Physics and algorithms", methods), ("Timing and validation", timing), ("Scope and limitations", limitations)]:
        lines += ["## " + title, ""]
        for para in paras:
            lines += [para, ""]
    lines += ["## Numerical environment", "", "```json", json.dumps(environment, indent=2), "```", "", "## Figure-by-figure guide", ""]
    for entry in guide:
        lines += ["### " + entry["stem"], "", f"![{entry['stem']}](figures/{entry['stem']}.png)", "", entry["caption"], ""]
    lines += ["## Reproduction", "", "Run with the exact source snapshot, benchmark configuration, and original frozen input library. The output directory must not already exist.", "", "```bash", "python analysis/benchmark_hessian.py --source-project /path/to/FK_Chain --out /new/output/directory --report", "```", "", "`results.json` and `records.jsonl` retain calls; `eigenpairs/` retains representative vectors; `inputs/` retains copied coordinates; `source_snapshot/` retains the benchmark implementation. `SHA256SUMS.json` covers generated artifacts. Rebuilding reports changes their generated timestamps and therefore their hashes.", ""]
    (out / "REPORT.md").write_text("\n".join(lines), encoding="utf-8")
    guide_lines = ["# Hessian benchmark: figure explanations", ""]
    for entry in guide:
        guide_lines += ["## " + entry["stem"], "", entry["caption"], ""]
    (out / "FIGURE_GUIDE.md").write_text("\n".join(guide_lines), encoding="utf-8")
    (out / "figure_manifest.json").write_text(json.dumps(guide, indent=2) + "\n", encoding="utf-8")
    sections = []
    for entry in guide:
        stem = entry["stem"]
        sections.append(f'<section><h2>{html.escape(stem.replace("_", " "))}</h2><a href="figures/{stem}.png"><img src="figures/{stem}.png" alt="{html.escape(stem)}"></a><p>{html.escape(entry["caption"])}</p><p><a href="figures/{stem}.pdf">PDF</a> · <a href="figures/{stem}.svg">SVG</a></p></section>')
    document = f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Hessian backend benchmark</title><style>body{{font:16px/1.6 system-ui,sans-serif;max-width:1150px;margin:2rem auto;padding:0 1rem;color:#263244}}h1,h2{{line-height:1.25}}section{{margin:3rem 0}}img{{width:100%;height:auto;border:1px solid #ddd}}a{{color:#245e88}}.status{{padding:1rem;background:#eef5f3}}</style><h1>Stage 3 Hessian backend benchmark</h1><p class="status">Validation: <strong>{html.escape(passed_text)}</strong>. Measured recommendation: <strong>{html.escape(recommended)}</strong>. Frozen matrices, exact twisted repetitions, and analytic controls; no new transition simulations.</p><p><a href="HESSIAN_BENCHMARK_REPORT.pdf">Printable report</a> · <a href="REPORT.md">Methods and outcomes</a> · <a href="FIGURE_GUIDE.md">Figure guide</a> · <a href="timings.csv">Timings</a> · <a href="checks.csv">Checks</a> · <a href="backend_recommendation.json">Selection policy</a></p>{''.join(sections)}</html>'''
    (out / "index.html").write_text(document, encoding="utf-8")
    manifest = {str(p.relative_to(out)): sha256(p) for p in out.rglob("*") if p.is_file() and p.name != "SHA256SUMS.json"}
    (out / "SHA256SUMS.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return {"report": str(out / "HESSIAN_BENCHMARK_REPORT.pdf"), "figures": len(guide), "validation": passed_text}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    print(json.dumps(build_report(args.run), indent=2))


if __name__ == "__main__":
    main()
