#!/usr/bin/env python3
"""Build the offline and printable report for recorded FK-chain dynamics.

This module reads completed numerical records and rendered case figures; it
does not evolve or synthesize trajectories. ``build_report(out)`` is reusable
after rendering, so each report describes the movie metadata actually present.
"""
from __future__ import annotations

import argparse
import html
import json
from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

plt.rcParams.update({"pdf.fonttype":42, "svg.fonttype":"none"})


def _read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _cases(out):
    results = _read(out / "results.json")["cases"]
    if isinstance(results, dict):
        entries = [(name, record) for name, record in results.items()]
    else:
        specs = _read(out / "config.json")["cases"]
        if len(specs) != len(results):
            raise ValueError("Configuration/results case count differs")
        entries = [(spec["name"], record) for spec, record in zip(specs, results)]
    answer = []
    for name, record in entries:
        if (not isinstance(name, str) or Path(name).name != name or
                not name.replace("_", "").isalnum()):
            raise ValueError("Invalid case-directory name")
        directory = out / name
        summary = _read(directory / "summary.json")
        for key in ("n", "j", "g", "amplitude", "omega_mode"):
            if summary[key] != record[key]:
                raise ValueError(f"Summary/results disagree for {name}: {key}")
        summary = dict(summary, name=name)
        summary["movie"] = (_read(directory / "movie_metadata.json")
                            if (directory / "movie_metadata.json").is_file() else {})
        answer.append(summary)
    return answer


def _trajectory(directory):
    with np.load(directory / "trajectory.npz", allow_pickle=False) as archive:
        return {name: archive[name].copy()
                for name in ("time", "u", "equilibrium", "relative_energy_drift")}


def _positive(values):
    values = np.abs(np.asarray(values, dtype=float))
    return np.where(values > 0, values, np.nan)


def _validation(out, cases):
    fig, axes = plt.subplots(len(cases), 2, figsize=(12, 3.55*len(cases)),
                             squeeze=False, layout="constrained")
    fig.suptitle("Recorded dynamics: timestep, integrator and amplitude checks", fontsize=14)
    for row, case in enumerate(cases):
        directory, amplitude = out / case["name"], float(case["amplitude"])
        arrays = {method: _trajectory(directory / method)
                  for method in ("rk4", "rk4_fine", "verlet", "half_amplitude")}
        base, fine, verlet, half = (arrays[key] for key in arrays)
        time = base["time"]
        if not all(np.allclose(time, record["time"], rtol=0, atol=1e-12)
                   for record in arrays.values()):
            raise ValueError("Validation trajectories do not share saved times")
        rk_difference = np.max(np.abs(base["u"]-fine["u"]), axis=1) / amplitude
        vv_difference = np.max(np.abs(verlet["u"]-fine["u"]), axis=1) / amplitude
        half_amplitude = float(case["trajectories"]["half_amplitude"]["amplitude"])
        amplitude_difference = np.max(np.abs(
            (base["u"]-base["equilibrium"])/amplitude -
            (half["u"]-half["equilibrium"])/half_amplitude), axis=1)
        ax = axes[row, 0]
        base_dt = case["trajectories"]["rk4"]["dt"]
        fine_dt = case["trajectories"]["rk4_fine"]["dt"]
        ax.semilogy(time, _positive(rk_difference), lw=1.2, color="#17687b",
                    label=f"RK4 Δτ={base_dt:g} versus {fine_dt:g}")
        ax.semilogy(time, _positive(vv_difference), lw=1.0, color="#b26725",
                    label=f"Verlet {fine_dt:g} versus RK4 {fine_dt:g}")
        ax.semilogy(time, _positive(amplitude_difference), lw=1.0, ls="--", color="#7351a5",
                    label="Normalized A versus A/2 trajectories")
        ax.set(title=case["case_title"], xlabel="Reduced time τ",
                ylabel="Maximum displacement difference / A")
        ax.text(.02, .025, f"RK4 maximum = {np.max(rk_difference):.3e}\n"
                "Amplitude curve includes physical nonlinear response.",
                transform=ax.transAxes, fontsize=7.5, va="bottom",
                bbox={"facecolor":"white", "edgecolor":"none", "alpha":.85})
        ax.legend(loc="upper left", fontsize=7.5)
        ax.grid(alpha=.2, which="both")
        ax = axes[row, 1]
        for method, color, label in (("rk4", "#17687b", f"RK4 {base_dt:g}"),
                                     ("rk4_fine", "#1c9161", f"RK4 {fine_dt:g}"),
                                     ("verlet", "#b26725", f"Verlet {fine_dt:g}"),
                                     ("half_amplitude", "#7351a5", "RK4, A/2")):
            ax.semilogy(time, _positive(arrays[method]["relative_energy_drift"]),
                        color=color, lw=.95, label=label)
        ax.set(title="Energy error relative to the excitation energy",
                xlabel="Reduced time τ", ylabel="|Eexc(τ) − Eexc(0)| / Eexc(0)")
        ax.text(.02, .025, f"Eexc(0) = {case['trajectories']['rk4']['initial_excitation_energy']:.4e}\n"
                "Subtracted energy evaluated with long-double identities.",
                transform=ax.transAxes, fontsize=7.5, va="bottom",
                bbox={"facecolor":"white", "edgecolor":"none", "alpha":.85})
        ax.legend(loc="upper left", fontsize=7.5)
        ax.grid(alpha=.2, which="both")
    paths = {}
    for extension in ("png", "pdf", "svg"):
        path = out / f"validation.{extension}"
        fig.savefig(path, dpi=180, bbox_inches="tight")
        paths[extension] = str(path)
    plt.close(fig)
    return paths


def _format(value):
    return f"{float(value):.6g}"


def _caption(case):
    title = case["case_title"]
    return (f"{title}. Conservative FK dynamics with N={case['n']}, j={case['j']}, "
            f"M={case['n']+case['j']}, g={case['g']:g}, δ={case['delta']:g} and equal masses. "
            f"The initial displacement is u_n(0)=u_n*+A e_n, with A={case['amplitude']:g}, "
            "max|e_n|=1 and zero initial velocity. Top: refined equilibrium displacement "
            "and excited eigenmode. Middle: the recorded equilibrium-subtracted displacement "
            "η_n(τ)/A versus particle index n and reduced time τ=t√(K/m). Bottom: the "
            "normalized projection of the C trajectory onto e, compared with cos(Ωτ), where "
            f"Ω=√λ={case['omega_mode']:.10g} follows from the Hessian. The nonlinear "
            f"equations were integrated with RK4, Δτ={case['dt']:g}; no damping or drive was applied. "
            "Each heatmap value is derived from a saved dynamical state. The horizontal "
            "axis labels particles rather than a uniform physical-space sampling grid.")


def _movie_description(case):
    metadata = case["movie"]
    if not metadata:
        return "Movie metadata is absent; see available local animation files."
    factor = float(metadata["displacement_display_magnification"])
    return (f"The moving particle row uses X_display=X_equilibrium+{factor:g}η to reveal "
            f"the small motion (displacement ×{factor:g}). Equilibrium positions and substrate "
            "marks provide fixed references. The full-chain displacement profile and color "
            "map use η/A without this display magnification. The animation selects "
            f"{len(metadata['saved_frame_indices'])} actual saved records at "
            f"{metadata['fps']:g} frames/s, lasting {metadata['playback_seconds']:g} s; "
            f"it covers τ={metadata['covered_reduced_time'][0]:g} to "
            f"{metadata['covered_reduced_time'][1]:g}. Playback speed is a viewing choice.")


def _hessian_theory_sections(cases):
    """Explanatory theory shared by the PDF, Markdown report and offline viewer.

    Only saved equilibrium/mode summaries are read. This documentation revision
    performs no minimization, diagonalization, trajectory integration or fitting.
    """
    single = next((case for case in cases if case["j"] == 1), None)
    example = (
        f"In the saved single-soliton example, N={single['n']}, j={single['j']} and "
        f"g={single['g']:g}. The measured equilibrium Hessian gives "
        f"λ={single['lambda_mode']:.12g}, Ω={single['omega_mode']:.12g} and "
        f"period 2π/Ω={single['period_mode']:.12g} in reduced time. The mode is "
        "concentrated near the soliton core. The recorded weak-excitation trajectories "
        "verify this slow, pinned oscillation. At this g, the commensurate background's "
        f"minimum harmonic frequency is 2π√g={2*np.pi*np.sqrt(single['g']):.10g}. "
        "This minimum is distinct from the nonzero-wavevector standing-wave control "
        "plotted in this report. The array has several cores moving coherently; its "
        "similar low frequency does not establish a gapless bulk phason."
        if single else
        "The saved case summaries give the signed mode curvature, harmonic frequency "
        "and excitation normalization for each finite configuration. The trajectories "
        "test those predictions at finite amplitude; a finite low frequency is not a "
        "demonstration of a zero bulk phason gap."
    )
    return [
        ("Equilibrium force balance and the local energy landscape",
         "A relaxed configuration u* must satisfy ∂U/∂u_n=0, but force balance also "
         "holds at a saddle. Define the model's reduced-energy Hessian H_nm=∂²U/(∂u_n∂u_m), "
         "evaluated at u*. For a small displacement η, Taylor expansion gives "
         "U(u*+η)=U(u*)+½ηᵀHη+O(||η||³). The first-order term vanishes at exact "
         "equilibrium. Thus H measures the leading energy cost of disturbing the "
         "computed configuration; a small residual force alone does not establish stability."),
        ("Signed eigenvalues: stability, softness and metastability",
         "For H e_α=λ_α e_α and a Euclidean unit vector e_α, the leading energy "
         "change along η=A e_α is ΔU=½λ_α A². At a stationary configuration, a strictly "
         "positive lowest eigenvalue establishes a strict local minimum. A negative "
         "eigenvalue identifies a downhill direction and an unstable saddle. A zero "
         "eigenvalue has no quadratic restoring cost; symmetry or higher-order energy "
         "terms must be examined, so positive semidefiniteness is not sufficient to "
         "prove a minimum. A numerically unresolved value is not an exact zero. Local "
         "stability also does not establish the global ground state: a different "
         "stable configuration can have lower energy."),
        ("Spring and substrate contributions to soliton stability",
         "For this chain, (Hη)_n=2η_n−η_(n−1)−η_(n+1)+4π²g cos(2πu_n*)η_n. "
         "Equivalently, ηᵀHη=Σ(η_(n+1)−η_n)²+4π²gΣcos(2πu_n*)η_n². The spring "
         "term is nonnegative and penalizes relative particle motion. Near a substrate "
         "minimum its local curvature is positive; near a substrate maximum it is "
         "negative. Some particles in a soliton core can sample negative substrate "
         "curvature while the complete elastic structure remains stable. Stability "
         "therefore depends on collective displacement patterns, not on inspecting "
         "one particle in isolation. Perturbations obey ordinary periodic boundaries; "
         "the two-particle ring accumulates both springs into off-diagonal entry −2."),
        ("From an equilibrium curvature to a harmonic frequency",
         "In the reduced equal-mass units, the linearized equations are d²η/dτ²=−Hη. "
         "Consequently Ω_α²=λ_α and physical ω_α=√(K/m) Ω_α for positive curvature. "
         "An eigenvector shows which particles move together; its eigenvalue gives "
         "their restoring stiffness. Small positive curvature means a soft, slow "
         "motion. This prediction comes from the equilibrium energy landscape without "
         "a time-dependent simulation. The movies use max|e_n|=1 rather than Σe_n²=1: "
         "their harmonic excitation energy is ½λA²Σe_n², and their normalized mode "
         "projection is Ση_n e_n/(AΣe_n²). These conventions must not be interchanged."),
        ("Nonlinear soliton profiles and linear excitations about them",
         "A soliton is a finite-amplitude nonlinear configuration carrying winding. "
         "Its profile is obtained by relaxing the full nonlinear energy in the "
         "appropriate sector. A Hessian eigenvector instead describes an infinitesimal "
         "disturbance of an already formed profile. It can describe translating or "
         "deforming a core, relative motions of several cores, or extended lattice "
         "vibrations. A small-amplitude normal mode is not the creation of a new "
         "topological soliton. In a distorted chain, sorting eigenvalues also does "
         "not assign a wavevector; mode shapes and density projections are needed "
         "to identify a physical dispersion relation."),
        ("Soliton translation, continuum zero modes and discrete pinning",
         "Write a soliton profile as u_s(n;X), with center X. A small center shift "
         "gives η_n≈(∂u_s/∂X)ΔX, a coordinated displacement concentrated at the core. "
         "If a continuum model has a continuous family of equal-energy translations, "
         "differentiating its equilibrium equation gives H∂_X u_s=0. The discrete "
         "chain can lift this degeneracy and produce finite local pinning curvature. "
         "At an equilibrium profile on a smooth translation path, tangent t_n=∂_X u_n "
         "gives local curvature W_eff''=tᵀHt and the single-coordinate estimate "
         "Ω_X²≈W_eff''/Σt_n² (exact for an eigenmode tangent). A local "
         "curvature does not determine the full finite-translation barrier or "
         "depinning force; those require an energy path. An exactly zero quadratic "
         "curvature alone also does not exclude higher-order restoring terms."),
        ("Connection to the recorded soliton oscillations", example),
        ("Static response and the accuracy of a relaxed configuration",
         "For a sufficiently weak external force f near a stable configuration, "
         "linear static balance gives Hη=f. If H is positive and invertible, "
         "the response along a unit-normalized mode is η_α=f_α/λ_α. Soft modes "
         "therefore respond strongly; the eigenvector reveals whether the response "
         "is localized at a core or shared across an array. Exact zero modes require "
         "separate treatment rather than an ordinary inverse. In the same local "
         "linear regime, coordinate error from a residual force scales as "
         "|F_residual,α|/|λ_α|. A small force tolerance can therefore coexist with an "
         "uncertain soliton center. This is a local conditioning estimate, not a "
         "rigorous global error bound or a thermal fluctuation ensemble."),
        ("Fixed winding versus equilibrium soliton entry",
         "The perturbation η_(n+N)=η_n preserves j. Comparing sectors is a different "
         "variation. If C_(N,j) is the minimum at δ=0, the exact branch energy is "
         "E_(N,j)(δ)=C_(N,j)−δj+Nδ²/2. The δ-dependent terms have no coordinate "
         "dependence at fixed j, so that sector's equilibrium profile and Hessian "
         "are independent of δ. A different sector can become energetically favorable "
         "while the commensurate branch remains locally stable and harmonically "
         "gapped. The nonlinear soliton insertion cost can vanish without the "
         "commensurate phonon gap closing. Transition order must be established "
         "from equilibrium energy competition and size dependence, not from one "
         "sector's low frequency or a single fixed-j trajectory."),
        ("Collective modes, phasons and the numerical workflow",
         "With several solitons, translation-like motions can combine into coherent "
         "and relative core oscillations. Establishing a bulk phason requires mode "
         "character, density spectral weights, wavevector dependence, and controlled "
         "size/filling or irrational-approximant limits. A low localized frequency "
         "alone is insufficient. Numerically, relax candidates and check forces; "
         "use the lowest signed Hessian modes to reject resolved saddles and retain "
         "uncertainty for soft directions; compare energies of locally admissible "
         "candidates across winding sectors; then analyze the selected modes. Our "
         "L-BFGS search uses optimization information, whereas the Hessian discussed "
         "here is independently derived from the actual physical energy."),
        ("Scope of this theory addition",
         "Added 21 October 2026 to explain the recorded experiments. No trajectories, "
         "equilibria, fitted frequencies or acceptance checks were recalculated. "
         "The model derivations also appear in docs/THEORY.md. For a primary "
         "discussion of sliding and pinned incommensurate phases and their spectra, "
         "see O. Cépas and P. Quémerais, Aubry transition with small distortions, "
         "arXiv:2405.01878. That paper studies a modified FK substrate; its distinction "
         "between pinning and incommensurability is relevant, while its particular "
         "parameters are not adopted here.")
    ]


def _sections(cases, checks):
    n, g, amplitude = cases[0]["n"], cases[0]["g"], cases[0]["amplitude"]
    total, passed = checks["total"], checks["passed"]
    sections = [
        ("Purpose and scope",
         "This addendum supplies the requested time-versus-particle-index plots and movies "
         "for the Stage 2 equilibria, with a commensurate reference. These are trajectories "
         "of the conservative equations of motion. Time is physical reduced time, not a "
         "relaxation iteration or a synthetic sinusoidal animation. The construction directly "
         "connects the static equilibrium profiles to their small oscillations."),
        ("Physical model and units",
         "All particles have the same mass m; commensurability is controlled by their "
         "spacing relative to the substrate. With u_n=x_n/b−n, τ=t√(K/m), g=V0/(Kb²) and "
         "δ=a0/b−1, the dimensionless potential is U=Σ[½(u_(n+1)−u_n−δ)²+g(1−cos(2πu_n))]. "
         "The equation of motion is d²u_n/dτ²=u_(n+1)−2u_n+u_(n−1)−2πg sin(2πu_n). "
         "The boundary is u_(n+N)=u_n+j, while velocities and perturbations are periodic. "
         "M=N+j is the number of substrate periods around the ring; the filling is N/M. "
         "Length, energy, force and frequency units are b, Kb², Kb and √(K/m), respectively. "
         "There is no thermostat, damping, driving force or mass contrast."),
        ("Preparation of the initial state",
         f"The three demonstrations use N={n}, g={g:g}, δ=0 and amplitude A={amplitude:g}. "
         "The j=0 control has u_n*=0 and a cosine mode with wave-number index 4. Its exact "
         "harmonic eigenvalue is λ(Q)=4 sin²(Q/2)+4π²g, Q=2π×4/N. The j=1 and j=8 "
         "states originate from saved Stage 2 equilibria. Each is refined with the existing "
         "analytic-gradient L-BFGS solver to maximum force below 10⁻¹² before dynamics. "
         "The dense real symmetric Hessian has diagonal 2+4π²g cos(2πu_n*) and cyclic "
         "nearest-neighbor entries −1. Its lowest positive eigenvector is selected for "
         "the soliton demonstrations, with its sign chosen consistently and max|e_n|=1. "
         "Every case starts with u_n(0)=u_n*+A e_n and v_n(0)=0. No particle is held fixed "
         "and no center-of-mass displacement is removed."),
        ("Integration, sampling and independent checks",
         "The standalone C dynamics driver reuses the established full-chain force and "
         "integration routines. Each case has four independent runs: RK4 at Δτ=0.04, "
         "RK4 at 0.02, RK4 at 0.04 with A/2, and velocity Verlet at 0.02. Each covers at "
         "least three Hessian-predicted periods. Integer step counts ensure identical "
         "saved times across comparisons. Sampling is Δτ_saved=0.2 for the control and "
         "1 for the soliton cases. Each step is checked for finite displacement, velocity "
         "and force. Independent Python calculations check potential energy and maximum "
         "force at 13 saved frames per case. All binary states are also packed into a "
         "portable NPZ archive and checked for exact equality with the raw binary data. "
         f"The recorded numerical acceptance checks passed {passed}/{total}; thresholds "
         "are screening criteria for this demonstration, not confidence intervals."),
        ("What the time-domain plots measure",
         "The plotted perturbation is η_n(τ)=u_n(τ)−u_n*. Removing the static kink staircase "
         "makes the motion visible without confusing equilibrium winding with oscillation. "
         "The heatmap has particle index on its horizontal axis and reduced time vertically; "
         "its signed color is η/A. The dimensionless mode coordinate is q(τ)=Ση_n e_n/"
         "(AΣe_n²). Harmonic dynamics predicts q=cos(Ωτ), Ω=√λ. The plotted prediction "
         "is only a comparison curve; the heatmap and movie come from integrated data. "
         "In the control, alternating spatial lobes form a standing wave. In the single "
         "soliton, the low eigenvector is concentrated near its core, so a narrow vertical "
         "band reverses color every half period. In the array, eight localized cores "
         "oscillate collectively. These small oscillations do not transport a kink around "
         "the ring. Particle index is a material label, so this is not an FFT on an "
         "evenly sampled physical-position grid."),
        ("Frequency extraction and amplitude dependence",
         "For each recorded q(τ), a continuous-frequency least-squares fit minimizes the "
         "residual of c0+c1 cos(ωτ)+c2 sin(ωτ). A grid brackets the minimum within ±2% of "
         "the Hessian prediction, followed by golden-section refinement. Synthetic cosine "
         "data sampled at the identical times validate the fitting routine. The records "
         "span about three periods, so a raw FFT peak bin would provide a much coarser "
         "frequency estimate; no structure-factor spectrum is inferred here. These fitted "
         "frequencies are deterministic diagnostics without statistical error bars. "
         "The soliton relative frequency shifts at A and A/2 are approximately −6.44×10⁻⁵ "
         "and −1.61×10⁻⁵, respectively. Their near factor-of-four reduction is consistent "
         "with a leading quadratic amplitude correction. Nonlinear mode mixing remains "
         "small, and should not be mistaken for a timestep error."),
        ("Energy accounting and numerical validation figure",
         "The total Hamiltonian includes both ½Σv_n² and U. The equilibrium contributes "
         "a large constant, especially compared with the small soliton excitation. We "
         "therefore monitor Eexc=H(u,v)−H(u*,0), evaluated directly in long double. Spring "
         "differences use (d−d*)(d+d*−2δ)/2, and substrate differences use "
         "2g sin[π(u+u*)] sin[π(u−u*)], avoiding subtraction of nearly equal total "
         "energies. The validation plot reports |Eexc(τ)−Eexc(0)|/Eexc(0), rather than "
         "dividing by the background energy. Its left column compares max_n|u_0.04−"
         "u_0.02|/A, fine-step Verlet versus fine-step RK4, and the normalized A versus "
         "A/2 trajectories. The amplitude curve measures nonlinear response as well as "
         "small residual preparation effects. Zero differences are omitted on logarithmic "
         "axes. Verlet's bounded oscillatory energy error and RK4's smaller drift are "
         "distinct integrator behaviors; small differences do not justify unlimited "
         "extrapolation in time."),
        ("Interpretation and limits",
         "The soliton modes have Ω≈0.0180023, a finite positive frequency at this lattice "
         "size, substrate strength and rational filling. The single-defect mode represents "
         "a small oscillation in a discrete substrate pinning well; the eight-defect mode "
         "is a collective low-frequency oscillation of the pinned array. Their similar "
         "frequencies reflect weakly coupled well-separated defects in this example. "
         "This visual and time-domain check supports the local equilibrium and mode "
         "calculations. It does not establish a gapless bulk phason or determine transition "
         "order. Those claims require wave-vector-resolved spectra, controlled finite-size "
         "and filling sequences, and energy competition across winding sectors. Here j "
         "is fixed by the boundary condition, so defect entry, exit and an equilibrium "
         "transition cannot be inferred from a single trajectory."),
        ("Data records and reproducibility",
         "The run root contains config.json, results.json, checks.json and this report. "
         "Each case contains the copied source equilibrium where applicable, its refined "
         "state and solver history, equilibrium.csv, eigensystem.npz and summary.json. "
         "The four method directories retain initial conditions via the neighboring "
         "*_initial.csv files, trajectory.bin, the C result.json and diagnostics.csv, "
         "portable trajectory.npz, mode_diagnostics.csv and analysis.json. The raw binary "
         "layout is frame-major [frame,particle,(u,v)] binary64, with byte order and "
         "sampling in the adjacent result.json. Portable NPZ arrays include time, u, v, "
         "equilibrium, mode, projection, excitation_energy and relative_energy_drift. "
         "The case-root trajectory.npz reproduces the primary RK4 record used by the "
         "figures and movies. movie_metadata.json records display magnification, exact "
         "saved-frame indices and times, playback rate and available formats. A source "
         "snapshot and provenance are retained by the run driver. Existing Stage 1 and "
         "Stage 2 equilibrium archives are read as inputs rather than regenerated.")
    ]
    return sections


def _markdown(out, cases, checks, sections):
    lines = ["# Stage 2 dynamics visualization addendum", "",
             f"Recorded dynamics: **{checks['passed']}/{checks['total']} numerical checks passed**.", "",
             "Open [the offline viewer](index.html) for the movies, or "
             "[the printable report](DYNAMICS_REPORT.pdf).", "",
             "## Case results", "",
             "| Case | j | Filling N/M | Hessian Ω | Fitted Ω (RK4) | Final τ | RK4 refinement max/A | Energy drift / Eexc |",
             "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for case in cases:
        base = case["trajectories"]["rk4"]
        lines.append(f"| {case['case_title']} | {case['j']} | {case['filling']:.10g} | "
                     f"{case['omega_mode']:.11g} | {base['frequency_fit']['omega_fitted']:.11g} | "
                     f"{base['final_time']:g} | {case['max_rk4_timestep_difference_over_amplitude']:.3e} | "
                     f"{base['max_relative_excitation_energy_drift']:.3e} |")
    lines += [""]
    for title, body in sections:
        lines += ["## " + title, "", body, ""]
    lines += ["## Figures, movies and captions", ""]
    for case in cases:
        name = case["name"]
        lines += ["### " + case["case_title"], "",
                  f"![{case['case_title']}]({name}/time_domain_{name}.png)", "",
                  "**Figure caption.** " + _caption(case), "", _movie_description(case), ""]
        for fmt in ("mp4", "gif"):
            movie = _movie_path(out, case, fmt)
            if movie:
                lines += [f"[{fmt.upper()} animation]({movie})", ""]
        lines += [f"[PDF figure]({name}/time_domain_{name}.pdf) · "
                  f"[SVG figure]({name}/time_domain_{name}.svg) · "
                  f"[Case summary]({name}/summary.json) · "
                  f"[Portable trajectory]({name}/trajectory.npz)", ""]
    lines += ["### Numerical validation", "", "![Numerical validation](validation.png)", "",
              "**Figure caption.** Numerical validation of the three recorded trajectories. "
              "Rows correspond to the commensurate control, the single pinned soliton and the "
              "eight-soliton array. Left: maximum displacement differences normalized by A, "
              "for timestep refinement, independent integrators and amplitude rescaling. "
              "Right: absolute energy drift normalized by the actual excitation energy. "
              "The amplitude comparison includes physical nonlinear response. Zero values "
              "are omitted on logarithmic axes. All comparisons use matched saved times.", "",
              "[PDF validation figure](validation.pdf) · [SVG validation figure](validation.svg) · "
              "[Numerical checks](checks.json) · [Full numerical results](results.json)", ""]
    path = out / "REPORT.md"
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def _movie_path(out, case, extension):
    name = case["name"]
    filename = case["movie"].get("paths", {}).get(extension, f"simulation_{name}.{extension}")
    path = out / name / filename
    return path.relative_to(out).as_posix() if path.is_file() else None


def _html(out, cases, checks, sections):
    esc = html.escape
    rows = []
    for case in cases:
        base = case["trajectories"]["rk4"]
        rows.append("<tr>" + "".join("<td>" + esc(str(value)) + "</td>" for value in (
            case["case_title"], case["j"], f"{case['filling']:.9f}",
            f"{case['omega_mode']:.9g}", f"{base['frequency_fit']['omega_fitted']:.9g}",
            f"{case['max_rk4_timestep_difference_over_amplitude']:.2e}")) + "</tr>")
    fragments = ["<!doctype html><html lang=\"en\"><meta charset=\"utf-8\">",
        "<meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">",
        "<title>Stage 2: recorded FK-chain dynamics</title>",
        "<style>body{font:16px/1.6 system-ui,sans-serif;color:#17212b;background:#eef2f4;"
        "margin:0}main{max-width:1120px;margin:auto;padding:26px}section,header{background:white;"
        "padding:24px;margin:0 0 22px;border-radius:9px}h1,h2,h3{line-height:1.25}a{color:#005f7b}"
        "img,video{display:block;max-width:100%;height:auto;margin:16px auto}video{width:100%}"
        "table{border-collapse:collapse;width:100%;font-size:14px}th,td{text-align:left;padding:9px;"
        "border-bottom:1px solid #dbe2e8}th{background:#f1f5f8}.scroll{overflow:auto}"
        ".links a{display:inline-block;margin:0 14px 5px 0}.note{background:#eef6f8;padding:14px;"
        "border-left:4px solid #17687b}details{margin:18px 0}summary{cursor:pointer;font-weight:600}"
        "@media print{body{background:white}main{padding:0}section{break-inside:avoid}video{display:none}}"
        "</style><main><header><h1>Stage 2: recorded FK-chain dynamics</h1>",
        "<p>Time versus particle index, real-space movies and numerical validation of three "
        "small oscillation experiments.</p>",
        f"<p><strong>{checks['passed']}/{checks['total']} numerical checks passed.</strong> "
        "The C integrator evolves the trajectories; the movies replay saved states.</p>",
        "<p class=\"links\"><a href=\"DYNAMICS_REPORT.pdf\">Printable scientific report</a>"
        "<a href=\"REPORT.md\">Detailed methods and figure captions</a>"
        "<a href=\"checks.json\">Numerical checks</a><a href=\"results.json\">Results</a></p>",
        "<p class=\"note\">Equal particle masses. Time is τ=t√(K/m). The map shows "
        "η<sub>n</sub>(τ)/A=[u<sub>n</sub>(τ)−u<sub>n</sub>*]/A. The top movie row "
        "magnifies displacements as stated beside each movie; the scientific data retain "
        "their physical values.</p></header>",
        "<section><h2>Case results</h2><div class=\"scroll\"><table><thead><tr>"
        "<th>Case</th><th>j</th><th>N/M</th><th>Hessian Ω</th><th>Fitted Ω</th>"
        "<th>RK4 refinement max/A</th></tr></thead><tbody>", "".join(rows),
        "</tbody></table></div></section>"]
    for case in cases:
        name = case["name"]
        fragments += [f"<section><h2>{esc(case['case_title'])}</h2>",
                      f"<p>{esc(_movie_description(case))}</p>"]
        mp4, gif = _movie_path(out, case, "mp4"), _movie_path(out, case, "gif")
        if mp4:
            fragments += [f'<video controls loop playsinline preload="metadata" '
                          f'poster="{esc(name, quote=True)}/time_domain_{esc(name, quote=True)}.png">'
                          f'<source src="{esc(mp4, quote=True)}" type="video/mp4">'
                          f'<a href="{esc(mp4, quote=True)}">Download the MP4 movie</a>.</video>']
        elif gif:
            fragments += [f'<img loading="lazy" src="{esc(gif, quote=True)}" '
                          f'alt="{esc(case["case_title"], quote=True)} recorded animation">']
        else:
            fragments += ["<p>No encoded movie was present when this report was built.</p>"]
        links = []
        for extension, movie in (("MP4", mp4), ("GIF", gif)):
            if movie:
                links.append(f'<a href="{esc(movie, quote=True)}">{extension} movie</a>')
        links += [f'<a href="{name}/trajectory.npz">Recorded trajectory</a>',
                  f'<a href="{name}/movie_metadata.json">Playback metadata</a>']
        fragments += ['<p class="links">' + "".join(links) + '</p>',
                      f'<img loading="lazy" src="{name}/time_domain_{name}.png" '
                      f'alt="{esc(case["case_title"], quote=True)} time-domain figure">',
                      '<details><summary>Figure explanation and publication caption</summary>',
                      f'<p>{esc(_caption(case))}</p>',
                      f'<p><a href="{name}/time_domain_{name}.pdf">PDF figure</a> · '
                      f'<a href="{name}/time_domain_{name}.svg">SVG figure</a></p></details></section>']
    fragments += ['<section><h2>Numerical validation</h2><img src="validation.png" '
                  'alt="Timestep, integrator, amplitude and energy validation for all three cases">',
                  "<p>The left column compares the two RK4 steps, fine-step Verlet and "
                  "amplitude-rescaled trajectories. The right column divides energy drift by "
                  "the excitation energy above equilibrium. The amplitude curve contains "
                  "physical nonlinear response; it is not a timestep error.</p>",
                  '<p><a href="validation.pdf">PDF figure</a> · '
                  '<a href="validation.svg">SVG figure</a></p></section>',
                  '<section><h2>Physics, algorithms and interpretation</h2>']
    for title, body in sections:
        fragments += [f'<details><summary>{esc(title)}</summary><p>{esc(body)}</p></details>']
    fragments += ['</section></main></html>']
    path = out / "index.html"
    path.write_text("\n".join(fragments), encoding="utf-8")
    return path


def _pdf(out, cases, checks, sections):
    path = out / "DYNAMICS_REPORT.pdf"
    page_number = 0
    with PdfPages(path, metadata={"Title":"Stage 2 FK-chain dynamics visualization",
                                 "Author":"FK-chain numerical experiment",
                                 "Subject":"Recorded dynamics and validation; Hessian theory added 21 October 2026"}) as pdf:
        def footer(fig):
            nonlocal page_number
            page_number += 1
            fig.text(.07, .027, "FK-chain: Stage 2 dynamics | Hessian theory added 21 October 2026",
                     fontsize=8, color="#64717b")
            fig.text(.93, .027, str(page_number), ha="right", fontsize=8, color="#64717b")

        def text_pages(title, paragraphs):
            fig = plt.figure(figsize=(8.27, 11.69))
            fig.text(.075, .94, title, fontsize=17, fontweight="bold", va="top")
            y = .89
            for subtitle, body in paragraphs:
                lines = textwrap.wrap(body, width=89, break_long_words=False,
                                      break_on_hyphens=False)
                required = .039 + len(lines)*.0172 + .019
                if y-required < .075:
                    footer(fig); pdf.savefig(fig); plt.close(fig)
                    fig = plt.figure(figsize=(8.27, 11.69))
                    fig.text(.075, .94, title + " (continued)", fontsize=17,
                             fontweight="bold", va="top")
                    y = .89
                fig.text(.075, y, subtitle, fontsize=11.5, fontweight="bold", va="top")
                y -= .031
                fig.text(.075, y, "\n".join(lines), fontsize=9.5, linespacing=1.48, va="top")
                y -= len(lines)*.0172 + .028
            footer(fig); pdf.savefig(fig); plt.close(fig)

        overview = [
            ("Recorded simulations", f"Three cases connect the equilibrium structure to motion: "
             "a commensurate standing wave, a pinned single soliton and an eight-soliton array. "
             f"All {checks['passed']}/{checks['total']} recorded numerical acceptance checks pass. "
             "Use index.html for offline movie playback and REPORT.md for copyable captions."),
            ("How to read the figures", "Each case figure shows the refined equilibrium and "
             "excited mode, the equilibrium-subtracted displacement η/A against particle index "
             "and actual reduced time, and the trajectory's mode projection compared with the "
             "Hessian prediction. Every movie replays saved integration records. Display "
             "magnification is documented case by case and never enters numerical analysis."),
            ("Physical conclusion", "The selected soliton modes have a finite frequency near "
             "0.018 in reduced units. They are pinned small oscillations. Their visualization "
             "and convergence checks support the equilibrium Hessian analysis; a gapless "
             "phason and transition order require additional numerical experiments.")]
        for case in cases:
            base = case["trajectories"]["rk4"]
            overview.append((case["case_title"],
                f"N={case['n']}, j={case['j']}, M={case['n']+case['j']}, filling={case['filling']:.10g}; "
                f"Ω_Hessian={case['omega_mode']:.11g}, Ω_fitted={base['frequency_fit']['omega_fitted']:.11g}; "
                f"final τ={base['final_time']:g}. Maximum RK4 timestep difference/A = "
                f"{case['max_rk4_timestep_difference_over_amplitude']:.3e}; "
                f"maximum primary-run energy drift/Eexc = {base['max_relative_excitation_energy_drift']:.3e}."))
        text_pages("Stage 2: recorded FK-chain dynamics", overview)
        # The final scope/reference note remains in Markdown/HTML; the revised
        # PDF identifies this documentation addition in metadata and its footer.
        text_pages("Hessian theory and solitons", _hessian_theory_sections(cases)[:-1])
        text_pages("Physics and numerical procedures", sections)
        text_pages("Movie playback and display conventions", [
            (case["case_title"], _movie_description(case)) for case in cases])
        for case in cases:
            image_path = out / case["name"] / f"time_domain_{case['name']}.png"
            if not image_path.is_file():
                raise FileNotFoundError(image_path)
            fig = plt.figure(figsize=(8.27, 11.69))
            axis = fig.add_axes([.035, .12, .93, .84]); axis.set_axis_off()
            axis.imshow(mpimg.imread(image_path), aspect="equal")
            fig.text(.07, .083, "Caption and full numerical values are in REPORT.md and summary.json.",
                     fontsize=8.5)
            footer(fig); pdf.savefig(fig); plt.close(fig)
        fig = plt.figure(figsize=(8.27, 11.69))
        axis = fig.add_axes([.025, .09, .95, .87]); axis.set_axis_off()
        axis.imshow(mpimg.imread(out / "validation.png"), aspect="equal")
        fig.text(.07, .07, "Amplitude comparisons include physical nonlinear response; energy is normalized by Eexc(0).",
                 fontsize=8)
        footer(fig); pdf.savefig(fig); plt.close(fig)
    return path


def build_report(out, refresh_validation=True):
    """Write reports; optionally reuse existing validation figures unchanged."""
    out = Path(out).resolve()
    cases, checks = _cases(out), _read(out / "checks.json")
    if not cases:
        raise ValueError("No completed cases to report")
    if refresh_validation:
        validation = _validation(out, cases)
    else:
        validation = {extension: str(out / ("validation." + extension))
                      for extension in ("png", "pdf", "svg")}
        for path in validation.values():
            if not Path(path).is_file():
                raise FileNotFoundError(path)
    sections = _sections(cases, checks)
    theory = _hessian_theory_sections(cases)
    theory_path = out / "HESSIAN_THEORY.md"
    theory_lines = ["# Hessian theory: equilibrium and soliton excitations", "",
                    "Documentation addition: 21 October 2026. Saved numerical results are unchanged.", ""]
    for title, body in theory:
        theory_lines += ["## " + title, "", body, ""]
    theory_path.write_text("\n".join(theory_lines), encoding="utf-8")
    markdown = _markdown(out, cases, checks, theory + sections)
    viewer = _html(out, cases, checks, theory + sections)
    pdf = _pdf(out, cases, checks, sections)
    return {"validation":validation, "markdown":str(markdown),
            "html":str(viewer), "pdf":str(pdf), "hessian_theory":str(theory_path)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("--reuse-validation", action="store_true",
                        help="Update documentation while preserving existing validation figures")
    args = parser.parse_args()
    print(json.dumps(build_report(args.run_dir, refresh_validation=not args.reuse_validation), indent=2))


if __name__ == "__main__":
    main()
