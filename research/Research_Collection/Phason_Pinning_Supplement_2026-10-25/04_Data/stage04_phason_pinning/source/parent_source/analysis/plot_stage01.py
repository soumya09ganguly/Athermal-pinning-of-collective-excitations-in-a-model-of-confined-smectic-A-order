#!/usr/bin/env python3
"""Render the Stage 01 C output, independently check pilot Hessians, and report.

Run: python analysis/plot_stage01.py RUN_DIRECTORY
Figures are generated from saved data, never from invented illustrative curves.
Analytic curves are identified separately in legends.
"""
from __future__ import annotations

import csv
import html
import json
import os
from pathlib import Path
import sys
import tempfile

os.environ.setdefault("MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "smectic-fk-matplotlib"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
import numpy as np

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 12, "axes.labelsize": 10,
    "figure.dpi": 130, "savefig.dpi": 220,
    "pdf.fonttype": 42, "svg.fonttype": "none",
    "axes.prop_cycle": matplotlib.cycler(color=["#17687b", "#bd5a35", "#577a41", "#745e98"]),
})


def rows(path: Path) -> list[dict]:
    with path.open(newline="") as file:
        return list(csv.DictReader(file))


def values(records: list[dict], name: str) -> np.ndarray:
    return np.array([float(r[name]) for r in records])


def write_csv(path: Path, records: list[dict]) -> None:
    if not records:
        return
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def main(out: Path) -> int:
    out = out.resolve()
    figures = out / "figures"
    figures.mkdir(exist_ok=True)
    checks = rows(out / "validation_checks.csv")
    pilots = rows(out / "pilot_summary.csv")
    selected = rows(out / "selected_minima.csv")
    by_case = {r["case"]: r for r in selected}
    specs = {(r["case"], r["seed"]): r for r in pilots}
    configs = {r["case"]: rows(out / r["configuration_file"]) for r in selected}
    dispersion = rows(out / "dispersion.csv")
    rk = rows(out / "rk4_convergence.csv")
    dynamics = rows(out / "dynamics_diagnostics.csv")
    trajectory = rows(out / "trajectory.csv")
    dyn_config = json.loads((out / "dynamics_config.json").read_text())
    stability = []
    eigenvalues_by_case = {}
    analysis_checks = []
    for record in pilots:
        case, seed = record["case"], record["seed"]
        config = rows(out / f"config_{case}_{seed}.csv")
        u = values(config, "u")
        n, g = len(u), float(record["g"])
        matrix = np.diag(2.0 + 4*np.pi**2*g*np.cos(2*np.pi*u))
        for i in range(n):
            matrix[i, (i+1) % n] -= 1.0
            matrix[i, (i-1) % n] -= 1.0
        spectrum = np.linalg.eigvalsh(matrix)
        chosen = by_case[case]["seed"] == seed
        if chosen:
            eigenvalues_by_case[case] = spectrum
            analysis_checks.append({"check": f"selected_{case}_hessian_stability",
                                    "metric": float(max(0.0, -spectrum[0])),
                                    "limit": 1e-9, "passed": int(spectrum[0] >= -1e-9)})
        stability.append({"case": case, "seed": seed, "selected": int(chosen),
                          "g": g, "N": n, "minimum_eigenvalue": float(spectrum[0]),
                          "classification": "unstable" if spectrum[0] < -1e-9 else
                              "soft_unresolved" if abs(spectrum[0]) <= 1e-9 else "positive_curvature"})
    write_csv(out / "stability.csv", stability)
    write_csv(out / "selected_eigenvalues.csv", [
        {"case": case, "mode_index": i, "omega2": float(e)}
        for case, spectrum in eigenvalues_by_case.items() for i, e in enumerate(spectrum)])

    pages = []
    captions = []
    def save(fig, stem, title, caption):
        fig.suptitle(title, fontsize=15)
        fig.tight_layout(rect=(0, 0, 1, 0.94))
        for extension in ("png", "pdf", "svg"):
            fig.savefig(figures / f"{stem}.{extension}", bbox_inches="tight")
        pages.append(fig)
        captions.append((stem, title, caption))

    # 1. Actual equilibrium positions and topological charge.
    fig, axes = plt.subplots(3, 1, figsize=(10, 9))
    for ax, case, title in zip(axes[:2], ["commensurate", "kink_g1e3"],
                               ["Commensurate reference", "One positive soliton"]):
        config = configs[case]
        x = values(config, "x")
        lo, hi = 115, 142
        grid = np.linspace(lo, hi, 2701)
        ax.plot(grid, 1-np.cos(2*np.pi*grid), color="#c1b4a2", lw=1,
                label=r"Substrate landscape $V(x)/g$")
        mask = (x >= lo) & (x <= hi)
        heights = 1-np.cos(2*np.pi*x[mask])
        ax.plot(x[mask], heights, color="#17687b", lw=0.7)
        ax.scatter(x[mask], heights, s=26, color="#17687b", zorder=3, label="Relaxed particles")
        ax.set(xlim=(lo, hi), ylim=(-0.15, 2.25), ylabel=r"$V(x)/g$", title=title)
        ax.legend(loc="upper left", fontsize=8)
        ax.set_xlabel(r"Physical position $x/b$ (vertical axis is energy, not a second spatial dimension)")
    for case, label in [("commensurate", "j = 0"), ("kink_g1e3", "j = +1"),
                        ("antikink_g1e3", "j = -1"), ("twokink_g1e3", "j = +2")]:
        config = configs[case]
        u = values(config, "u")
        spec = specs[(case, by_case[case]["seed"])]
        charge = int(spec["j"])
        axes[2].plot(np.arange(len(u)+1), np.r_[u, u[0]+charge], label=label)
    axes[2].set(xlabel="Particle index n", ylabel=r"Displacement $u_n=x_n/b-n$",
                title="A soliton changes the displacement by one substrate period")
    axes[2].legend(ncol=4, fontsize=9)
    save(fig, "01_geometry_and_winding", "Geometry and winding: the actual relaxed chain",
         "Particles in the locked reference sit at substrate minima. In the one-soliton state, "
         "the displacement changes smoothly by one period. The appended endpoint applies the exact twisted boundary.")

    # 2. Independent finite-difference derivative checks.
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3))
    for ax, filename, title in zip(axes, ["force_fd.csv", "hessian_fd.csv"],
                                  ["Energy gradient", "Hessian-vector product"]):
        data = rows(out / filename)
        h, error = values(data, "h"), values(data, "max_error")
        ax.loglog(h, error, "o-", label="Measured maximum error")
        ax.loglog(h, error[0]*(h/h[0])**2, "--", color="#888888", label=r"$O(h^2)$ guide")
        ax.set(xlabel="Finite-difference step h", ylabel="Absolute error", title=title)
        ax.grid(alpha=0.2, which="both")
        ax.legend(fontsize=8)
    save(fig, "02_derivative_consistency", "Do the equations and their derivatives agree?",
         "Central finite differences initially converge quadratically. Their eventual error floor/rise is "
         "roundoff, illustrating why making the difference step arbitrarily small is not more accurate.")

    # 3. Integration order and long-time energy bookkeeping.
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3))
    dt, error = values(rk, "dt"), values(rk, "error")
    axes[0].loglog(dt, error, "o-", label="C RK4 vs exact coupled harmonic mode")
    axes[0].loglog(dt, error[-1]*(dt/dt[-1])**4, "--", color="#888888", label=r"$O(\Delta t^4)$ guide")
    axes[0].set(xlabel=r"Integration step $\Delta\tau$", ylabel="Amplitude-normalized state RMS error",
                title=f"Measured final order: {float(rk[-1]['observed_order']):.4f}")
    axes[0].xaxis.set_major_locator(FixedLocator(sorted(dt)))
    axes[0].xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
    axes[0].xaxis.set_minor_formatter(NullFormatter())
    axes[0].legend(fontsize=8); axes[0].grid(which="both", alpha=0.2)
    time = values(dynamics, "time")
    axes[1].plot(time, values(dynamics, "relative_energy_drift"), label="RK4")
    axes[1].plot(time, values(dynamics, "verlet_relative_energy_drift"), label="Velocity Verlet")
    axes[1].set(xlabel=r"Time $\tau$", ylabel=r"$(E(\tau)-E(0))/E_{\mathrm{exc}}$",
                title="Drift measured against the excitation energy")
    axes[1].ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    axes[1].legend(fontsize=8); axes[1].grid(alpha=0.2)
    save(fig, "03_integration_validation", "Numerical integration: order and energy",
         "The exact free-chain mode supplies an independent time-domain benchmark. The energy comparison "
         "uses each method at the same timestep; a smaller Verlet timestep improves its second-order error.")

    # 4. Acoustic versus substrate-pinned harmonic branches.
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3), gridspec_kw={"width_ratios": [1.5, 1]})
    for case, label in [("free", "Free chain"), ("commensurate", "Locked chain, g = 0.001")]:
        data = [r for r in dispersion if r["case"] == case]
        q = values(data, "q")
        omega = np.sqrt(np.maximum(values(data, "omega2_numeric"), 0))
        axes[0].plot(q, np.sqrt(values(data, "omega2_exact")), label=label + " (exact)")
        axes[0].scatter(q, omega, facecolors="none", edgecolors="black", s=24, zorder=3)
        axes[1].semilogy(q, np.maximum(values(data, "residual"), 1e-17), "o-", label=label)
    axes[0].set(xlabel=r"Wavevector $q b$", ylabel=r"Frequency $\Omega=\omega\sqrt{m/K}$",
                title="Circles: Hessian calculation; lines: exact formulas")
    axes[0].legend(fontsize=8); axes[0].grid(alpha=0.2)
    axes[1].set(xlabel=r"Wavevector $q b$", ylabel="Normalized eigenmode residual", title="Mode-equation consistency")
    axes[1].legend(fontsize=8); axes[1].grid(alpha=0.2)
    save(fig, "04_exact_dispersion", "The substrate opens a gap in the commensurate chain",
         "The free chain is acoustic. The 1:1 locked chain has a finite substrate-curvature gap. "
         "This validates signs, units and mode machinery; it is not yet an incommensurate phason measurement.")

    # 5. Continuum soliton comparison, using the discrete relaxed data.
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3))
    errors = []
    for case in ["kink_g1e4", "kink_g1e3", "kink_g1e2"]:
        rec = by_case[case]; spec = specs[(case, rec["seed"])]
        g = float(spec["g"])
        config = configs[case]
        u = values(config, "u"); index = values(config, "index")
        u = u - round(u[0])
        center = np.interp(0.5, u, index)
        width = 1/(2*np.pi*np.sqrt(g))
        scaled = (index-center)/width
        mask = abs(scaled) <= 6
        axes[0].plot(scaled[mask], u[mask], "o", ms=3, label=f"Discrete, g={g:g}")
        errors.append((g, abs(float(rec["relative_continuum_error"]))))
    s = np.linspace(-6, 6, 400)
    axes[0].plot(s, 2/np.pi*np.arctan(np.exp(s)), "k--", lw=1.5, label="Continuum kink")
    axes[0].set(xlabel=r"$(n-n_0)/\xi$, $\xi=1/(2\pi\sqrt{g})$", ylabel=r"Displacement $u_n$",
                title="Resolved profiles compared in their natural width")
    axes[0].legend(fontsize=8); axes[0].grid(alpha=0.2)
    gx, er = np.array(errors).T
    axes[1].loglog(gx, er, "o-")
    axes[1].set(xlabel="Substrate strength g", ylabel=r"$|E_{\rm discrete}/E_{\rm continuum}-1|$",
                title=r"Continuum energy $E_s=4\sqrt{g}/\pi$")
    axes[1].grid(alpha=0.2, which="both")
    save(fig, "05_continuum_soliton", "A discrete soliton approaches the continuum prediction",
         "The weaker substrate makes the kink wider, improving the continuum approximation. "
         "Finite-size corrections also matter when the chain is not much longer than the kink width.")

    # 6. Relaxation histories and independent local-stability check.
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3))
    for case in ["kink_g1e4", "kink_g1e3", "twokink_g1e3", "kink_g1e2"]:
        data = rows(out / by_case[case]["history_file"])
        axes[0].semilogy(values(data, "iteration"), np.maximum(values(data, "max_force"), 1e-17), label=case)
    axes[0].axhline(1e-10, color="black", ls="--", lw=1, label="Force target")
    axes[0].set(xlabel="L-BFGS iteration", ylabel="Maximum force residual", title="Selected candidate convergence")
    axes[0].legend(fontsize=7); axes[0].grid(alpha=0.2)
    compare = [r for r in stability if r["case"] == "kink_g1e2"]
    axes[1].bar([r["seed"].replace("_", "\n") for r in compare],
                [r["minimum_eigenvalue"] for r in compare],
                color=["#17687b" if r["selected"] else "#bd5a35" for r in compare])
    axes[1].axhline(0, color="black", lw=0.8)
    axes[1].ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    axes[1].set(ylabel=r"Smallest Hessian eigenvalue $\Omega^2$", title="A small force does not establish stability (g = 0.01)")
    save(fig, "06_relaxation_and_stability", "Stationarity, stability and candidate selection",
         "All starting guesses are retained. The independent NumPy Hessian calculation distinguishes "
         "a stationary saddle from a locally stable candidate. Lowest tested energy does not certify a global ground state.")

    # 7. Actual tiny-amplitude dynamics, without display amplification in data.
    frames = sorted({int(r["step"]) for r in trajectory})
    n = max(int(r["index"]) for r in trajectory)+1
    data = values(trajectory, "u").reshape(len(frames), n)
    t = values(trajectory, "time").reshape(len(frames), n)[:, 0]
    amplitude = float(dyn_config["amplitude"])
    mode = int(dyn_config["mode"])
    g = float(dyn_config["g"])
    q = 2*np.pi*mode/n
    omega = np.sqrt(4*np.sin(q/2)**2+4*np.pi**2*g)
    basis = np.cos(q*np.arange(n))
    projection = data @ basis / np.dot(basis, basis) / amplitude
    linear_prediction = np.cos(omega*t)
    projection_error = float(np.max(abs(projection-linear_prediction)))
    analysis_checks.append({"check": "small_amplitude_trajectory_vs_linear_mode",
                            "metric": projection_error, "limit": 1e-4,
                            "passed": int(projection_error <= 1e-4)})
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3))
    image = axes[0].imshow(data/amplitude, origin="lower", aspect="auto", cmap="RdBu_r",
                           vmin=-1, vmax=1, extent=[-0.5, n-0.5, t[0], t[-1]])
    fig.colorbar(image, ax=axes[0], label=r"$u_n/A$", shrink=0.8)
    axes[0].set(xlabel="Particle index n", ylabel=r"Time $\tau$", title="Recorded standing-wave motion")
    axes[1].plot(t, projection, label="C trajectory projection")
    axes[1].plot(t[::10], linear_prediction[::10], "k.", ms=2, label="Linear prediction")
    axes[1].set(xlabel=r"Time $\tau$", ylabel="Amplitude / initial amplitude", title=f"Mode {mode}; predicted frequency {omega:.6f}")
    axes[1].legend(fontsize=8); axes[1].grid(alpha=0.2)
    save(fig, "07_time_domain_mode", "A wave in real space and in its mode coordinate",
         "This is recorded RK4 data for a small excitation of the commensurate chain. "
         "Its temporal oscillation agrees with the independent harmonic prediction. No phason is inferred from this control.")

    # 8. Point-particle density spectrum: preliminary and explicitly not FFT.
    fig, ax = plt.subplots(figsize=(9, 4.3))
    structural_rows = []
    for case in ["commensurate", "kink_g1e3", "twokink_g1e3"]:
        config = configs[case]
        x = values(config, "x")
        spec = specs[(case, by_case[case]["seed"])]
        m = int(spec["N"])+int(spec["j"])
        ell = np.arange(m-22, m+23)
        wavevector = 2*np.pi*ell/m
        rho = np.exp(-1j*np.outer(wavevector, x)).sum(axis=1)
        structure = abs(rho)**2/len(x)
        ax.plot(wavevector-2*np.pi, structure/len(x), "o-", ms=3, lw=0.8,
                label=f"j={spec['j']}, filling {len(x)}/{m}")
        structural_rows += [{"case": case, "k": float(k), "S": float(sv),
                             "S_over_N": float(sv/len(x))} for k, sv in zip(wavevector, structure)]
    ax.set(xlabel=r"Wavevector offset $(k-2\pi/b)b$", ylabel=r"$S(k)/N$",
           title="Direct particle sum at allowed periodic-cell wavevectors")
    ax.legend(fontsize=9); ax.grid(alpha=0.2)
    write_csv(out / "structure_factor_direct.csv", structural_rows)
    save(fig, "08_static_density_preview", "How the relaxed positions appear in reciprocal space",
         "This preliminary direct-sum structure factor uses the saved C coordinates. "
         "The different cells are finite rational fillings. Dense-grid FFT validation and irrational-limit analysis are later stages.")

    write_csv(out / "analysis_checks.csv", analysis_checks)
    all_checks = checks + analysis_checks
    failed = [r for r in all_checks if int(r["passed"]) != 1]
    status = "PASS" if not failed else "FAIL"
    metrics = {r["check"]: float(r["metric"]) for r in all_checks}
    report = {
        "status": status, "c_checks": len(checks), "analysis_checks": len(analysis_checks),
        "failed_checks": [r["check"] for r in failed],
        "rk4_observed_order": float(rk[-1]["observed_order"]),
        "rk4_finest_relative_mode_error": float(rk[-1]["error"]),
        "maximum_rk4_relative_energy_drift": float(np.max(abs(values(dynamics, "relative_energy_drift")))),
        "maximum_verlet_relative_energy_drift": float(np.max(abs(values(dynamics, "verlet_relative_energy_drift")))),
        "trajectory_maximum_projection_error": projection_error,
        "pilot_minima": selected,
        "interpretation": "Foundation and finite-sector benchmarks only; transition order and bulk phason remain untested.",
    }
    (out / "results.json").write_text(json.dumps(report, indent=2)+"\n")

    cover = plt.figure(figsize=(8.27, 11.69))
    cover.text(0.08, 0.92, "FK spring chain", fontsize=26, weight="bold")
    cover.text(0.08, 0.87, "Stage 01: numerical and visual validation", fontsize=17)
    summary_text = (
        f"Run: {out.name}\n\n"
        f"Validation: {status}\n"
        f"C checks: {len(checks)}; independent analysis checks: {len(analysis_checks)}\n"
        f"RK4 observed order: {report['rk4_observed_order']:.6f}\n"
        f"Finest normalized mode error: {report['rk4_finest_relative_mode_error']:.3e}\n"
        f"Maximum RK4 energy drift / excitation: {report['maximum_rk4_relative_energy_drift']:.3e}\n\n"
        "Physics established in this stage:\n"
        "- Consistent twisted boundaries, energy, forces and Hessian.\n"
        "- Correct coupled-system RK4 convergence.\n"
        "- Acoustic free-chain and gapped locked-chain dispersion.\n"
        "- Relaxed discrete soliton profiles and continuum comparison.\n"
        "- Local stability distinguished from force stationarity.\n\n"
        "Still to establish:\n"
        "Equilibrium transition order, finite-size convergence, and the\n"
        "existence/gap of a bulk incommensurate phason.\n\n"
        "All plots use saved C data. Independent Hessian analysis uses NumPy.\n"
        "Reduced units: length b, energy K b squared, time sqrt(m/K).\n"
        "Exact inputs, sources and hashes are archived with this run.\n\n"
        "Read REPORT.md and the project docs for definitions and limitations."
    )
    cover.text(0.08, 0.80, summary_text, va="top", fontsize=11, linespacing=1.7)
    with PdfPages(out / "stage01_validation.pdf") as pdf:
        pdf.savefig(cover)
        for figure in pages:
            pdf.savefig(figure, bbox_inches="tight")
    plt.close(cover)

    fig, axes = plt.subplots(2, 2, figsize=(11, 8))
    for case in ["free", "commensurate"]:
        group = [r for r in dispersion if r["case"] == case]
        axes[0,0].plot(values(group,"q"), np.sqrt(np.maximum(values(group,"omega2_numeric"),0)), "o-", ms=3, label=case)
    axes[0,0].set(xlabel=r"$q b$", ylabel=r"$\Omega$", title="Acoustic and pinned controls")
    axes[0,0].legend(fontsize=8)
    axes[0,1].loglog(dt, error, "o-")
    axes[0,1].loglog(dt,error[-1]*(dt/dt[-1])**4,"k--",lw=1)
    axes[0,1].set(xlabel=r"$\Delta\tau$",ylabel="Normalized error",title=f"RK4 order = {report['rk4_observed_order']:.4f}")
    axes[0,1].xaxis.set_major_locator(FixedLocator(sorted(dt)))
    axes[0,1].xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
    axes[0,1].xaxis.set_minor_formatter(NullFormatter())
    for case in ["kink_g1e3", "antikink_g1e3", "twokink_g1e3"]:
        axes[1,0].plot(values(configs[case],"index"),values(configs[case],"u"),label=case.replace("_g1e3",""))
    axes[1,0].set(xlabel="Particle index",ylabel=r"$u_n$",title="Relaxed solitons")
    axes[1,0].legend(fontsize=8)
    axes[1,1].imshow(data/amplitude,origin="lower",aspect="auto",cmap="RdBu_r",vmin=-1,vmax=1,extent=[0,n,t[0],t[-1]])
    axes[1,1].set(xlabel="Particle index",ylabel=r"$\tau$",title="Actual weak standing-wave trajectory")
    fig.suptitle(f"Stage 01: {status} — {len(all_checks)} numerical checks",fontsize=16)
    fig.tight_layout(rect=(0,0,1,.94))
    fig.savefig(figures/"overview.png",bbox_inches="tight")
    plt.close(fig)

    report_lines = ["# Stage 01 — foundation and validation", "", f"Run: `{out.name}`", "",
        f"**Status: {status}.** {len(checks)} C checks and {len(analysis_checks)} independent analysis checks.", "",
        "## Scope", "",
        "This stage validates the model implementation and finite-sector controls. It does not determine "
        "the thermodynamic CI transition order or establish an incommensurate bulk phason.", "",
        "## Measured numerical results", "",
        "| Quantity | Measured value |", "|---|---:|",
        f"| RK4 observed order | {report['rk4_observed_order']:.8f} |",
        f"| Finest normalized mode error | {report['rk4_finest_relative_mode_error']:.8e} |",
        f"| Maximum RK4 energy drift / excitation energy | {report['maximum_rk4_relative_energy_drift']:.8e} |",
        f"| Maximum Verlet energy drift / excitation energy | {report['maximum_verlet_relative_energy_drift']:.8e} |",
        f"| Maximum trajectory projection error | {projection_error:.8e} |", "",
        "## Selected finite-sector equilibrium candidates", "",
        "| Case | Seed | Energy | Max force | Signed relative continuum energy error |",
        "|---|---|---:|---:|---:|"]
    for r in selected:
        report_lines.append(f"| {r['case']} | {r['seed']} | {float(r['energy']):.12g} | {float(r['max_force']):.4e} | {float(r['relative_continuum_error']):.6e} |")
    report_lines += ["", "Continuum errors compare with the isolated continuum kink energy. "
        "Discrete corrections and finite-cell interactions can both contribute. Selected candidates are the lowest "
        "converged energies among the tested seeds; this is not a certificate of global optimality.", "",
        "## Local stability", "", "| Case | Seed | Selected | Smallest signed Hessian eigenvalue | Classification |",
        "|---|---|---:|---:|---|"]
    for r in stability:
        report_lines.append(f"| {r['case']} | {r['seed']} | {r['selected']} | {r['minimum_eigenvalue']:.8e} | {r['classification']} |")
    report_lines += ["", "The stability threshold is -1e-9 in dimensionless squared-frequency units. "
        "Values close to zero are unresolved soft curvature, not evidence of an exact zero gap. "
        "The phase and all particles were free during relaxation.", "", "## Figures and physical interpretation", ""]
    for stem,title,caption in captions:
        report_lines += [f"### {title}", "", f"![{title}](figures/{stem}.png)", "", caption, ""]
    report_lines += ["## Numerical checks", "", "| Check | Metric | Limit | Passed |", "|---|---:|---:|---|"]
    for r in all_checks:
        report_lines.append(f"| {r['check']} | {float(r['metric']):.8e} | {float(r['limit']):.8e} | {bool(int(r['passed']))} |")
    report_lines += ["", "## Reproduction and provenance", "",
        "The run contains the exact C/Python/configuration source snapshot, SHA-256 hashes, compiler version, "
        "build log, validation log, resolved experiment settings and package versions. See `provenance.json`. "
        "Re-render from raw data with `python analysis/plot_stage01.py RUN_DIRECTORY`.", "",
        "## Next experiment", "",
        "Expand sector coverage and system sizes to construct the equilibrium energy envelope. "
        "Then validate the density-grid FFT and carry out irrational-approximant/Bloch spectroscopy.", ""]
    (out/"REPORT.md").write_text("\n".join(report_lines))

    # Offline HTML: source data are embedded, so file:// has no fetch/CORS dependency.
    explorer = {
        "cases": [{"name": case, "j": int(specs[(case,r['seed'])]['j']),
                   "g": float(specs[(case,r['seed'])]['g']),
                   "u": values(configs[case],"u").tolist(),
                   "x": values(configs[case],"x").tolist()}
                  for case,r in by_case.items()],
        "time": t[::5].tolist(), "waves": (data[::5]/amplitude).tolist(),
        "amplitude": amplitude, "mode": mode,
    }
    cards = f"<div class='cards'><div><strong>{status}</strong><span>{len(all_checks)} numerical checks</span></div><div><strong>{report['rk4_observed_order']:.4f}</strong><span>measured RK4 order</span></div><div><strong>{report['maximum_rk4_relative_energy_drift']:.2e}</strong><span>RK4 drift / excitation energy</span></div></div>"
    blocks = "".join(f"<section><h2>{html.escape(title)}</h2><img src='figures/{stem}.svg' alt='{html.escape(title)}'><p>{html.escape(caption)}</p><p class='downloads'><a href='figures/{stem}.pdf'>Vector PDF</a> · <a href='figures/{stem}.png'>PNG</a> · <a href='figures/{stem}.svg'>SVG</a></p></section>" for stem,title,caption in captions)
    check_table = "<table><tr><th>Check</th><th>Metric</th><th>Limit</th><th>Pass</th></tr>" + "".join(
        f"<tr><td>{html.escape(r['check'])}</td><td>{float(r['metric']):.3e}</td><td>{float(r['limit']):.3e}</td><td>{'yes' if int(r['passed']) else 'NO'}</td></tr>" for r in all_checks)+"</table>"
    document = """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>FK chain — Stage 01 laboratory</title>
<style>body{font:16px/1.65 system-ui,sans-serif;color:#20333e;background:#edf1f3;margin:0}main{max-width:1080px;margin:auto;padding:36px 24px}h1{font-size:38px;line-height:1.2}h2{font-size:23px}p{max-width:900px}a{color:#17687b}section{background:white;padding:24px 28px;margin:24px 0;border-radius:9px;border:1px solid #d5dfe4}img{width:100%;height:auto}.cards{display:flex;gap:16px;flex-wrap:wrap}.cards div{background:white;padding:18px 24px;border:1px solid #d5dfe4;flex:1;min-width:190px}.cards strong{font-size:27px;display:block}.cards span{font-size:13px}canvas{width:100%;height:auto;display:block;border:1px solid #d5dfe4;background:#fff}select,button,input{font:inherit;margin:8px 12px 8px 0}button{padding:5px 15px}input[type=range]{width:60%}.note{border-left:4px solid #bd5a35;padding-left:16px}.downloads{font-size:13px}table{font-size:12px;border-collapse:collapse;width:100%}td,th{text-align:left;border-bottom:1px solid #ddd;padding:7px;word-break:break-word}footer{font-size:13px;color:#536976}</style>
<main><p>SMECTIC-A SOLITON NUMERICAL LABORATORY</p><h1>See the model pass its first physics checks.</h1><p>Stage 01 implements a classical spring chain on a periodic substrate using the Fields/Lattice convention. Every figure below is generated from saved numerical data.</p>__CARDS__
<p class="note">This stage establishes the numerical foundation and finite-sector benchmarks. The thermodynamic transition order and a bulk incommensurate phason remain questions for subsequent experiments.</p>
<p><a href="stage01_validation.pdf">Printable validation report (PDF)</a> · <a href="REPORT.md">Detailed scientific report</a> · <a href="provenance.json">Run provenance</a> · <a href="validation_checks.csv">C checks</a> · <a href="analysis_checks.csv">Analysis checks</a> · <a href="pilot_summary.csv">Every equilibrium attempt</a></p>
<section><h2>Explore the relaxed displacement field</h2><p>Choose an actual C-relaxed configuration. Flat parts are locally locked; a step in displacement is a soliton. The particle index is a label, while x/b = n + u is physical position.</p><select id="case"></select><canvas id="profile" width="1000" height="300"></canvas><p id="caseNote"></p></section>
<section><h2>Play the recorded standing wave</h2><p>The curve shows u/A from the actual weak-excitation trajectory. The masses below use a 1000× displacement magnification for visibility; the recorded amplitude is shown explicitly.</p><button id="play">Play</button><input id="time" type="range" min="0" value="0"><span id="clock"></span><canvas id="wave" width="1000" height="360"></canvas></section>
__BLOCKS__<section><h2>Audit every numerical check</h2>__CHECKS__</section><footer>Reduced units: length b; energy Kb²; time √(m/K). Each run archives source hashes, exact settings and compiler/package versions. Files work offline. All reported zero-near eigenvalues retain their numerical resolution limits.</footer></main>
<script>const D=__DATA__;
function base(id,ylabel){let c=document.getElementById(id),p=c.getContext('2d');p.clearRect(0,0,c.width,c.height);p.font='15px system-ui';p.fillStyle='#20333e';p.fillText(ylabel,20,24);return [c,p]}
function line(p,x,y,color){p.strokeStyle=color;p.lineWidth=2;p.beginPath();x.forEach((a,i)=>i?p.lineTo(a,y[i]):p.moveTo(a,y[i]));p.stroke()}
const sel=document.getElementById('case');D.cases.forEach((c,i)=>{let o=document.createElement('option');o.value=i;o.textContent=c.name.replaceAll('_',' ');sel.appendChild(o)});
function profile(){const d=D.cases[+sel.value],[c,p]=base('profile','Displacement u = x/b − n');const lo=Math.min(0,...d.u),hi=Math.max(1,...d.u);const x=d.u.map((_,i)=>55+i*(c.width-85)/(d.u.length-1)),y=d.u.map(v=>250-195*(v-lo)/(hi-lo));p.strokeStyle='#ddd';p.beginPath();p.moveTo(55,45);p.lineTo(55,250);p.lineTo(970,250);p.stroke();line(p,x,y,'#17687b');p.fillText('0',45,275);p.fillText('Particle index n →',780,280);p.fillText(String(d.u.length-1),920,275);p.fillText(hi.toFixed(1),20,60);p.fillText(lo.toFixed(1),20,250);document.getElementById('caseNote').textContent=`N=${d.u.length}; M=${d.u.length+d.j}; winding charge j=${d.j}; g=${d.g}. The boundary extension adds exactly j to u.`}sel.onchange=profile;profile();
const slider=document.getElementById('time');slider.max=D.time.length-1;let timer=null;
function wave(){const frame=+slider.value,u=D.waves[frame],[c,p]=base('wave','Normalized recorded displacement u/A');const x=u.map((_,i)=>50+i*(c.width-90)/(u.length-1)),y=u.map(v=>140-90*v);p.strokeStyle='#ddd';p.beginPath();p.moveTo(50,140);p.lineTo(960,140);p.stroke();line(p,x,y,'#17687b');p.fillText('+1',15,55);p.fillText('−1',15,235);p.fillText(`A=${D.amplitude} b; mode ${D.mode}`,650,24);p.fillText('Mass positions below: displacement magnified 1000×',50,275);const bx=u.map((v,i)=>50+(i+1000*D.amplitude*v)*(c.width-90)/(u.length-1));line(p,bx,bx.map(()=>315),'#bcc9cd');bx.forEach(a=>{p.beginPath();p.arc(a,315,4,0,2*Math.PI);p.fillStyle='#bd5a35';p.fill()});document.getElementById('clock').textContent=`τ=${D.time[frame].toFixed(2)}`}
slider.oninput=wave;document.getElementById('play').onclick=()=>{if(timer){clearInterval(timer);timer=null;document.getElementById('play').textContent='Play'}else{timer=setInterval(()=>{slider.value=(+slider.value+1)%D.time.length;wave()},70);document.getElementById('play').textContent='Pause'}};wave();</script></html>"""
    for token, text in [("__CARDS__",cards),("__BLOCKS__",blocks),("__CHECKS__",check_table),
                        ("__DATA__",json.dumps(explorer,separators=(",",":")))]:
        document=document.replace(token,text)
    (out/"index.html").write_text(document)
    for figure in pages:
        plt.close(figure)
    print(f"Figures and report: {out}; checks {status}")
    return 0 if not failed else 1


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: plot_stage01.py RUN_DIRECTORY")
    raise SystemExit(main(Path(sys.argv[1])))
