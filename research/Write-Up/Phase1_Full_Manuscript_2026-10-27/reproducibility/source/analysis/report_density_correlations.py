#!/usr/bin/env python3
"""Render the static density-correlation diagnostic without altering numerical data.

The renderer reads results.json, controls.json, and referenced NPZ profiles.  It
never fits an exponent or changes a numerical acceptance decision.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import html
import json
from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np


COLORS = ["#264653", "#2a9d8f", "#e9c46a", "#f4a261", "#c8553d"]
KINDS = ["topological", "centers_sigma4", "centers_sigma8", "centers_sigma16"]
KIND_LABELS = {"topological": "Bond topological density", "centers_sigma4": r"Centers, $\sigma=4$", "centers_sigma8": r"Centers, $\sigma=8$", "centers_sigma16": r"Centers, $\sigma=16$"}
FILES = [
    "01_analytic_and_numerical_controls",
    "02_multisoliton_density_correlations",
    "03_recurrence_and_decay_test",
    "04_fixed_spacing_repetition",
    "05_smoothing_sensitivity",
    "06_near_onset_size_comparison",
]


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def normalize_center_review(record):
    """Map the two preserved review schemas to a display-only view.

    Neither JSON input is rewritten.  The original exploratory review and the
    standalone reproducible audit name the same measured quantities differently.
    """
    if "original_center_deviation_rms" in record:
        return {**record, "record_schema": "legacy_center_review"}
    if "original_center_rms" in record:
        return {
            "record_schema": "independent_interpolation_control",
            "original_center_deviation_rms": record["original_center_rms"],
            "fourier_center_deviation_rms": record["control_center_rms"],
            "fourier_reconstruction_max_error": record["lattice_reconstruction_max_error"],
            "linear_sigma16": {"low1pair": record["original_sigma16"]["low_1_pair"]},
            "fourier_sigma16": {"low1pair": record["control_sigma16"]["low_1_pair"]},
        }
    raise ValueError("Unrecognized center-review JSON schema")


def load_profile(out, sector):
    p = Path(sector["profile_path"])
    if not p.is_absolute():
        p = out / p
    with np.load(p, allow_pickle=False) as data:
        return {k: data[k].copy() for k in data.files}


def corr_array(profile, kind):
    return profile["topological_c" if kind == "topological" else kind.replace("centers_", "center_c_")]


def power_array(profile, kind):
    return profile["topological_power" if kind == "topological" else kind.replace("centers_", "center_power_")]


def density_array(profile, kind):
    return profile["rho" if kind == "topological" else kind.replace("centers_", "center_density_")]


def style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.titlesize": 11, "axes.labelsize": 10,
        "figure.titlesize": 15, "legend.fontsize": 8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": True, "grid.alpha": .18, "grid.linewidth": .6,
        "savefig.facecolor": "white", "svg.fonttype": "none",
        "pdf.fonttype": 42,
    })


def axes_grid(title, subtitle, rows=2, cols=2, size=(12.2, 8.5)):
    fig, axs = plt.subplots(rows, cols, figsize=size, squeeze=False)
    fig.suptitle(title, y=.977, fontweight="bold")
    fig.text(.5, .935, subtitle, ha="center", fontsize=10, color="#555555")
    fig.subplots_adjust(left=.08, right=.97, bottom=.10, top=.86, wspace=.28, hspace=.42)
    return fig, axs


def label(ax, title, x, y):
    ax.set_title(title, loc="left", fontweight="bold")
    ax.set_xlabel(x)
    ax.set_ylabel(y)


def save_fig(fig, out, name):
    paths = {}
    for ext in ("png", "pdf", "svg"):
        p = out / "figures" / f"{name}.{ext}"
        fig.savefig(p, dpi=190, metadata={"Creator": "FK static-density correlation report"} if ext == "pdf" else None)
        paths[ext] = str(p.relative_to(out))
    return paths


def controls_figure(data, controls, out):
    fig, aa = axes_grid("1 | Analytic controls and numerical identities", "Tests of the observable and FFT convention precede physical interpretation")
    examples = {row["name"]: row for row in controls["examples"]}
    saved = {}
    for name, row in examples.items():
        with np.load(out / row["profile_path"], allow_pickle=False) as raw:
            saved[name] = {key: raw[key].copy() for key in raw.files}
    n = len(saved["sinusoid"]["rho"])
    mode = 8
    x = np.arange(n)
    field = saved["sinusoid"]["rho"] - np.mean(saved["sinusoid"]["rho"])
    c = saved["sinusoid"]["c"]
    expected = .02 * np.cos(2 * np.pi * mode * x / n)
    aa[0, 0].plot(x[:n//2+1], expected[:n//2+1]/.02, color=COLORS[0], lw=2, label="Analytic cosine")
    aa[0, 0].plot(x[:n//2+1:3], c[:n//2+1:3]/c[0], ".", color=COLORS[4], ms=3, label="Saved FFT control")
    train = saved["periodic_train"]["c"]
    aa[0, 0].plot(x[:n//2+1], train[:n//2+1]/train[0], color=COLORS[1], lw=.8, alpha=.7, label="Periodic center train")
    label(aa[0, 0], "(a) Ordered controls recur without decay", "Lag r (sites)", "C(r)/C(0)")
    aa[0, 0].legend(loc="upper right")
    direct = np.array([np.mean(field * np.roll(field, -r)) for r in x])
    damp = saved["damped_covariance"]["c"]
    rr = np.arange(len(damp)//2+1)
    ell = float(examples["damped_covariance"]["expected_decay_length"])
    aa[0, 1].plot(rr, damp[:len(rr)]/damp[0], color=COLORS[0], lw=.8, label="Synthetic damped covariance")
    aa[0, 1].plot(rr, np.exp(-rr/ell), color=COLORS[4], lw=1.5, ls="--", label=f"Envelope scale {ell:g}")
    aa[0, 1].plot(rr, -np.exp(-rr/ell), color=COLORS[4], lw=1.5, ls="--")
    aa[0, 1].set_xlim(0, 1200)
    candidate = examples["damped_covariance"]["diagnostic"].get("candidate_decay_length")
    if candidate is not None:
        aa[0, 1].text(.97,.06,f"Recovered scale: {float(candidate):.2f}",ha="right",transform=aa[0,1].transAxes,fontsize=8)
    label(aa[0, 1], "(b) A controlled decaying envelope is detected", "Lag r (sites)", "C(r)/C(0)")
    aa[0, 1].legend(fontsize=8)
    aa[1, 0].plot(x, abs(c-direct), lw=1, color=COLORS[1], label="Saved FFT minus direct average")
    aa[1, 0].plot(x, abs(c-expected), lw=1, color=COLORS[4], label="Saved FFT minus analytic cosine")
    label(aa[1, 0], "(c) Independent direct-sum validation", "Lag r (sites)", "Absolute error")
    aa[1, 0].ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    aa[1, 0].legend()
    groups = Counter()
    passed = Counter()
    for check in data.get("checks", []):
        name = str(check.get("name", "unnamed"))
        cat = "Control" if any(t in name.lower() for t in ("analytic", "uniform", "direct", "control")) else "Identity / production"
        groups[cat] += 1
        passed[cat] += bool(check.get("passed", False))
    aa[1, 1].axis("off")
    aa[1, 1].text(0, 1, f"Recorded checks: {sum(passed.values())}/{sum(groups.values())} passed\n\n" +
        "Locked j = 0 reference\n" +
        "Uniform equilibrium: ρᵢ = 0 and Cρ(r) = 0.\n" +
        "There is no normalized density correlation\n" +
        "to fit in this deterministic state.\n\n" +
        "Mean subtraction enforces:\n" +
        "Σᵣ Cρ(r) = 0 and Sρ(0) = 0.\n\n" +
        "A standard second-moment estimator\n" +
        "using S(0)/S(kmin) is unavailable.", va="top", fontsize=10, linespacing=1.4)
    fig.text(.08, .035, "All displayed controls are saved numerical inputs. The damped covariance is synthetic, rather than an FK equilibrium.", fontsize=8, color="#555555")
    return fig


def representative(sectors):
    positive = [s for s in sectors if int(s["j"]) > 1 and (s.get("on_nominal_hull") or s.get("critical_overlap"))]
    n = max(int(s["N"]) for s in positive)
    choices = [s for s in positive if int(s["N"]) == n]
    return min(choices, key=lambda s: abs(float(s["d"]) - 128.0))


def profile_figure(data, out):
    s = representative(data["sectors"])
    p = load_profile(out, s)
    n = int(s["N"]); x = np.arange(n); half = n//2+1
    fig, aa = axes_grid("2 | Density correlations of a relaxed soliton lattice", f"N = {n}, j = {s['j']}, mean spacing N/j = {float(s['d']):g} sites; g = 10⁻⁴")
    aa[0, 0].plot(x, p["rho"], color=COLORS[0], lw=1)
    aa[0, 0].axhline(float(s["s"]), color="#777777", lw=1, ls="--", label="Mean density j/N")
    label(aa[0, 0], "(a) Local topological density", "Particle index i", r"$\rho_i=u_{i+1}-u_i$")
    aa[0, 0].legend()
    for kind, color in zip(KINDS, COLORS):
        cc = corr_array(p, kind)
        if cc[0] > 0:
            aa[0, 1].plot(x[:half], cc[:half]/cc[0], lw=1.1, color=color, label=KIND_LABELS[kind])
    aa[0, 1].axhline(0, color="black", lw=.6)
    label(aa[0, 1], "(b) Oscillations recur throughout the chain", "Lag r (sites)", "C(r)/C(0)")
    aa[0, 1].legend(ncol=2, loc="upper right")
    for kind, color in zip(KINDS, COLORS):
        cc = corr_array(p, kind)
        if cc[0] > 0:
            aa[1, 0].plot(x[:half]/float(s["d"]), cc[:half]/cc[0], color=color, lw=1.1)
    aa[1, 0].set_xlim(0, min(3.5, n/(2*float(s["d"]))))
    label(aa[1, 0], "(c) Correlation period follows defect spacing", "Lag r / (N/j)", "C(r)/C(0)")
    for kind, color in zip(KINDS, COLORS):
        power = power_array(p, kind)
        if power.sum() > 0:
            aa[1, 1].semilogy(np.arange(1, half), np.maximum(power[1:half]/power.sum(), 1e-19), color=color, lw=1, label=KIND_LABELS[kind])
    aa[1, 1].axvline(int(s["j"]), color="#777777", ls="--", lw=.8)
    aa[1, 1].set_xlim(0, min(n//2, 8*int(s["j"])))
    aa[1, 1].set_ylim(1e-16, 1)
    label(aa[1, 1], "(d) Discrete harmonics of ordered density", "Fourier index k", "Power / total variance")
    fig.text(.08, .035, "Spatial averages of one minimized configuration; no thermal or quantum fluctuation ensemble is sampled.", fontsize=8, color="#555555")
    return fig


def recurrence_figure(data):
    fig, aa = axes_grid("3 | Recurrence peaks test the existence of a decay length", "An exponent is identifiable only after a reproducible decaying envelope is established")
    byid = {str(s["id"]): s for s in data["sectors"]}
    rows = data.get("recurrence_rows", [])
    for kind, color in zip(("topological", "centers_sigma8"), (COLORS[0], COLORS[3])):
        rr = [r for r in rows if r["kind"] == kind and str(r["sector_id"]) in byid and (byid[str(r["sector_id"])].get("on_nominal_hull") or byid[str(r["sector_id"])].get("critical_overlap"))]
        ax = aa[0, 0] if kind == "topological" else aa[0, 1]
        for r in rr:
            s = byid[str(r["sector_id"])]
            ax.scatter(float(r["r"])/float(s["N"]), float(r["amplitude"]), s=10, color=color, alpha=.25, rasterized=True)
        ax.axhline(1, color="black", ls="--", lw=.8)
        ax.set_ylim(-.05, 1.08)
        label(ax, "(a) Topological recurrence" if kind == "topological" else "(b) Smoothed-center recurrence, σ = 8", "Peak position r/N", "Normalized recurrence peak")
    corrs = data["correlations"]
    statuses = Counter(str(c.get("decay_status", "unspecified")) for c in corrs)
    keys = sorted(statuses)
    aa[1, 0].barh(range(len(keys)), [statuses[k] for k in keys], color=COLORS[1])
    short = {"candidate_decay_requires_cross_checks":"Candidate decay", "too_few_recurrences":"Too few peaks", "zero_variance":"Zero variance", "no_resolved_decay":"No resolved decay", "no_stable_exponential_envelope":"No stable envelope", "nonpositive_peak_envelope":"Nonpositive peaks"}
    aa[1, 0].set_yticks(range(len(keys)), [short.get(k,k.replace("_", " ")) for k in keys], fontsize=8)
    pos = aa[1, 0].get_position()
    aa[1, 0].set_position([.14, pos.y0, pos.x1-.14, pos.height])
    label(aa[1, 0], "(c) Diagnostic decisions: full state library", "Observable / state combinations", "")
    aa[1, 1].axis("off")
    text = ("Acceptance logic\n\n"
            "Persistent recurrence peaks identify spatial\n"
            "order, rather than a decaying envelope.\n\n"
            "Too few independent peaks leave a decay\n"
            "length unidentifiable.\n\n"
            "No fitted ν is reported when this gate fails.\n"
            "A forced exponential fit would turn chain\n"
            "length or smoothing width into a false scale.")
    aa[1, 1].text(0, 1, text, va="top", fontsize=10.5, linespacing=1.5)
    fig.text(.08, .035, "Peaks: nominal-envelope or critical-window states. Status counts: full library, including locked controls. Overlap is intentional.", fontsize=8, color="#555555")
    return fig


def repetition_figure(data, out):
    wanted = [(128,1), (256,2), (512,4), (1024,8), (2048,16)]
    sectors = {(int(s["N"]), int(s["j"])): s for s in data["sectors"]}
    missing = [key for key in wanted if key not in sectors]
    if missing:
        raise ValueError(f"Matched-spacing figure requires sectors {missing}")
    fig, aa = axes_grid("4 | Fixed spacing separates repetition from critical scaling", "N/j = 128 sites in every curve; this is a geometric control, not a critical data collapse")
    maxdev = []; ns = []
    ref_c = None
    for (n,j), color in zip(wanted, COLORS):
        s = sectors[n,j]; p = load_profile(out, s)
        c = p["topological_c"] / p["topological_c"][0]
        d = 128; r = np.arange(n)
        aa[0, 0].plot(r[:n//2+1]/n, c[:n//2+1], color=color, lw=1, label=f"N={n}, j={j}")
        aa[0, 1].plot(r[:min(n,257)]/d, c[:min(n,257)], color=color, lw=1.3, alpha=.8)
        pp = p["topological_power"]
        k = np.arange(1, n//2+1)
        aa[1, 0].semilogy(k/j, np.maximum(pp[k]/pp.sum(),1e-19), ".", color=color, ms=3)
        if ref_c is None:
            ref_c = c[:128]
        maxdev.append(float(np.max(np.abs(c[:128] - ref_c))))
        ns.append(n)
    label(aa[0, 0], "(a) Recurrence count grows with system size", "Lag r/N", "C(r)/C(0)")
    aa[0, 0].legend(ncol=2)
    label(aa[0, 1], "(b) The local period is unchanged", "Lag r/128", "C(r)/C(0)")
    label(aa[1, 0], "(c) Fourier harmonics track the imposed spacing", "Fourier index k/j", "Power / total variance")
    aa[1, 0].set_xlim(0,8); aa[1, 0].set_ylim(1e-16,1)
    aa[1, 1].plot(ns, maxdev, "o-", color=COLORS[1])
    aa[1, 1].set_xscale("log",base=2)
    aa[1, 1].set_xticks(ns, [str(n) for n in ns])
    aa[1, 1].ticklabel_format(axis="y", style="sci",scilimits=(0,0))
    label(aa[1, 1], "(d) One-period correlation differences", "Chain size N", "Maximum normalized-correlation difference")
    fig.text(.08,.035,"Agreement at fixed spacing tests repeated profiles. It supplies neither a diverging decay length nor a value of ν.",fontsize=8,color="#555555")
    return fig


def smoothing_figure(data,out):
    s = representative(data["sectors"]);p=load_profile(out,s);n=int(s["N"])
    fig,aa=axes_grid("5 | Smoothing width changes the short-distance self peak",f"Same soliton centers and same equilibrium state: N = {n}, j = {s['j']}")
    for sigma,color in zip((4,8,16),COLORS[1:4]):
        kind=f"centers_sigma{sigma}"
        den=density_array(p,kind);c=corr_array(p,kind);power=power_array(p,kind)
        aa[0,0].plot(np.arange(n),den,color=color,label=f"σ = {sigma}",lw=1.3)
        r=np.arange(n//2+1)
        aa[0,1].plot(r,c[:len(r)]/c[0],color=color,lw=1.3,label=f"σ = {sigma}")
        aa[1,0].plot(r/sigma,c[:len(r)]/c[0],color=color,lw=1.3)
        k=np.arange(1,n//2+1)
        aa[1,1].semilogy(k,np.maximum(power[k]/power.sum(),1e-19),color=color,lw=1.2)
    aa[0,0].set_xlim(0,min(n,3*float(s["d"])))
    aa[0,0].legend()
    aa[0,1].set_xlim(0,min(n//2,float(s["d"])*1.5));aa[0,1].legend()
    aa[1,0].set_xlim(0,4)
    aa[1,1].set_xlim(0,min(n//2,8*int(s["j"])));aa[1,1].set_ylim(1e-16,1)
    label(aa[0,0],"(a) Gaussian-center density","Particle index i","Smoothed density")
    label(aa[0,1],"(b) Correlation near the origin","Lag r (sites)","C(r)/C(0)")
    label(aa[1,0],"(c) Short-distance width follows the kernel","Lag r/σ","C(r)/C(0)")
    label(aa[1,1],"(d) Smoothing suppresses higher harmonics","Fourier index k","Power / total variance")
    fig.text(.08,.035,"A length that changes with an arbitrary smoothing width is not an independently measured critical correlation length.",fontsize=8,color="#555555")
    return fig


def onset_figure(data):
    fig,aa=axes_grid("6 | Near-onset finite-size response and the lengths we can measure","δ selection reuses exact affine branch comparisons; no new relaxation is performed at each δ")
    rows=data.get("selections",[])
    for n,color in zip(sorted({int(r["N"]) for r in rows}),COLORS):
        rr=sorted([r for r in rows if int(r["N"])==n],key=lambda r:float(r["mu"]))
        mu=np.array([float(r["mu"]) for r in rr]);j=np.array([float(r["nominal_j"]) for r in rr]);den=j/n
        mask=mu>0
        aa[0,0].step(mu[mask],den[mask],where="post",color=color,label=f"N={n}",lw=1.1)
        aa[0,0].fill_between(mu[mask],np.array([float(r["possible_s_min"]) for r in rr])[mask],np.array([float(r["possible_s_max"]) for r in rr])[mask],step="post",color=color,alpha=.13,lw=0)
        finite=mask&(j>0)
        dd=n/j[finite]
        aa[0,1].plot(mu[finite],dd,color=color,lw=1.1,label=f"N={n}")
        amb=np.array([len(r.get("possible_js",[]))>1 for r in rr])
        aa[1,0].plot(mu[mask],np.array([len(r.get("possible_js",[])) for r in rr])[mask],color=color,lw=1.1)
        if np.any(finite):
            aa[1,1].plot(mu[finite],dd/float(data["xi_tail"]),color=color,lw=1.1)
    for ax in aa.flat:
        ax.set_xscale("log")
        ax.set_xticks([1e-18,1e-15,1e-12,1e-9,1e-6,1e-3])
        reference_allowance=float(data["config"].get("reference_delta_c_empirical_allowance",0))
        if reference_allowance>1e-18:
            ax.axvspan(1e-18,reference_allowance,color="#777777",alpha=.10,zorder=-1)
    aa[0,0].legend(ncol=2);aa[0,1].set_yscale("log");aa[1,1].set_yscale("log")
    label(aa[0,0],"(a) Finite-chain density staircase",r"$\mu=\delta-\delta_{\mathrm{ref}}$",r"Nominal selected density $j/N$")
    label(aa[0,1],"(b) Mean spacing from selected winding",r"$\mu$",r"Spacing $d=N/j$ (sites)")
    label(aa[1,0],"(c) Empirically possible competing sectors",r"$\mu$","Number of possible j values")
    label(aa[1,1],"(d) Spacing relative to the fixed tail length",r"$\mu$",r"$d/\xi_{\mathrm{tail}}$")
    fig.text(.08,.035,"δref is a finite-reference entry estimate, not an exact δc. Density bands span empirically possible sectors.",fontsize=8,color="#555555")
    fig.text(.08,.018,"Gray region: μ is within the empirical allowance of δref. It does not include an exact bound on finite-reference bias.",fontsize=8,color="#555555")
    return fig


GUIDE = r"""# Static density correlations: figure guide

This is a diagnostic extension of Stage 3 at g = 10^-4. It reuses minimized, zero-temperature configurations. It tests whether the proposed density correlation contains a measurable decay length before attempting any critical exponent. It does not assume or fit nu = 1/2.

## Observable, boundary condition and FFT normalization

The twisted field satisfies u[i+N] = u[i] + j. The bond density rho[i] = u[i+1] - u[i] includes the twisted last bond, so its sum is j. The bond density itself is periodic. Thus its mean is s = j/N. For x[i] = rho[i] - s, the spatial autocorrelation is C(r) = (1/N) sum_i x[i] x[i+r], with periodic indexing. Our FFT convention is F[k] = sum_i x[i] exp(-2 pi i k i/N), C = inverse_FFT(|F|^2)/N, and P[k] = |F[k]|^2/N^2. Consequently C(0) = sum_k P[k] is the variance, and sum_r C(r) = N P[0] = 0 after mean subtraction. These identities are checked numerically.

This C is the autocorrelation of a deterministic spatial pattern. It is not a connected thermal or quantum ensemble correlation. An ordered soliton lattice can have oscillations of persistent amplitude; their recurrence is physical information, but it does not define an exponentially decaying correlation length. At fixed winding, the zero Fourier component is removed by construction. The usual S(0)/S(k_min) second-moment estimator is therefore unavailable for this observable and ensemble.

All reported lags, spacings and smoothing widths use particle-index units. The index period is N; the physical ring length is b(N+j). A change in coordinate units must be made explicitly rather than mixing the two periods.

## Figure 1: analytic controls and numerical identities

**Physics.** The deliberately ordered cosine has an autocorrelation equal to half a cosine. It shows why oscillatory recurrence is expected for order, rather than evidence for an exponential envelope. The locked equilibrium has zero bond density and zero density variance. Normalizing its C by C(0), or fitting a density correlation length there, is undefined.

**Numerics.** Panel (a) compares the saved FFT cosine control against its analytic formula and an exactly repeating Gaussian center train. Panel (b) is a positive control: a synthetic damped covariance with prescribed envelope scale 400 sites. Its recovered decay scale tests whether the diagnostic can recognize a decay when one is present. This positive-spectrum covariance is synthetic and is not an FK equilibrium. Panel (c) compares the saved cosine FFT against both its analytic formula and an independent direct O(N^2) circular average. Panel (d) summarizes the acceptance-check count and the locked-state limitation. Every numerical check value and tolerance is retained in results.json.

**Reading the figure.** Floating-point differences in panel (c) should remain near roundoff. The ordered controls' persistent maxima are a successful control, rather than a fitted critical length. The damped positive control demonstrates that an absent production-state decay is not merely an inability of the diagnostic to detect envelopes. Panel (d) explains why exact mean subtraction forces the zero mode to vanish, preventing a standard second-moment length from being extracted without changing the observable or ensemble. All displayed control correlations are loaded from saved arrays. The renderer computes only the independent direct and analytic comparisons.

## Figure 2: a relaxed multisoliton state

**Physics.** A representative N = 2048 state is selected with mean spacing near 128 sites. Panel (a) plots the unwrapped-displacement increments, where each localized soliton contributes positive topological density. The dashed line is the imposed mean j/N. Panel (b) compares normalized spatial autocorrelations for the topological density and Gaussian-smoothed soliton-center densities at sigma = 4, 8 and 16 sites. Panel (c) rescales the lag by the measured mean spacing, making repeated soliton separations explicit.

**Algorithm.** Correlations and powers are loaded from the saved profile NPZ, rather than recomputed by the renderer. The positive Fourier indices in panel (d) use P[k]/sum(P). The dashed index is j, the fundamental expected for a regular j-soliton train. Higher harmonics describe the localized shape. Very small powers are floored for display only; no numerical data are modified.

**Interpretation.** A period and a decay length are different quantities. Peaks recurring at d, 2d, 3d and beyond measure the spatial arrangement. Their existence does not establish nu. Smoothing alters short-distance shape and harmonic weights while leaving the defect spacing. A single minimized configuration contains no sampled fluctuation ensemble.

## Figure 3: recurrence and the decay-identifiability gate

**Purpose.** Before reporting xi_corr, we ask whether a reproducible decaying envelope exists. Panels (a) and (b) pool the normalized recurrence-peak amplitudes from states on the nominal energy envelope or overlapping the critical-window selection. The lag is divided by N to expose recurrence across a substantial fraction of the chain. Points from periodic or nearly periodic states overlap by design. The horizontal line at one is the ideal repeated-pattern result. The status count in panel (c) covers the full saved library, including locked controls and sectors outside the nominal envelope.

**Algorithm.** Recurrence positions and amplitudes are taken from recurrence_rows in results.json. The exact diagnostic decisions and counts come from correlations. A state with too few usable recurrence peaks cannot identify a decay rate. A state with persistent recurrence cannot justify a finite envelope length. Both cases prevent a critical-exponent fit, for different reasons. The saved diagnostic module defines all numerical thresholds.

**Interpretation.** A rejected exponential-length fit is an informative result: this observable does not measure the requested length under the present deterministic protocol. It does not establish that every conceivable correlation length is absent or that the quantum exponent is incorrect. A long-range oscillatory pattern can support well-defined density order while the correlation envelope remains unidentifiable from a finite static cell. The report therefore makes no fit to nu when the gate fails.

**The retained candidate exception.** One saved, non-envelope state (N = 512, j = 27) passes the preliminary decay-shape gate only for the broadest center kernel, sigma = 16. Its candidate scale is about 487.84 sites, comparable to the full 512-site box, and its variance is about 4.34e-15. At the identical coordinates, the topological density and sigma = 4 and 8 center densities instead have persistent recurrence. The state is outside the declared critical-window overlap as well as off the nominal equilibrium envelope. Therefore this is not an accepted physical correlation length, and it supplies no exponent. It is retained in the full status count and machine-readable records. Its small variance alone does not prove a roundoff artifact; the decisive issue is the missing cross-observable, cross-size and relevant-window validation.

**Independent center-representation control.** The original centers use piecewise-linear interpolation through half levels. An independent periodic Fourier interpolation of the same saved lattice field, followed by half-level root finding, reduces the RMS deviation from uniform centers from 4.57e-5 to 3.92e-13 sites. With sigma = 16 unchanged, all six recurrence amplitudes become 1.0; the normalized power fraction in the k = ±1 pair falls from 0.1904 to 7.30e-18. The Fourier representation reconstructs the original lattice samples to 6.94e-18. This establishes sensitivity of the candidate to sub-lattice center representation. It does not prove that Fourier interpolation is the uniquely physical center definition. The original arrays and candidate are retained. The measured control is saved in [candidate_center_review.json](../validation/candidate_center_review.json), and its independent audit is in [independent_audit.md](../validation/independent_audit.md).

## Figure 4: the fixed-spacing repetition control

**Construction.** The five states have (N,j) = (128,1), (256,2), (512,4), (1024,8), and (2048,16). Every state has N/j = 128. Increasing N therefore adds repeated density structure at the same mean spacing. This control separates a genuine local length from a feature that merely grows with the observation box.

**Panels.** In (a), plotting against r/N shows more recurrences as more solitons fit in the chain. In (b), plotting against r/128 instead exposes the common local period. Panel (c) expresses Fourier index as k/j; ordered harmonics lie near integer multiples regardless of N. Panel (d) reports the largest difference over the first 128 lags between normalized correlations and the N = 128 reference. It quantifies agreement without imposing identical profiles.

**Interpretation.** This overlap is expected from fixed-spacing periodic repetition. It is not a critical finite-size collapse and supplies neither beta nor nu. Small discrepancies can arise from independently minimized coordinates and lattice registration. Agreement nevertheless validates the boundary conventions, FFT normalization, period indexing, and the distinction between number of repetitions and local structural length. The states are not selected by requiring identical mismatch delta.

## Figure 5: dependence on arbitrary smoothing width

**Physics.** A Gaussian density constructed from soliton centers has a short-distance self peak. Its width depends on the chosen kernel. Panel (a) compares three smoothing widths at exactly the same centers and equilibrium state. Panel (b) shows the resulting normalized autocorrelation near the origin. Panel (c) rescales the lag by sigma: any overlap of the central peaks highlights kernel control of that apparent scale.

**Numerics.** Center densities, correlations and powers are read from the same saved NPZ as Figure 2. Panel (d) shows the corresponding Fourier spectrum; broader smoothing suppresses high harmonics. The kernel is periodic on the chain, its normalization and mean are checked, and smoothing never changes the winding sector.

**Interpretation.** A central-peak width must survive reasonable observable choices before it can be assigned physical significance. A fitted length proportional to sigma would measure the analysis kernel, rather than a critical correlation length. The long-distance recurrence period can remain physically meaningful even when the local peak width is chosen by the analyst. Comparing three widths is therefore a necessary sensitivity check, not an opportunity to select whichever width gives a preferred exponent.

## Figure 6: near-onset size comparison

**Construction.** The equilibrium energy in a saved winding sector is E_Nj(delta) = C_Nj - delta j + N delta^2/2. The common quadratic term cancels in sector selection. Each plotted mismatch is therefore evaluated by inexpensive line comparisons using saved energies; no new relaxation is needed at every point. At fixed winding the mismatch does not change the profile or Hessian. Finer delta samples relabel the same stored states; they are not additional independent configurations. The horizontal coordinate is mu = delta - delta_ref, where delta_ref is a finite-reference threshold estimate. It is not an independently exact thermodynamic delta_c.

**Panels.** Panel (a) shows the nominal finite-chain density staircase, with translucent bands spanning empirically possible densities. Panel (b) converts positive selected densities into d = N/j. Panel (c) counts sectors that remain possible under saved empirical energy allowances. Panel (d) divides spacing by the fixed, analytically determined locked-state tail length xi_tail = 1/acosh(1 + 2 pi^2 g). Zero-winding rows have no finite soliton spacing and are excluded from panels (b) and (d). The gray strip marks positive mu values smaller than the empirical energy allowance on delta_ref. This is not an exact bound on finite-reference bias.

**Interpretation.** Winding quantization produces finite steps. Near-degenerate branch energies produce additional selection uncertainty, which is shown rather than suppressed. The mean spacing is algebraically 1/s, so its growth does not independently establish a correlation exponent. The tail length remains fixed because g is fixed. A power-law collapse is not performed: the prerequisite density-envelope decay length was not assumed, and the displayed delta_ref has finite-reference and energy-resolution limitations.

## What this diagnostic can establish

The experiment validates static density observables, boundary and FFT conventions, recurrence of soliton order, and sensitivity to smoothing. It can determine whether a decay length is identifiable in these configurations. Failure to identify such a length is not a measurement of nu = 0, infinity or 1/2. The quantum Pokrovsky–Talapov commensurate-side correlation length belongs to a different fluctuation problem. A future test of that value must first match the model, observable, ensemble and limiting procedure.

## Files and reproducibility

The numerical inputs are results.json, controls.json and profile NPZ files. Six figures are supplied in PNG, PDF and SVG. The renderer records hashes of its direct inputs and generated artifacts in report_manifest.json. The report contains a copy of the recorded acceptance-check overview and the numerical source-provenance summary. It never changes source configurations, branch energies, correlation data or acceptance decisions.

## Primary-source context

- Chepiga and Mila, quantum Pokrovsky–Talapov correlation exponent, Section III, subsection 2 (PDF page 5): https://arxiv.org/pdf/2101.00999#page=5
- Kasper et al., classical mean-field logarithmic onset, Appendix A, Eqs. A21–A23: https://pure.uva.nl/ws/files/55334729/PhysRevB.101.224102.pdf
- Carminati et al., convexity context for the classical equilibrium ensemble: https://arxiv.org/pdf/2003.01402

The numerical diagnostic is not a test of quantum fluctuation correlations. The cited literature is used to identify the relevant distinctions, rather than to fix a target exponent in the analysis.
"""


def text_page(pdf, title, paragraphs, footer, fontsize=11):
    fig=plt.figure(figsize=(8.27,11.69))
    fig.text(.09,.94,title,fontsize=18,weight="bold",va="top",color=COLORS[0])
    yy=.87
    for item in paragraphs:
        if isinstance(item, tuple):
            heading,body=item
            fig.text(.09,yy,heading,fontsize=12,weight="bold",va="top",color=COLORS[0]);yy-=.035
        else:
            body=item
        lines=textwrap.wrap(body,width=88 if fontsize<=11 else 80,break_long_words=False,replace_whitespace=False)
        fig.text(.09,yy,"\n".join(lines),fontsize=fontsize,va="top",linespacing=1.6)
        yy-=len(lines)*.0205+.032
    if yy<.07:
        raise ValueError(f"Text page overflows: {title}, bottom {yy}")
    fig.text(.09,.04,footer,fontsize=8,color="#666666")
    pdf.savefig(fig);plt.close(fig)


def build_report(out):
    out=Path(out).resolve();data=json.loads((out/"results.json").read_text())
    controls_path=out/"controls.json"
    controls=json.loads(controls_path.read_text()) if controls_path.exists() else {}
    style();(out/"figures").mkdir(exist_ok=True);(out/"report").mkdir(exist_ok=True)
    builders=[lambda:controls_figure(data,controls,out),lambda:profile_figure(data,out),lambda:recurrence_figure(data),lambda:repetition_figure(data,out),lambda:smoothing_figure(data,out),lambda:onset_figure(data)]
    figures=[];assets=[]
    for name,builder in zip(FILES,builders):
        fig=builder();figures.append(fig);assets.append(save_fig(fig,out,name))
    (out/"report"/"FIGURE_GUIDE.md").write_text(GUIDE)
    checks=data.get("checks",[]);npassed=sum(bool(c.get("passed",False)) for c in checks)
    corr_counts=Counter(c.get("decay_status","unspecified") for c in data["correlations"])
    nsectors=len(data["sectors"]);ncor=len(data["correlations"])
    npositive=sum(int(s["j"])>0 for s in data["sectors"])
    footer="FK chain | Static density-correlation diagnostic | Existing Stage 3 equilibria | 22 October 2026"
    report=out/"report"/"DENSITY_CORRELATIONS_REPORT.pdf"
    with PdfPages(report,metadata={"Title":"Static density correlations and the identifiability of nu","Author":"FK chain numerical research","Subject":"Classical zero-temperature density correlations; no predetermined exponent"}) as pdf:
        text_page(pdf,"Static density correlations\nand the identifiability of ν",[
            ("Research question","Do the saved classical zero-temperature FK equilibria provide a density-correlation decay length that can test the literature value ν = 1/2?"),
            ("Scope",f"The diagnostic reuses {nsectors} configurations ({npositive} positive-winding and {nsectors-npositive} locked controls) at g = 10^-4, spanning chain sizes {', '.join(str(n) for n in sorted({int(s['N']) for s in data['sectors']}))}. Each state is examined using bond topological density and Gaussian-smoothed soliton-center densities. There are {ncor} observable/state combinations."),
            ("Decision rule","First establish a decaying envelope that survives chain-size and smoothing checks. Only then fit a divergence and compare candidate exponents. A target value is never inserted to make a collapse look successful."),
            ("Acceptance checks",f"{npassed} of {len(checks)} recorded numerical checks passed. This report reads the numerical acceptance decisions; it does not change or replace them."),
            ("Interpretation","Persistent periodic recurrence describes static order. It is distinct from decay of a connected thermal or quantum correlation. Failure to identify a decay length here does not refute the quantum Pokrovsky–Talapov exponent."),
        ],footer)
        text_page(pdf,"Observable and boundary conventions",[
            ("Twisted field; periodic bond density","The displacement satisfies u[i+N] = u[i] + j. Including that twist in the final bond gives rho[i] = u[i+1] - u[i], sum(rho) = j and mean density s = j/N. The density is periodic even though the unwrapped field has a twist."),
            ("Spatial average","With x[i] = rho[i] - s, C(r) = sum_i x[i] x[i+r]/N. This average is taken over sites of one minimized configuration. It does not sample fluctuating configurations or an ensemble of soliton positions."),
            ("FFT and power","F[k] = sum_i x[i] exp(-2 pi i k i/N); C = inverse_FFT(|F|^2)/N; P[k] = |F[k]|^2/N^2. Parseval gives C(0) = sum(P). Mean subtraction makes sum_r C(r) = N P[0] = 0. These identities are checked."),
            ("Which length?","The soliton-tail length, mean soliton spacing and a correlation-envelope decay length are different quantities. At fixed positive g the tail length remains finite. The spacing d = N/j grows when density vanishes. A separate decay length needs its own operational measurement."),
            ("Forbidden shortcut","Because P[0] is removed, the usual S(0)/S(k_min) second-moment correlation length is not available for this fixed-winding, mean-subtracted density. Normalizing the locked j = 0 state also fails because its variance is zero."),
        ],footer)
        for fig in figures:
            pdf.savefig(fig)
        text_page(pdf,"Numerical result and interpretation",[
            ("Recorded diagnostic outcomes", "; ".join(f"{k.replace('_',' ')}: {v}" for k,v in sorted(corr_counts.items()))+"."),
            ("Why recurrence matters","A regular soliton lattice has density peaks spaced by d. Its spatial correlation repeats at d, 2d and later multiples. Persistent recurrence can extend across the full periodic cell without providing a finite exponential envelope. Fitting the first fall from r = 0 would primarily measure a soliton shape or smoothing kernel."),
            ("Finite systems","A state with only one or very few solitons provides too few independent recurrences for a reliable envelope fit. Increasing N at fixed d adds more repetitions. That experiment is a useful validation control but is not a critical collapse."),
            ("Decision on ν","No value of ν is inferred when the decay-identifiability gate fails. In particular, the results must not be reported as ν = 0, ν = infinity, or a confirmation or rejection of ν = 1/2. The defensible result concerns what this observable can measure under this protocol."),
            ("Useful additions","The calculation supplies validated correlation and spectral data, an explicit smoothing test, recurrence tables, near-onset branch selections and a reproducible explanation of why an exponent fit may be unjustified."),
        ],footer)
        candidates=[c for c in data["correlations"] if c.get("candidate_decay_length") is not None]
        if candidates:
            candidate=candidates[0]
            sid=candidate["sector_id"]
            review_path=out/"validation"/"candidate_center_review.json"
            review=normalize_center_review(json.loads(review_path.read_text()))
            text_page(pdf,"The retained candidate exception",[
                ("Preliminary candidate",f"{sid}, observable {candidate['kind']}: candidate decay scale = {float(candidate['candidate_decay_length']):.6g} sites; variance = {float(candidate['variance']):.6g}. The same state has N = {candidate['N']} and j = {candidate['j']}. A preliminary shape test is not acceptance of a physical correlation length."),
                ("Cross-observable comparison","The topological density and sigma = 4 and 8 center densities have persistent recurrence. Only sigma = 16 produces the preliminary candidate, with a scale comparable to the full periodic box. This state is off the nominal equilibrium envelope and outside the declared critical-window overlap."),
                ("Independent representation control",f"Fourier interpolation of the same lattice field, followed by half-level root finding, reduces the RMS deviation from uniform centers from {float(review['original_center_deviation_rms']):.3g} to {float(review['fourier_center_deviation_rms']):.3g} sites. Keeping sigma = 16, all six recurrence amplitudes become 1.0. The k = ±1 power-pair fraction falls from {float(review['linear_sigma16']['low1pair']):.4g} to {float(review['fourier_sigma16']['low1pair']):.3g}. The lattice reconstruction error is {float(review['fourier_reconstruction_max_error']):.3g}."),
                ("Decision and limit","This demonstrates center-representation sensitivity, rather than a validated correlation length. It does not prove that Fourier interpolation is the uniquely physical center definition. The original candidate and arrays are retained, and no exponent is extracted. The review JSON and independent audit contain the repeatable control and its limits."),
            ],footer)
        text_page(pdf,"Relation to the literature",[
            ("Quantum result","Chepiga and Mila discuss ν = 1/2 for the commensurate-side spatial correlation length at a one-dimensional quantum Pokrovsky–Talapov transition (Section III, subsection 2, PDF page 5). Quantum fluctuations are part of that problem. Our deterministic classical minimization does not contain them."),
            ("Classical dilute benchmark","For exponentially weak classical soliton repulsion, the density can vanish approximately as 1/[xi_tail log(A/mu)], with further logarithmic corrections. Thus d = 1/s can grow logarithmically. Its divergence does not justify inserting ν = 1/2 into a conventional power-law collapse."),
            ("Continuity and scaling","Convexity-based continuity of the density response does not by itself establish an ordinary critical power law. The model mapping and assumptions were documented in Stage 3. The mathematical beta-function is unrelated to a fitted density exponent beta."),
            ("Primary sources","Chepiga and Mila: arxiv.org/pdf/2101.00999, Section III, subsection 2, PDF page 5. Kasper et al.: Phys. Rev. B 101, 224102, Appendix A, Eqs. A21–A23. Carminati et al.: arxiv.org/pdf/2003.01402, Section 2. The accompanying theory note gives fuller source context."),
            ("A future measurement","Testing a literature exponent requires matching the model, ensemble, correlation observable and limiting procedure. A thermal or quantum connected correlation, or an explicitly specified linear-response observable, would be a distinct experiment and should be designed as such."),
        ],footer)
        text_page(pdf,"Reproducibility and limitations",[
            ("Inputs","results.json contains the experiment configuration, state index, correlations, recurrence peaks, mismatch selections, checks and source hashes. Profile NPZ files preserve the field, bond density, smoothed center densities, correlations and Fourier powers. controls.json retains independent controls."),
            ("Rendering","This renderer reads saved arrays and numerical decisions. Display-only floors in logarithmic power plots do not alter the stored powers. Its independent analytic and direct-sum comparisons validate saved control correlations. Six figures are supplied as PNG, vector PDF and SVG, with a detailed Markdown guide and offline HTML gallery."),
            ("Provenance","report_manifest.json records direct-input and generated-artifact hashes. The source hashes in results.json identify the numerical inputs. The report source is separately hash-recorded. Original Stage 3 configurations, energies and acceptance decisions are unchanged by this report."),
            ("Limits","A static spatial autocorrelation is not an ensemble covariance. The smoothing width is arbitrary, fixed winding removes the zero mode, and a finite reference threshold is not an exact delta_c. Saved empirical energy allowances can leave multiple selected sectors possible near onset."),
            ("Use in a paper","Report the observable and diagnostic outcomes, rather than claiming measurement of an unavailable exponent. The plots support a statement about ordered static density and decay identifiability in these cells. They do not settle thermal or quantum correlation exponents or a bulk phason gap."),
        ],footer)
        source_lines=[("Numerical source fingerprints",json.dumps(data.get("source_hashes",{}),sort_keys=True))]
        # Long hash lists are recorded verbatim in JSON, not squeezed into a PDF.
        text_page(pdf,"Recorded numerical configuration",[
            ("Configuration",json.dumps(data.get("config",{}),sort_keys=True)),
            ("Tail length",f"xi_tail = {float(data['xi_tail']):.12g} sites, from 1/acosh(1 + 2 pi^2 g). This value is held fixed throughout the mismatch scan at fixed g."),
            ("Coverage",f"{nsectors} profiles ({npositive} positive-winding and {nsectors-npositive} locked controls) and {ncor} observable/state combinations. {len(data.get('recurrence_rows',[]))} recurrence-peak records. {len(data.get('selections',[]))} mismatch/size selection rows."),
            ("Full machine-readable records","The exact numerical source hashes, all diagnostic thresholds, each recorded check and every mismatch-selection candidate list remain available in results.json and the referenced tables. The full values are not rounded or transcribed into this page."),
            ("Report input fingerprint",f"SHA-256(results.json) = {sha256(out/'results.json')}"),
        ],footer,fontsize=10)
    for fig in figures:
        plt.close(fig)
    title="Static density correlations: visual review"
    cards=[]
    titles=["Analytic and numerical controls","Multisoliton density correlations","Recurrence and decay test","Fixed-spacing repetition control","Smoothing sensitivity","Near-onset size comparison"]
    for title_i,asset in zip(titles,assets):
        cards.append(f'<article><h2>{html.escape(title_i)}</h2><a href="../{asset["png"]}"><img src="../{asset["png"]}" alt="{html.escape(title_i)}"></a><p><a href="../{asset["pdf"]}">PDF</a> · <a href="../{asset["svg"]}">SVG</a> · <a href="../{asset["png"]}">PNG</a></p></article>')
    (out/"report"/"GALLERY.html").write_text('<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'+title+'</title><style>body{font:16px/1.6 system-ui,sans-serif;background:#f4f5f5;color:#18363b;max-width:1250px;margin:auto;padding:28px}article{background:white;padding:20px;margin:25px 0;border-radius:8px}img{width:100%;height:auto}a{color:#17675e}p{max-width:950px}h1{line-height:1.2}</style><h1>'+title+'</h1><p>Classical, zero-temperature Stage 3 equilibria at g = 10⁻⁴. The experiment tests whether a density-correlation decay length is identifiable before fitting ν. Static recurrence is distinct from a connected thermal or quantum correlation.</p><p><a href="DENSITY_CORRELATIONS_REPORT.pdf">Read the report</a> · <a href="FIGURE_GUIDE.md">Detailed figure guide</a> · <a href="THEORY_AND_LITERATURE.md">Theory and literature</a> · <a href="../validation/independent_audit.md">Independent audit</a> · <a href="../validation/candidate_center_review.json">Center sensitivity control</a> · <a href="../results.json">Numerical records</a></p>'+''.join(cards)+'</html>')
    manifest={"schema":"fk-density-report-v1","results_sha256":sha256(out/"results.json"),"renderer_sha256":sha256(__file__),"checks_passed":npassed,"checks_total":len(checks),"figures":assets,"artifacts":{}}
    if controls_path.exists():manifest["controls_sha256"]=sha256(controls_path)
    manifest["validation_inputs"]={}
    for name in ("candidate_center_review.json","independent_audit.md"):
        path=out/"validation"/name
        if path.exists():manifest["validation_inputs"][str(path.relative_to(out))]=sha256(path)
    review_path=out/"validation"/"candidate_center_review.json"
    if review_path.exists():manifest["center_review_schema"]=normalize_center_review(json.loads(review_path.read_text()))["record_schema"]
    manifest["input_profiles"]={}
    for record in data["sectors"]+controls.get("examples",[]):
        path=Path(record["profile_path"])
        if not path.is_absolute():path=out/path
        manifest["input_profiles"][str(path.relative_to(out))]=sha256(path)
    for folder in (out/"figures",out/"report"):
        for path in sorted(folder.iterdir()):
            if path.is_file() and path.name!="report_manifest.json":manifest["artifacts"][str(path.relative_to(out))]=sha256(path)
    (out/"report"/"report_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    return manifest


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    m=build_report(args.out)
    print(json.dumps({"figures":len(m["figures"]),"checks_passed":m["checks_passed"],"checks_total":m["checks_total"],"artifact_count":len(m["artifacts"])}))
