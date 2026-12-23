#!/usr/bin/env python3
"""Reformat accepted plot data for the EPL Letter; no new simulation."""
from pathlib import Path
import csv
import hashlib
import json
import shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent
OLD = Path("/mnt/c/Smectic-A-Soliton/Write-Up/Phase1_Full_Manuscript_2026-10-27")
PACKAGED = (ROOT.parent / "main.tex").is_file()
PROJECT = ROOT.parent if PACKAGED else ROOT / "working"
OUT = PROJECT / "figures"
DATA = PROJECT / "evidence/figure_data"
OUT.mkdir(parents=True, exist_ok=True)
DATA.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE = "#0072B2", "#D55E00"
COLORS = [BLUE, "#009E73", "#CC79A7", ORANGE]
manifest = {}
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.5, "axes.labelsize": 9.5,
    "axes.titlesize": 10, "legend.fontsize": 8.2,
    "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
    "mathtext.fontset": "stix", "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.linewidth": .7, "lines.linewidth": 1.4, "savefig.facecolor": "white",
})


def read(name):
    source = DATA / name if PACKAGED else OLD / "figures/data" / name
    if source.resolve() != (DATA / name).resolve():
        shutil.copyfile(source, DATA / name)
    with source.open() as stream:
        rows = list(csv.DictReader(stream))
    manifest[name] = {"source": str(source),
                      "sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                      "rows": len(rows)}
    return rows


def select(rows, key, value):
    return [row for row in rows if float(row[key]) == value]


def values(rows, key):
    return np.array([float(row[key]) for row in rows])


def panel(ax, label):
    ax.text(-.13, 1.045, f"({label})", transform=ax.transAxes,
            fontweight="bold", fontsize=11, va="bottom")
    ax.tick_params(direction="out", length=3)
    ax.spines[["top", "right"]].set_visible(False)


def save(fig, name, inputs):
    for extension in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{extension}", dpi=300,
                    bbox_inches="tight", pad_inches=.06)
    plt.close(fig)
    manifest[name] = {"inputs": inputs, "kind": "presentation-only replot",
                      "coordinate_data_changed": False}


# Same accepted profiles and spectra; one shared legend avoids curve overlap.
bond = read("fig02_bond_density.csv")
centres = read("fig02_soliton_structure_factor.csv")
particles = read("fig02_particle_structure_factor.csv")
fig, axes = plt.subplots(1, 3, figsize=(7.1, 2.5), layout="constrained")
for g, colour, marker in [(1e-4, BLUE, "o"), (.01, ORANGE, "s")]:
    rows = select(bond, "g", g)
    axes[0].plot(values(rows, "bond_label"), values(rows, "rho"), color=colour,
                 label=rf"$g={g:g}$")
    rows = select(centres, "g", g)
    axes[1].plot(values(rows, "Q_over_Gsol"), values(rows, "Ssol_over_j"),
                 color=colour, marker=marker, ms=3.2, lw=.7, alpha=.8)
    rows = [r for r in select(particles, "g", g) if float(r["Sx_over_N"]) > 1e-10]
    x, y = values(rows, "Q_shift_over_Gsol"), values(rows, "Sx_over_N")
    axes[2].vlines(x, 0, y, color=colour, alpha=.6, lw=.8)
    axes[2].plot(x, y, marker=marker, ls="", color=colour, ms=4)
axes[0].set(xlim=(0, 643), xticks=[0, 300, 600], xlabel=r"Bond label $n+1/2$",
            ylabel=r"Bond density $\rho_n$")
axes[1].set(xlim=(0, 4.1), ylim=(-.04, 1.08), xticks=[0, 1, 2, 3, 4],
            xlabel=r"$Q/G_{\rm sol}$", ylabel=r"$S_{\rm sol}(Q)/j$")
axes[2].set(xlim=(-3.15, 3.15), ylim=(-.04, 1.08), xticks=[-3, -1, 1, 3],
            xlabel=r"$(Q-G)/G_{\rm sol}$", ylabel=r"$S_x(Q)/N$")
fig.legend(*axes[0].get_legend_handles_labels(), frameon=False,
           loc="outside upper center", ncol=2, handlelength=1.4)
for ax, letter in zip(axes, "abc"):
    panel(ax, letter)
save(fig, "fig1_structure", ["fig02_bond_density.csv",
                            "fig02_soliton_structure_factor.csv",
                            "fig02_particle_structure_factor.csv"])

gaps = read("fig03_gap_resolution.csv")
disp = read("fig03_weak_dispersion.csv")
fig, axes = plt.subplots(1, 2, figsize=(7.1, 2.95), layout="constrained")
sizes = [70, 43, 22, 7]
markers = ["o", "s", "D", "o"]
for k, N in enumerate([643, 1029, 1672, 2701]):
    rows = select(gaps, "N", N)
    for row in rows:
        g = float(row["g"])
        if row["gap_status"] == "resolved_positive":
            axes[0].scatter(g, float(row["Omega_resolved"]), s=sizes[k],
                            marker=markers[k], facecolors=COLORS[k] if k == 3 else "none",
                            edgecolors=COLORS[k], linewidths=.9, zorder=5+k)
        else:
            axes[0].scatter(g, float(row["Omega_resolution"]), s=23, marker="v",
                            facecolors="none", edgecolors=COLORS[k], linewidths=.8)
    rows = [r for r in select(disp, "N", N) if 0 < float(r["theta"]) <= 1]
    assert all(r["Omega_resolved"] for r in rows)
    axes[1].plot(1e3*values(rows, "q_physical"), 1e4*values(rows, "Omega_resolved"),
                 markers[k], color=COLORS[k], mfc="none", ms=4.5, label=f"$N={N}$")
    q = np.linspace(0, 1/648, 100)
    axes[1].plot(1e3*q, 1e4*float(rows[0]["c_fitted"])*q,
                 color=COLORS[k], lw=.8, alpha=.7)
axes[0].set(xscale="log", yscale="log", ylim=(2e-7, .06),
            xlabel=r"Confinement coupling $g$",
            ylabel=r"Gap $\Delta$ or resolution scale")
axes[0].legend(handles=[
    Line2D([], [], marker=markers[k], ls="", color=COLORS[k], mfc="none",
           label=f"$N={N}$") for k, N in enumerate([643, 1029, 1672, 2701])
], frameon=False, loc="upper left")
axes[0].text(.97, .62, "Open triangles:\nunresolved gaps\n(resolution scale)",
             ha="right", va="bottom", fontsize=8.5, transform=axes[0].transAxes)
axes[1].set(xlim=(0, 1.65), ylim=(0, 4.8), xlabel=r"Reduced wavevector $10^3q$",
            ylabel=r"Frequency $10^4\Omega(q)$")
axes[1].legend(frameon=False, loc="upper left")
axes[1].text(.97, .06, r"$g=10^{-4}$"+"\n"+r"$c=0.28262$–$0.28294$",
             ha="right", fontsize=9, transform=axes[1].transAxes)
for ax, letter in zip(axes, "ab"):
    panel(ax, letter)
    ax.grid(alpha=.12, lw=.5)
save(fig, "fig2_spectrum", ["fig03_gap_resolution.csv", "fig03_weak_dispersion.csv"])

tracks = read("fig05_recorded_core_tracks.csv")
space = read("fig05_space_time.csv")
frequency = read("fig05_amplitude_frequency.csv")
fig, axes = plt.subplots(2, 2, figsize=(7.1, 4.65), layout="constrained")
for ax, g, colour, label in [(axes[0, 0], 1e-4, BLUE, "a"),
                            (axes[0, 1], .01, ORANGE, "b")]:
    rows = select(tracks, "g", g)
    t = values(rows, "tau")
    for a in range(5):
        ax.plot(t, values(rows, f"core_{a}_displacement"), color=colour,
                lw=.65, alpha=.35)
    ax.plot(t, values(rows, "mean_core_displacement"), color=colour,
            label="Mean of five cores", lw=1.4)
    ax.set(xlim=(0, 4000), xlabel=r"Reduced time $\tau$",
           ylabel=r"Core displacement / $b$")
    ax.set_title(rf"$g={g:g}$", loc="right", pad=3)
    panel(ax, label)
t = np.unique(values(space, "tau"))
x = np.unique(values(space, "bond_relative"))
rho = values(space, "rho").reshape(len(t), len(x))
crossing = values(space, "tracked_core_relative").reshape(len(t), len(x))[:, 0]
ax = axes[1, 0]
im = ax.pcolormesh(x, t, rho, cmap="viridis", shading="nearest", rasterized=True)
ax.plot(crossing, t, color="white", lw=1.2)
ax.set(xlabel="Bond label relative to initial core",
       ylabel=r"Reduced time $\tau$", ylim=(0, 4000))
colourbar = fig.colorbar(im, ax=ax, fraction=.05, pad=.02)
colourbar.set_label(r"$\rho_n$", labelpad=2)
colourbar.ax.tick_params(labelsize=8)
panel(ax, "c")
v = values(frequency, "initial_core_speed")
w = values(frequency, "Omega_measured")
indices = np.argsort(v)
fit = np.polyfit(v[indices[:3]]**2, w[indices[:3]], 1)
predicted = float(frequency[0]["Omega_hessian"])
ax = axes[1, 1]
ax.plot(1e6*v*v, w, "o", color=ORANGE, ms=4.5, label="Trajectory frequency")
grid = np.linspace(0, v[indices[2]]**2, 60)
ax.plot(1e6*grid, np.polyval(fit, grid), ":", color=BLUE,
        label="Three smallest kicks")
ax.axhline(predicted, color="black", ls="--", lw=1, label="Hessian prediction")
ax.set(xlim=(-.2, 9.4), ylim=(.0163, .0182),
       xlabel=r"Kick speed squared $10^6 V^2$",
       ylabel=r"Reduced frequency $\Omega$")
ax.legend(frameon=False, loc="lower left", handlelength=1.5)
panel(ax, "d")
save(fig, "fig3_motion", ["fig05_recorded_core_tracks.csv",
                         "fig05_space_time.csv", "fig05_amplitude_frequency.csv"])

# These retain the accepted conceptual and mode-character material in the SM.
for old, new in [("fig01_concept.pdf", "figS1_registry.pdf"),
                 ("fig04_modes.pdf", "figS2_modes.pdf"),
                 ("figS01_controls.pdf", "figS3_controls.pdf")]:
    source = OUT / new if PACKAGED else OLD / "figures" / old
    if source.resolve() != (OUT / new).resolve():
        shutil.copyfile(source, OUT / new)
    manifest[new] = {"source": str(source), "kind": "unchanged vector figure",
                     "sha256": hashlib.sha256(source.read_bytes()).hexdigest()}
for name in ("fig04_mode_profiles.csv", "fig04_low_band.csv",
             "fig04_overlap_vs_g.csv", "figS01_numerical_controls.csv",
             "figS01_strong_space_time.csv"):
    read(name)
(PROJECT / "evidence/figure_manifest.json").write_text(
    json.dumps(manifest, indent=2)+"\n")
print("Wrote three Letter figures and three supporting figures from saved evidence.")
