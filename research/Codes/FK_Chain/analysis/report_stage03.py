#!/usr/bin/env python3
"""Render Stage 3 supplied numerical results; never run a minimizer here.

Input: analysis_summary.json plus profile NPZs named by its spatial result.
All derived curves below merely draw the exact branch identities and supplied
intervals. Missing results are stated explicitly, including preliminary runs.
"""
from __future__ import annotations

import argparse
import hashlib
import html
import json
import math
import shutil
import textwrap
from collections import defaultdict
from decimal import Decimal, localcontext
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np


COLORS = {32: "#777777", 128: "#2563a6", 256: "#df7b26", 512: "#299565",
          1024: "#8e5ca6", 2048: "#c44f68", 4096: "#806245"}
G_COLORS = {0.0001: "#2563a6", .001: "#299565", .01: "#c44f68"}
UNITS = "Classical FK chain | zero temperature | energy / (K b²), length / b | static equilibria"
FONT = {"font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
        "legend.fontsize": 8, "figure.titlesize": 14, "savefig.dpi": 160,
        "svg.fonttype": "none", "pdf.fonttype": 42}


def _group_id(row):
    return int(row["N"]), float(row["g"])


def _groups(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[_group_id(row)].append(row)
    return grouped


def _color(N):
    return COLORS.get(int(N), plt.get_cmap("tab10")(int(N) % 10))


def _note(ax, text):
    ax.axis("off")
    ax.text(.5, .5, textwrap.fill(text, 65), ha="center", va="center",
            transform=ax.transAxes, fontsize=11, color="#555555")


def _legend(ax, **kwargs):
    handles, labels = ax.get_legend_handles_labels()
    unique = dict(zip(labels, handles))
    if unique:
        ax.legend(unique.values(), unique.keys(), frameon=False, **kwargs)


def _records(mapping, *names):
    for name in names:
        value = mapping.get(name)
        if value is not None:
            return value
    return []


def _profile(out, spatial, row):
    path = row.get("profile_path") or spatial.get("profiles", {}).get(row.get("sector_id"))
    if path and (out / path).is_file():
        with np.load(out / path, allow_pickle=False) as data:
            return {key: data[key].copy() for key in data.files}
    return None


def _save(fig, out, stem, title, preliminary, guide):
    fig.suptitle(title, y=.985)
    fig.text(.015, .012, UNITS, fontsize=8, color="#444444")
    if preliminary:
        fig.text(.99, .012, "PRELIMINARY: coverage/precision limitations apply",
                 ha="right", fontsize=8, color="#ad3333")
    fig.subplots_adjust(top=.90, bottom=.10, left=.09, right=.97, hspace=.38, wspace=.32)
    paths = {}
    for extension in ("png", "pdf", "svg"):
        path = out / "figures" / (stem + "." + extension)
        fig.savefig(path, metadata={"Creator": "FK Stage 3 report generator"}
                    if extension != "png" else None)
        paths[extension] = path.relative_to(out).as_posix()
    plt.close(fig)
    return {"stem": stem, "title": title, "paths": paths, **guide}


def _fig_coverage(data):
    fig, axes = plt.subplots(1, 2, figsize=(12, 7))
    coverage = data.get("envelope", {}).get("coverage", [])
    grouped = _groups(coverage)
    if grouped:
        labels = []
        for y, ((N, g), rows) in enumerate(sorted(grouped.items())):
            labels.append(f"N={N}, g={g:g}")
            for status, marker, color, label in (
                ("calculated", "o", "#2563a6", "Calculated sector"),
                ("excluded_by_quadratic_bound", ".", "#bbbbbb", "Excluded by bound"),
                ("missing_potential_competitor", "x", "#c33d3d", "Missing potential competitor")):
                selected = [r for r in rows if r["status"] == status]
                axes[0].scatter([r["j"] / N for r in selected], [y] * len(selected),
                                marker=marker, color=color, s=20, label=label)
        axes[0].set(yticks=range(len(labels)), yticklabels=labels,
                    xlabel=r"Winding density $s=j/N$", title="Declared-window sector coverage")
        axes[0].tick_params(axis="y", labelsize=8)
        _legend(axes[0], loc="lower right")
    else:
        _note(axes[0], "Coverage audit pending.")
    sectors = data.get("sectors", [])
    for g in sorted({float(r["g"]) for r in sectors}):
        rows = [r for r in sectors if float(r["g"]) == g and r.get("max_force", 0) > 0
                and r.get("energy_resolution", 0) > 0]
        axes[1].scatter([r["max_force"] for r in rows], [r["energy_resolution"] for r in rows],
                        color=G_COLORS.get(g), alpha=.65, s=16, label=f"g={g:g}")
    axes[1].set(xscale="log", yscale="log", xlabel=r"Achieved $\max_n |F_n|$",
                ylabel=r"Empirical energy resolution $\epsilon_j$",
                title="Resolution versus force residual")
    axes[1].grid(alpha=.2)
    _legend(axes[1])
    return fig


def _fig_free(data):
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.5))
    control = data.get("free_chain") or {}
    if isinstance(control, list):
        control = control[0] if control else {}
    N = control.get("N")
    delta = np.asarray(_records(control, "delta", "deltas"), dtype=float)
    selected = np.asarray(_records(control, "selected_j", "selected"), dtype=float)
    expected = np.asarray(_records(control, "expected_j", "expected"), dtype=float)
    if N and len(delta) and len(selected) == len(delta):
        axes[0].step(delta, selected / N, where="post", label="Branch-selection algorithm")
        if len(expected) == len(delta):
            axes[0].plot(delta[::max(1,len(delta)//35)], (expected/N)[::max(1,len(delta)//35)],
                         "o", mfc="none", ms=5, label="Independent nearest-integer control")
        axes[0].set(xlabel=r"Mismatch $\delta$", ylabel=r"$s=j/N$",
                    title=f"Free chain (g=0), N={N}")
        _legend(axes[0])
    else:
        _note(axes[0], "Free-chain numerical arrays not yet supplied. Analytic control: "
              "C(j)=j²/(2N), crossing δ=(2j+1)/(2N), selected j nearest to Nδ.")
    j = np.asarray(_records(control, "j", "js"), dtype=float)
    energy = np.asarray(_records(control, "energy", "energies"), dtype=float)
    if N and len(j) and len(energy) == len(j):
        axes[1].plot(j, energy - j*j/(2*N), "o", label="Supplied control energies minus exact result")
        axes[1].axhline(0, color="black", lw=.7)
        axes[1].set(xlabel="Winding j", ylabel=r"$C_j-j^2/(2N)$",
                    title="Exact energy-control residual")
        axes[1].ticklabel_format(axis="y", style="sci", scilimits=(0,0))
    else:
        _note(axes[1], "Free-chain energy residuals pending. No numerical control result is inferred.")
    return fig


def _fig_energy(data):
    sectors = _groups(data.get("sectors", []))
    interval_groups = _groups(data.get("envelope", {}).get("intervals", []))
    gs = sorted({g for N,g in sectors}) or [.0001]
    fig, axes = plt.subplots(2, len(gs), figsize=(12, 7.8), squeeze=False)
    thresholds = {_group_id(r): r for r in data.get("envelope", {}).get("thresholds", [])}
    for col, g in enumerate(gs):
        available = [(N, rows) for (N, gg), rows in sectors.items()
                     if gg == g and any(int(r["j"]) > 0 for r in rows)]
        for N, rows in sorted(available):
            rows = sorted((r for r in rows if int(r["j"]) >= 0), key=lambda r: int(r["j"]))
            axes[0,col].plot([r["j"]/N for r in rows], [r["energy"]/N for r in rows],
                             ".", color=_color(N), ms=4, label=f"N={N}")
            js = {r["j"] for r in interval_groups.get((N,g), [])}
            hull = [r for r in rows if r["j"] in js]
            axes[0,col].plot([r["j"]/N for r in hull], [r["energy"]/N for r in hull],
                             "-", color=_color(N), lw=.8)
        axes[0,col].set(xlabel=r"$s=j/N$", ylabel=r"$c_N(s)=C_{N,j}/N$", title=f"g={g:g}")
        _legend(axes[0,col])
        if available:
            N, rows = max(available)
            threshold = thresholds.get((N,g), {})
            dc = threshold.get("delta_c")
            if dc is not None:
                width = max(.025*dc, 1e-6)
                x = np.linspace(max(0, dc-width), dc+width, 300)
                keep = {0,1,2,4,8,int(threshold.get("nominal_first_selected_j",1))}
                for row in sorted(rows, key=lambda r: int(r["j"])):
                    j = int(row["j"])
                    if j in keep:
                        axes[1,col].plot(x, (float(row["energy"]) - j*x)/N, label=f"j={j}")
                axes[1,col].axvline(dc, color="black", ls=":", lw=.8)
                axes[1,col].set(xlabel=r"Mismatch $\delta$", ylabel=r"$B_j(\delta)/N$",
                                title=f"Competing affine branches, N={N}")
                _legend(axes[1,col], ncol=2)
        else:
            _note(axes[1,col], "No positive-winding equilibria available.")
    return fig


def _fig_onset(data):
    envelope = data.get("envelope", {})
    intervals = _groups(envelope.get("intervals", []))
    selections = _groups(envelope.get("selections", []))
    summaries = {_group_id(r):r for r in envelope.get("summary", {}).get("groups", [])}
    gs = sorted({g for N,g in intervals}) or [.0001]
    fig, axes = plt.subplots(2,len(gs), figsize=(12,7.8), squeeze=False)
    for col,g in enumerate(gs):
        for (N,gg), pieces in sorted(intervals.items()):
            if gg != g or not any(p["j"] > 0 for p in pieces):
                continue
            style = "-" if summaries.get((N,g),{}).get("sector_range_covered_in_window") else "--"
            color = _color(N)
            ordered=sorted(pieces,key=lambda r:r["delta_lo"])
            for index,p in enumerate(ordered):
                x = np.array([p["delta_lo"],p["delta_hi"]])
                axes[0,col].plot(x,[p["s"]]*2,style,color=color,lw=1.5,
                                 label=f"N={N}" if index==0 else None)
                axes[1,col].plot(x,x-p["s"],style,color=color,lw=1.5)
                if index and abs(ordered[index-1]["delta_hi"]-p["delta_lo"])<1e-14:
                    before=ordered[index-1]["s"];delta=p["delta_lo"]
                    axes[0,col].plot([delta,delta],[before,p["s"]],":",color=color,lw=.65,alpha=.75)
                    axes[1,col].plot([delta,delta],[delta-before,delta-p["s"]],":",color=color,lw=.65,alpha=.75)
            summary=summaries.get((N,g),{})
            if summary:
                x=np.linspace(summary["delta_min"],summary["delta_max"],400)
                lower=np.full(len(x),np.nan);upper=lower.copy()
                for q,delta in enumerate(x):
                    possible=[r["s"] for r in selections.get((N,g),[])
                              if r["possible_delta_lo"] <= delta <= r["possible_delta_hi"]]
                    if possible:
                        lower[q],upper[q]=min(possible),max(possible)
                axes[0,col].fill_between(x,lower,upper,color=color,alpha=.12,linewidth=0)
                axes[1,col].fill_between(x,x-upper,x-lower,color=color,alpha=.12,linewidth=0)
        axes[0,col].set(xlabel=r"Mismatch $\delta$",ylabel=r"Selected winding density $s_N$",title=f"g={g:g}")
        axes[1,col].set(xlabel=r"Mismatch $\delta$",ylabel=r"$e'_N(\delta)=\delta-s_N$")
        _legend(axes[0,col])
        axes[0,col].grid(alpha=.15);axes[1,col].grid(alpha=.15)
    return fig


def _fig_threshold(data):
    rows=data.get("envelope",{}).get("thresholds",[])
    gs=sorted({r["g"] for r in rows}) or [.0001]
    fig,axes=plt.subplots(2,len(gs),figsize=(12,7.5),squeeze=False)
    for col,g in enumerate(gs):
        selected=sorted([r for r in rows if r["g"]==g],key=lambda r:r["N"])
        for r in selected:
            x=1/r["N"]; dc=r["delta_c"]
            face=_color(r["N"]) if r.get("sector_range_covered_in_window") else "none"
            axes[0,col].errorbar(x,dc,yerr=[[max(0,dc-r["delta_c_lo"])],[max(0,r["delta_c_hi"]-dc)]],
                                 fmt="o",mfc=face,color=_color(r["N"]),capsize=4,label=f"N={r['N']}")
            jump=r["nominal_first_density_jump"]
            axes[1,col].errorbar(x,jump,yerr=[[max(0,jump-r["possible_first_jump_min"])],
                                  [max(0,r["possible_first_jump_max"]-jump)]],fmt="o",
                                  mfc=face,color=_color(r["N"]),capsize=4)
        axes[0,col].axhline(4*math.sqrt(g)/math.pi,color="#777777",ls=":",lw=1,label="Continuum benchmark")
        if selected:
            x=np.array([1/r["N"] for r in selected]);axes[1,col].plot(x,x,"k:",lw=1,label="One-sector step 1/N")
        axes[0,col].set(xlabel=r"$1/N$ (display coordinate)",ylabel=r"First-entry mismatch $\delta_{c,N}$",title=f"g={g:g}")
        axes[1,col].set(xlabel=r"$1/N$ (no power law fitted)",ylabel=r"First-entry density jump $\Delta s$")
        _legend(axes[0,col],loc="best");_legend(axes[1,col])
    return fig


def _fig_resolution(data):
    rows=_groups(data.get("sectors",[]));gs=sorted({g for N,g in rows}) or [.0001]
    fig,axes=plt.subplots(1,len(gs),figsize=(12,6.5),squeeze=False)
    for col,g in enumerate(gs):
        candidates=[(N,r) for (N,gg),r in rows.items() if gg==g and any(s["j"]>0 for s in r)]
        if not candidates:
            _note(axes[0,col],"No positive sectors available.");continue
        N,sector=max(candidates)
        positive=sorted([r for r in sector if r["j"]>0],key=lambda r:r["j"])
        with localcontext() as context:
            context.prec=70
            ratios=[Decimal(str(r.get("energy_decimal") or r["energy"]))/r["j"] for r in positive]
            minimum=min(ratios)
            y=np.array([float(r-minimum) for r in ratios])
        x=np.array([r["j"] for r in positive])
        error=np.array([r.get("energy_resolution",0)/r["j"] for r in positive])
        axes[0,col].errorbar(x,y,yerr=error,fmt=".",capsize=2,color=_color(N))
        scale=max(1e-18,float(np.min(error[error>0])) if np.any(error>0) else 1e-16)
        axes[0,col].set(yscale="symlog",xlabel="Winding j",ylabel=r"$C_j/j-\min_k(C_k/k)$",
                        title=f"g={g:g}, N={N}")
        axes[0,col].set_yscale("symlog",linthresh=scale)
        axes[0,col].axhline(0,color="black",lw=.7);axes[0,col].grid(alpha=.2)
    return fig


def _fig_parallel(data):
    fig,axes=plt.subplots(1,2,figsize=(12,6.5))
    records=(data.get("parallel") or {}).get("records",[])
    if records:
        workers=[r["workers"] for r in records];seconds=[r["wall_seconds"] for r in records]
        axes[0].bar(workers,seconds,color=[_color(128*(2**i)) for i in range(len(workers))],width=.5)
        axes[0].set(xticks=workers,xlabel="CPU worker processes",ylabel="Measured elapsed seconds",
                    title=f"Identical-job pilot ({records[0].get('jobs','?')} jobs per run)")
        speed=[r.get("speedup_vs_one",seconds[0]/s) for r,s in zip(records,seconds)]
        axes[1].plot(workers,speed,"o-",label="Measured complete-job speedup")
        axes[1].plot(workers,workers,"k:",label="Ideal proportional speedup")
        axes[1].set(xticks=workers,xlabel="CPU worker processes",ylabel="Speedup relative to one worker")
        _legend(axes[1])
    else:
        for ax in axes:_note(ax,"Measured parallel pilot pending. No speedup is extrapolated.")
    return fig


def _fig_profiles(data,out):
    spatial=data.get("spatial") or {};rows=spatial.get("summary",[])
    clean=[r for r in rows if r.get("clean_single_sign") and r["j"]>0]
    fig,axes=plt.subplots(2,2,figsize=(12,8))
    if not clean:
        for ax in axes.flat:_note(ax,"Audited spatial profiles pending.")
        return fig
    # Show one isolated and one multi-defect profile at the weakest available g.
    g=min(r["g"] for r in clean)
    same=[r for r in clean if r["g"]==g]
    isolated=max((r for r in same if r["j"]==1),key=lambda r:r["N"],default=None)
    arrays=[r for r in same if r["j"]>=3]
    array=max(arrays,key=lambda r:(r["N"],-abs(r["s"]-.015)),default=None)
    for col,r in enumerate((isolated,array)):
        if r is None:
            _note(axes[0,col],"Suitable profile unavailable.");_note(axes[1,col],"No spacing data.");continue
        profile=_profile(out,spatial,r)
        if profile is None:
            _note(axes[0,col],"Saved profile NPZ unavailable.");continue
        axes[0,col].plot(profile["index"],profile["u"],lw=1.1)
        defects=[d for d in spatial.get("defects",[]) if d["sector_id"]==r["sector_id"]]
        for d in defects:axes[0,col].axvline(d["center_index"],color="#c44f68",lw=.6,alpha=.5)
        axes[0,col].set(xlabel="Particle label n",ylabel=r"Unwrapped displacement $u_n$",
                        title=f"N={r['N']}, j={r['j']}, g={g:g}")
        gaps=[s for s in spatial.get("spacings",[]) if s["sector_id"]==r["sector_id"] and s["coordinate"]=="physical"]
        axes[1,col].plot([s["gap_index"] for s in gaps],[s["gap"] for s in gaps],"o-",ms=3)
        axes[1,col].axhline((r["N"]+r["j"])/r["j"],color="black",ls=":",label="Imposed mean L/|j|")
        axes[1,col].set(xlabel="Cyclic nearest-defect gap index",ylabel=r"Physical gap / b",
                        title="All cyclic gaps; mean fixed by ring geometry")
        _legend(axes[1,col])
    return fig


def _fig_lengths(data,out):
    spatial=data.get("spatial") or {};rows=spatial.get("summary",[])
    fig,axes=plt.subplots(1,2,figsize=(12,6.5))
    resolved=[r for r in rows if r.get("xi_tail_fit_median") is not None]
    for g in sorted({r["g"] for r in resolved}):
        selected=sorted([r for r in resolved if r["g"]==g],key=lambda r:r["N"])
        x=[r["N"] for r in selected];y=np.array([r["xi_tail_fit_median"] for r in selected])
        err=np.array([[v-r["xi_tail_fit_min"] for v,r in zip(y,selected)],
                      [r["xi_tail_fit_max"]-v for v,r in zip(y,selected)]])
        axes[0].errorbar(x,y,yerr=err,fmt="o-",capsize=3,color=G_COLORS.get(g),label=f"Fitted g={g:g}")
        axes[0].axhline(selected[0]["xi_discrete_index"],color=G_COLORS.get(g),ls=":",lw=1)
    axes[0].set(xlabel="Particle number N",ylabel=r"Tail length $\xi$ (particle-index units)",
                title="Tail-fit window sensitivity; dotted exact discrete reference")
    if resolved:_legend(axes[0])
    else:_note(axes[0],"No isolated-tail fit passes the supplied separation and resolution gates.")
    responses=spatial.get("response",[])
    for g in sorted({r["g"] for r in responses}):
        r=max((r for r in responses if r["g"]==g),key=lambda r:r["N"])
        profile=_profile(out,spatial,r)
        if profile is None:continue
        d=profile["distance"];mask=d<=min(r["N"]/2,6*r["xi_discrete"])
        order=np.argsort(d[mask]);x=d[mask][order];y=profile["response"][mask][order]
        axes[1].semilogy(x,y,".",color=G_COLORS.get(g),label=f"Linear solve g={g:g}")
        axes[1].semilogy(x,profile["analytic"][mask][order],"-",lw=.7,color=G_COLORS.get(g))
    axes[1].set(xlabel="Cyclic distance (particle labels)",ylabel="Response to unit local force",
                title="Locked-state static response: solve versus periodic exponential")
    _legend(axes[1])
    if not responses:_note(axes[1],"Static locked-state response control pending.")
    return fig


def _fig_fits(data):
    fig,axes=plt.subplots(1,2,figsize=(12,6.5))
    fits=data.get("onset_fits") or {};curves=fits.get("curves",[])
    use_log=bool(curves) and all(np.all(np.asarray(r.get("interaction",[]))>0) and
                                np.all(np.asarray(r.get("prediction",[]))>0) for r in curves)
    drawn_data=set()
    for index,r in enumerate(curves):
        x=np.asarray(r.get("s",[]));y=np.asarray(r.get("interaction",[]))
        prediction=np.asarray(r.get("prediction",[]))
        if len(x) and len(x)==len(y)==len(prediction):
            label=r.get("label",r.get("model","supplied resolved fit")).replace("1 fit parameters","1 fit parameter")
            color=plt.get_cmap("tab10")(index%10)
            key=(tuple(x.tolist()),tuple(y.tolist()))
            if key not in drawn_data:
                axes[0].plot(x,y,"o",ms=3,color="#333333",label="Accepted equilibrium data" if not drawn_data else None,zorder=3)
                drawn_data.add(key)
            axes[0].plot(x,prediction,"-",color=color,label=label)
            residual=np.asarray(r.get("log_residual",np.log(y/prediction))) if use_log else y-prediction
            axes[1].plot(x,residual,"o-",ms=3,color=color,label=label)
    if curves:
        if use_log:axes[0].set_yscale("log")
        first=curves[0]
        axes[0].set(xlabel=r"Density $s=j/N$",ylabel=r"$Y=C_{N,j}/j-E_s$",
                    title=f"Same resolved window: N={first.get('N','?')}, g={first.get('g','?')}")
        axes[1].set(xlabel=r"Density $s=j/N$",ylabel=r"$\ln(Y/Y_{\mathrm{model}})$" if use_log else "Data minus supplied model prediction",
                    title="Descriptive model residuals on identical points")
        _legend(axes[0]);_legend(axes[1])
    else:
        note=fits.get("note") or fits.get("status") or "No asymptotic onset fit has passed the supplied precision and fitting-window gates. No exponent is assigned."
        _note(axes[0],str(note))
        _note(axes[1],"Dilute classical benchmark: exponentially weak soliton repulsion can give inverse-logarithmic onset. A density power law or finite-size exponent is not imposed.")
    return fig


GUIDES = [
    ("01_coverage_precision", "Sector coverage and numerical resolution", _fig_coverage,
     "Which equilibrium comparisons are supported by the available sector library?",
     "The left panel enumerates nonnegative windings in the declared mismatch window. Blue marks are calculated sectors; gray marks are missing sectors excluded by the quadratic bound compared with an empirical upper incumbent; red crosses remain potentially competitive. The right panel compares achieved force residual with the independently assembled empirical energy-resolution allowance. A requested solver tolerance is not itself an energy error bar.",
     "Coverage uses C_j >= j²/(2N), B_j=C_j−δj and the exact attainable commensurate B_0=0. Positive j beyond 2Nδ_max and all negative j at nonnegative mismatch cannot beat this reference. More distant exclusions use the bound line over every segment of the supplied upper incumbent envelope. The numerical resolution combines arithmetic/refinement diagnostics rather than sampling statistics.",
     "tables/coverage_audit.csv; tables/sector_energies.csv; imported_library/checks.csv",
     "A complete sector range still does not certify the global minimum inside each sector. Red crosses require additional calculations or a restricted-library label. Analytic commensurate references have zero force and are omitted from the logarithmic residual panel."),
    ("02_free_chain_control", "Exact free-chain control", _fig_free,
     "Does the selection algorithm reproduce a known finite-size staircase?",
     "With g=0, the minimum has uniform strain and exact C_j=j²/(2N). The first panel compares the supplied numerical selection with the nearest integer to Nδ within the sampled range. The second panel shows the supplied energy minus the analytic result; it tests normalization rather than a physical transition.",
     "Adjacent sectors cross at δ=(2j+1)/(2N). The envelope is compared independently with exhaustive branch minimization at interval interiors, supporting slopes, endpoints and reproducible probes. Exactly tied points remain recorded. The 1/N staircase exists even in this elementary chain and therefore cannot establish a critical exponent.",
     "analysis_summary.json: free_chain; tables/envelope_checks.csv; tests/test_stage03_envelope.py",
     "The control validates branch selection, tie handling and units. It does not validate numerical minimization in a pinned substrate or demonstrate a soliton phase."),
    ("03_energy_competition", "Static sector energies and affine competition", _fig_energy,
     "How does changing mismatch select a different static winding sector?",
     "The upper row plots the constrained zero-mismatch energy per particle c_N(s)=C_j/N against s=j/N. Points are raw accepted sector energies; connecting segments identify the supporting polygon for the declared-window nominal envelope. The lower row shows representative affine branches B_j/N near entry at the largest available N with positive-winding data for each g. The common δ²/2 term is omitted because it cannot change sector selection.",
     "The exact twist identity E_j(δ)=C_j−δj+Nδ²/2 holds for every configuration and permits reweighting without relaxation at each mismatch. A strict monotone-stack hull preserves exact collinear points and the sign of sub-float decimal differences. No energy is moved to impose convexity.",
     "tables/sector_energies.csv; tables/selected_intervals.csv; tables/hull_crossings.csv",
     "The polygon describes the lower envelope of supplied numbers, not a barrier for soliton nucleation. Nearly collinear branches can be indistinguishable within empirical resolution; see Figures 4–6. No positive-sector curve is inferred for a group containing only its analytic j=0 reference."),
    ("04_onset_energy_slope", "Winding response and equilibrium energy slope", _fig_onset,
     "Do the equilibrium density and conjugate energy slope develop a size-persistent jump?",
     "Upper panels show the nominal finite-chain winding staircase, with color distinguishing N. Lower panels use the exact piecewise derivative e'_N=δ−j/N. Shading encloses all sector densities permitted by the supplied independent empirical energy budgets at each displayed mismatch. Dashed curves retain a coverage-limited status; solid curves have no potentially competitive missing sectors under the documented bound audit.",
     "Each nominal interval is obtained from analytic supporting slopes rather than a mismatch grid. The plotting grid draws the already supplied all-sector possible-selection intervals and does not determine crossing precision. The tabulated delta_resolution is a pairwise branch allowance, while the simultaneous possible/certain inequalities determine selection ambiguity. A sector change j→k gives Δs=(k−j)/N and Δe'_N=−Δs while equilibrium energy remains continuous.",
     "tables/selected_intervals.csv; tables/selection_resolution.csv; tables/hull_crossings.csv",
     "Shading is a conditional numerical allowance, not a thermal fluctuation band or statistical confidence interval. Thin unresolved plateaux can be invisible at full-window scale. A finite-chain integer step alone does not determine transition order; incomplete sector groups and unsearched minima limit conclusions."),
    ("05_threshold_jump_size", "First-entry threshold and jump ambiguity", _fig_threshold,
     "Which size trends are resolved, and how uncertain is the first selected positive sector?",
     "Upper panels display δ_c,N=min_{j>0}(C_j−C_0)/j against 1/N, with empirical crossing-resolution ranges. Open markers indicate incomplete sector coverage. Dotted horizontal lines are the weak-pinning continuum benchmark 4√g/π, not fitted thresholds. Lower panels display the nominal first density jump and the range of possible first-entry j/N values admitted by overlapping insertion-ratio intervals. The dotted 1/N curve is ordinary winding quantization.",
     "For sectors j and k, (ε_j+ε_k)/|j−k| is a pairwise branch allowance, not the full many-sector phase-selection uncertainty. Simultaneous possible/certain inequalities against all supplied branches give the latter. The first-entry list conservatively retains insertion ratios whose lower allowance overlaps the smallest upper allowance. Exactly tied nominal ratios select the largest tied j immediately above the formal crossing, but all alternatives remain recorded.",
     "tables/threshold_size.csv; tables/hull_crossings.csv; tables/selection_resolution.csv",
     "The horizontal axis is a display coordinate, with no power law fitted. At fixed energy precision, exponentially weak interactions leave a density floor that need not vanish as N grows: more particles alone do not resolve onset. Apparent jumps inside that floor do not establish first-order behavior. Allowances are empirical and sector coverage remains a separate gate."),
    ("06_insertion_resolution", "Near-entry energy differences and resolution", _fig_resolution,
     "Are apparent differences between multi-soliton entry branches numerically resolved?",
     "For each substrate strength, the largest available chain with positive sectors is shown. The ordinate is C_j/j minus the smallest supplied insertion energy per winding. Error bars show ε_j/j; they do not include an independent statistical uncertainty. A symmetric logarithmic ordinate keeps both the numerical floor and larger positive excesses visible.",
     "The plotted ratio is the branch crossing with the exact commensurate reference. Comparing its variation across j tests whether an apparent skipped sector is supported by an energy difference larger than the empirical arithmetic/refinement resolution. All decimal energies remain unchanged in the formal hull even when their relative ordering is unresolved physically.",
     "tables/sector_energies.csv; tables/threshold_size.csv; tables/candidate_resolution.csv when supplied",
     "Subtracting the nominal minimum provides a visual reference; it does not give the true isolated-soliton interaction energy. Strongly dilute branches can be nearly degenerate below float64 coordinate and trigonometric precision. More digits in accumulation do not create arbitrary-precision minimization."),
    ("07_parallel_pilot", "Measured parallel execution pilot", _fig_parallel,
     "Does assigning independent equilibrium jobs to CPU cores save elapsed time?",
     "The left panel measures complete-job elapsed time for the same deterministic pilot set at each CPU worker count. The right panel divides the one-worker time by each measured time and shows ideal proportional scaling only as a reference. Startup, solver execution and file I/O are included in the pilot timings.",
     "Each worker runs an independent fixed-sector minimization with fixed inputs and seed. Numerical equivalence is checked between serial and parallel outputs. BLAS threading is limited per worker, and GPU Hessian work is owned by a serialized parent queue to avoid unmeasured GPU contention.",
     "parallel/benchmark.json or the parallel object in analysis_summary.json; parallel identity checks",
     "A small pilot establishes useful scheduling on this workstation, not a universal speedup or a guaranteed production runtime. The earlier GPU backend benchmark answers a separate eigensolver-performance question. No timing is extrapolated into a scientific conclusion."),
    ("08_profiles_cyclic_spacing", "Static profiles and cyclic soliton spacing", _fig_profiles,
     "What spatial structures underlie the selected winding response?",
     "The upper panels show an isolated and a multiple-defect equilibrium profile at the weakest available substrate strength. Vertical lines mark half-integer crossings of the unwrapped displacement, checked by an independent bin-count method. Lower panels display every cyclic physical nearest-defect gap, including the gap across the cell boundary.",
     "A periodic image has u_(n+N)=u_n+j and physical length L/b=N+j. Crossings are interpolated in particle-label and physical coordinates separately. For an unambiguous profile with exactly |j| equal-sign solitons, the physical gaps sum to L, so their mean equals L/|j| by construction. The gap variation and the full profile provide additional information about nonuniformity.",
     "tables/spatial_summary.csv; tables/defect_positions.csv; tables/cyclic_spacings.csv; spatial_profiles/*.npz",
     "These are static representative configurations, not a movie of nucleation or propagation. Profiles may be candidate states rather than uniquely resolved selections. A single soliton in a ring necessarily has spacing L; this identity is not an independent measurement of a diverging thermal correlation length."),
    ("09_tail_static_response", "Soliton tails and locked-state static response", _fig_lengths,
     "Can a finite soliton width coexist with increasingly large separation?",
     "The left panel compares resolved isolated-tail fits with the exact discrete locked-tail length ξ=[arcosh(1+2π²g)]⁻¹. Error bars span accepted tail-fit windows and numerical-floor choices, rather than statistical sampling errors. The right panel compares the supplied locked-state local-force response Hη=f with the periodic exponential reference using the same decay length.",
     "Tail fits exclude the nonlinear core, periodic-image overlap and amplitudes beneath a force-informed empirical floor. Both sides of the soliton and multiple amplitude windows are tested. The static control solves the linear system without forming H⁻¹ and independently checks its residual and periodic analytic form. The commensurate Hessian is invertible for g>0.",
     "tables/tail_fits.csv; tables/static_response.csv; tables/spatial_checks.csv; spatial_profiles/*.npz",
     "Tail width, response decay length and winding-imposed defect separation are different observables. This deterministic zero-temperature local-response length is not a thermal connected-correlation length. A soft incommensurate Hessian requires separate treatment; no phason gap follows from this locked control."),
    ("10_onset_fit_assessment", "Onset-law assessment and fit limits", _fig_fits,
     "Does the resolved dilute regime support an onset law beyond continuity?",
     "For a resolved fit window, the first panel compares the per-defect excess Y=C_j/j−E_s with supplied model predictions. The second shows ln(Y/Y_model) on identical points. E_s is the independently size-screened isolated reference, not a fitted onset chosen to straighten this graph. All model/window trials, excluded points and residual arrays remain saved. If no window passes the gates, no curve or exponent is substituted.",
     "The classical dilute benchmark uses c(s)≈E_s s+A s exp[−1/(ξs)], which can give inverse-logarithmic onset with corrections. Fixed ξ has one fitted amplitude; fitted ξ and a competing power-energy description each have two parameters. Exact finite differences of the fitted C_j predict finite-chain crossings. Their model residuals remain distinct from arithmetic crossing allowances: the benchmark is approximate, not agreement to numerical error. Resolution, spacing, window and size gates are all explicit.",
     "analysis_summary.json: onset_fits; tables/fit_windows.csv and tables/fit_residuals.csv when available",
     "Finite-window model comparisons remain descriptive; fixed-tail exponential fits have one parameter while free-tail or power alternatives can have two. Continuity alone does not justify a power law or universal finite-size collapse. Temporal scales, physical-density S(k), harmonic spectra and bulk phason-gap extrapolation remain later stages."),
]


def _paragraph_pages(pdf,title,sections,footer):
    fig=None;ax=None;y=0;page=0
    def new_page():
        nonlocal fig,ax,y,page
        if fig is not None:
            pdf.savefig(fig);plt.close(fig)
        page+=1;fig=plt.figure(figsize=(8.27,11.69));ax=fig.add_axes([0,0,1,1]);ax.axis("off")
        ax.text(.075,.948,title+(" (continued)" if page>1 else ""),fontsize=15,weight="bold",va="top")
        ax.text(.075,.035,footer,fontsize=7.5,color="#555555");y=.895
    new_page()
    for heading,body in sections:
        lines=[]
        for paragraph in str(body).split("\n\n"):
            lines.extend(textwrap.wrap(paragraph,width=99) or [""]);lines.append("")
        if y < .16:new_page()
        ax.text(.075,y,heading,fontsize=11,weight="bold",va="top");y-=.028
        for line in lines:
            if y < .075:new_page()
            ax.text(.075,y,line,fontsize=9.3,va="top");y-=.0152
        y-=.009
    if fig is not None:pdf.savefig(fig);plt.close(fig)


def _methods(data,preliminary):
    envelope=data.get("envelope",{});summary=envelope.get("summary",{})
    imported=data.get("imported") or {};imported=imported.get("summary",imported)
    groups=summary.get("groups",[]);missing=sum(len(r.get("missing_potential_js",[])) for r in groups)
    checks=data.get("validation") or {}
    validation_note=(f"Campaign and analytic controls: {checks.get('checks_passed','not supplied')} "
                     f"passed of {checks.get('checks_total','not supplied')}. "
                     f"Independent imported-library audit: {checks.get('imported_checks_passed','not supplied')} "
                     f"passed of {checks.get('imported_checks_total','not supplied')}. "
                     f"All supplied validation gates passed: {checks.get('all_pass','not supplied')}. "
                     "The complete named observations, tolerances and failed-check list are in validation/summary.json; "
                     "the report does not replace those records with a visual assessment.")
    audit=data.get("independent_audit")
    if audit is not None:
        items=audit.get("checks",[])
        count=audit.get("check_count",audit.get("checks_total",audit.get("count",
                      len(items) if isinstance(items,list) else "not supplied")))
        all_pass=audit.get("all_pass",audit.get("all_checks_passed",audit.get("passed","not supplied")))
        validation_note+=(f" A separate post-campaign audit reports {count} checks and all_pass={all_pass}. "
                          "Its complete inventory is validation/independent_audit.json. "
                          "This report reads that audit independently and leaves the hash-audited analysis_summary.json unchanged.")
    precision=data.get("precision_reference")
    precision_sections=[]
    if precision is not None:
        cells=precision.get("cells",[]);interactions=precision.get("interactions",[])
        resolved=[r for r in interactions if r.get("positive_excess_resolved_100x_budget")]
        minimum=min((Decimal(r["interaction_excess_decimal"]) for r in resolved),default=None)
        precision_sections=[("Separate arbitrary-precision stationary-branch diagnostic",
            f"An independent sibling supplement solves {len(cells)} explicitly reflection-restricted one-winding cells at two decimal precisions. "
            f"It reports {len(precision.get('checks',[]))} checks, all passed={precision.get('all_checks_passed','not supplied')}, "
            f"and {len(resolved)} positive finite-reference interaction excesses resolved above 100 times the empirical allowance. "
            + (f"The smallest resolved excess is {minimum:.5E}. " if minimum is not None else "")
            + "Full-chain stationary forces, independent precision doubling and a full float64 Hessian screen are checked. "
            "Reflection and optional periodic repetition restrict the branch search; the Hessian screen may remain soft/unresolved and is not a high-precision global stability proof. "
            "The reference soliton energy is finite-period, not an asserted exact infinite-size value. MP calculations use nominal decimal g; production C uses the nearby exact binary64 representation, and no mixed-convention subtraction is made. "
            "None of these MP energies replaces the unrestricted production sector envelope. The supplement demonstrates how positive interaction differences can survive below ordinary precision on a specified branch; it does not prove global sector selection or transition order. See Figure 11 and the sibling precision_reference.json, GUIDE.md and PRECISION_REFERENCE_REPORT.pdf.")]
    status="PRELIMINARY CHECKPOINT" if preliminary else str(data.get("stage_status","Completed analysis; limitations below"))
    count=len(data.get("sectors",[]));thresholds=envelope.get("thresholds",[])
    claim_sections=[]
    if not preliminary and thresholds:
        weak=sorted([r for r in thresholds if r["g"]==.0001],key=lambda r:r["N"])
        weak_single=[r["N"] for r in weak if r["possible_first_entry_js"]==[1]]
        detail=""
        if weak:
            largest=weak[-1]
            detail=(f"For weak g=0.0001, first-entry j=1 is resolved among supplied sectors at N={weak_single}; "
                    f"at the largest N={largest['N']}, allowed first-entry j={largest['possible_first_entry_js']}. ")
        density=[]
        for g in sorted({r["g"] for r in thresholds}):
            r=max((r for r in thresholds if r["g"]==g),key=lambda r:r["N"])
            density.append(f"g={g:g}, N={r['N']}: [{r['possible_first_jump_min']:.7g}, {r['possible_first_jump_max']:.7g}]")
        claim_sections=[("Numerical claim strength and the unresolved density floor",
            "These finite data resolve no nonzero thermodynamic density jump. "+detail+
            "The intermediate- and strong-substrate first-entry density allowances stop shrinking over the available size sequence; their precision floors prevent an extrapolation to zero jump from those bounds alone. "
            "At the largest size for each coupling, the allowed first-entry density intervals are "+"; ".join(density)+". "
            "The numerical experiment does not exclude an arbitrarily small nonzero thermodynamic jump. Continuity for this specific harmonic FK equilibrium model follows from a separate theorem and model mapping, while the simulations test consistency and resolved finite-window behavior. These two sources of evidence must remain distinct. "
            "The detailed generating-function/convex-conjugate mapping and precision-floor derivation are in docs/STAGE03_THEORY_CONTEXT.md.")]
    onset=data.get("onset_fits") or {};fit_rows=onset.get("fits",[])
    fit_sections=[]
    if fit_rows:
        resolved=[r for r in fit_rows if r.get("status")=="resolved"]
        evidence=[];crossing_evidence=[]
        for g in sorted({r["g"] for r in resolved}):
            N=max(r["N"] for r in resolved if r["g"]==g)
            strict=[r for r in resolved if r["g"]==g and r["N"]==N
                    and r.get("separation_cutoff_xi")==6 and r.get("signal_to_budget_cutoff")==100]
            models={r["model"]:r for r in strict}
            fixed=models.get("exponential_fixed_xi");power=models.get("power_interaction_energy")
            fitted=models.get("exponential_fitted_xi")
            if fixed and power:
                note=(f"g={g:g}, N={N}, j={min(fixed['j_values'])}–{max(fixed['j_values'])} "
                      f"({fixed['point_count']} points): fixed-ξ log-RMS={fixed['log_residual_rms']:.6f}, "
                      f"power-energy log-RMS={power['log_residual_rms']:.6f}")
                if fitted:note+=f"; fitted ξ={fitted['xi_fit']:.6f} versus independent ξ={fixed['xi_reference']:.6f}"
                evidence.append(note+".")
                comparisons=[r for r in onset.get("crossing_predictions",[]) if r["fit_id"]==fixed["fit_id"]
                             and r["measured_delta_excess"]>0]
                error=[100*abs(r["delta_residual"])/r["measured_delta_excess"] for r in comparisons]
                if error:crossing_evidence.append(f"g={g:g}: {min(error):.3f}–{max(error):.3f}%")
        fit_sections=[("Resolved finite-window interaction evidence",
            f"The campaign retains {len(fit_rows)} attempted model/window records, including {len(resolved)} resolved fits. "
            "These are deterministic descriptions of reused equilibrium points, not independent physical experiments. "
            "A strict representative comparison requires spacing at least 6ξ and interaction excess above 100 times the empirical allowance. "
            +" ".join(evidence)+" The fixed-ξ exponential has one fitted parameter; the power-energy alternative has two. "
            "The lower exponential residuals support the dilute exponential-interaction benchmark over these declared windows, with an inverse-logarithmic continuum-onset interpretation. "
            "They do not establish exact asymptotic equality or a universal density/critical exponent. The fitted power-energy exponent is a window-dependent descriptive quantity, not a critical exponent."),
            ("Finite-branch model errors versus numerical precision",
            "Using exact finite differences of the strict fixed-ξ fitted energy model, relative residuals in the crossing excess δ−E_s span "+
            ("; ".join(crossing_evidence) if crossing_evidence else "the ranges saved in fit_crossing_predictions.csv")+
            ". These percent-level model discrepancies are distinct from, and generally much larger than, the pairwise arithmetic/relaxation allowances. "
            "The model therefore captures a resolved interaction trend without reproducing every finite-chain crossing to numerical error. "
            "The continuum derivative equation is a further benchmark and is not substituted for exact finite-sector comparisons.")]
    findings=[]
    for g in sorted({r["g"] for r in thresholds}):
        row=max([r for r in thresholds if r["g"]==g],key=lambda r:r["N"])
        halfspan=(Decimal(row.get('delta_c_hi_decimal',str(row['delta_c_hi'])))-
                  Decimal(row.get('delta_c_lo_decimal',str(row['delta_c_lo']))))/2
        findings.append(f"g={g:g}, largest positive-sector N={row['N']}: δ_c,N={row['delta_c']:.16g}, "
                        f"empirical half-span {halfspan:.2E}; "
                        f"possible first-entry j={row['possible_first_entry_js']}.")
    return [
        ("Status and scope",f"{status}. This report concerns static, zero-temperature FK equilibria, their local stability and spatial structure. It does not simulate soliton propagation or infer an incommensurate phason gap. {count} accepted sector records enter the supplied analysis. There are {missing} potentially competitive missing sectors across the declared windows; see the per-group coverage table. Numerical results are best found states, with no rigorous within-sector global-minimum certificate."),
        ("What the imported evidence establishes",f"The independent import audited {imported.get('attempt_count','not supplied')} saved attempts and {imported.get('sector_count','not supplied')} original sectors. It verified source artifacts, recalculated model energies and forces, tested exact mismatch reweighting and checked signed saved eigenpair residuals. Changed candidate selections: {imported.get('changed_selections','not supplied')}. Precision: {imported.get('precision_note','stored coordinates retain their original precision')}. Resolution: {imported.get('resolution_note','empirical numerical allowance, not a rigorous error bound')}.") ,
        ("Current quantitative checkpoint","\n\n".join(findings) if findings else "No positive-winding threshold has yet been supplied. An analytic commensurate reference alone does not measure a finite mismatch interval of stable equilibrium selection."),
        *claim_sections,
        ("Model and ensemble", "The reduced potential is U=Σ[½(u_(n+1)−u_n−δ)²+g(1−cos(2πu_n))], with u_(n+N)=u_n+j, N particles and M=N+j substrate periods. Particle number N and substrate strength g remain fixed while winding sectors compete. The physical cell length L/b=N+j is allowed to change across sectors. All particles have equal mass, but this classical equilibrium comparison is independent of the mass."),
        ("Exact branch reweighting", "For every fixed-sector configuration, telescoping gives Σ(u_(n+1)−u_n)=j and E_j(δ)=C_j−δj+Nδ²/2. Forces and the fixed-sector Hessian are independent of δ. We compare B_j=C_j−δj, avoiding cancellation of the common extensive quadratic term. Sector crossings are analytic ratios (C_k−C_j)/(k−j), and e'_N=δ−j/N on each selected interval. No relaxation at a mismatch grid is required."),
        ("Formal envelope versus numerical selection", "A monotone-stack lower hull uses the supplied decimal energies, retaining exact collinear points and signed near-collinear differences without artificial energy adjustments. This mathematical envelope is distinct from physical resolution. A sector j is possibly selected where C_j−ε_j−δj is no higher than every competing upper branch C_k+ε_k−δk. Intersecting all these affine inequalities gives its possible interval; reversing the allowances gives a certain co-minimizer interval conditional on the budgets. The tabulated delta_resolution is only a pairwise branch allowance, not the full many-sector phase uncertainty. These allowances are empirical, not confidence intervals."),
        ("Coverage and unseen minima", "The exact bound C_j≥j²/(2N) excludes all negative winding at nonnegative mismatch and all positive j>2Nδ_max using the attainable B_0=0 state. Every remaining missing positive sector is enumerated. It is excluded only if its bound line stays strictly above an upper incumbent throughout the window; equality leaves it potentially competitive. This gate checks the winding range, not exhaustive minimization of each nonlinear sector."),
        ("Transition observables and theoretical interpretation", "The primary observables are selected s_N=j/N, first-entry mismatch, first-entry and subsequent density jumps, and the associated discontinuity of e'_N. Both continuous and first-order equilibrium transitions have continuous energy, so an energy jump is not the diagnostic. In the stated harmonic-neighbor FK model, the thermodynamic strict-convexity result for the appropriate minimum average energy constrains the winding response to be continuous [1]. An apparent finite limiting density jump therefore requires a coverage, precision, minimization or model-ensemble diagnosis. The numerical task is to test consistency and characterize resolved onset, rather than override this constraint using a finite-chain staircase."),
        ("System-size comparisons", "Fixed j at increasing N tests an isolated defect and image corrections. Fixed nonzero j/N tests a bulk density and requires recording exact repetition of smaller rational cells. Fixed δ with independent sector selection measures the equilibrium response. N and physical L/b=N+j are both retained. A 1/N axis is a display convention; quantized steps of 1/N do not establish a critical exponent. At fixed absolute energy precision, exponentially weak interactions create an unresolved density floor that need not shrink when N grows. Larger sizes alone therefore cannot settle the first-entry ambiguity; higher precision or an explicit unresolved conclusion is required."),
        ("Spatial scales and limits", "Half-integer crossing positions are checked independently, and every cyclic gap is retained. For a clean equal-sign |j|-defect state, mean physical spacing L/|j| is imposed by geometry, while gap variation and profile shape provide additional evidence. Isolated tails are compared with ξ=[arcosh(1+2π²g)]⁻¹ under separation and numerical-floor gates. This tail length and the locked-state response length may remain finite while equilibrium defect separation grows. Deterministic spatial autocorrelation is not a thermal connected correlation function."),
        ("Execution and reproducibility", "Independent sectors and starts run on CPU worker processes selected by a measured serial/parallel pilot. Each worker uses one BLAS thread; GPU Hessian jobs are serialized in the parent process. Inputs, seeds, alternative candidates, achieved force, termination, signed stability diagnostics, state hashes and code/configuration snapshots are retained. The report renderer reads supplied numerical outputs and saved profile arrays; it does not run a minimizer or replace unresolved evidence with fitted results."),
        ("Onset-law gate", str((data.get("onset_fits") or {}).get("note") or "The classical dilute exponential-repulsion benchmark can give inverse-logarithmic onset with corrections [2]. It must be tested only above measured energy resolution, with independent isolated energy and tail width, size checks and fit-window variation. No generic density power law or finite-size critical exponent is imposed.")),
        *fit_sections,
        *precision_sections,
        ("Validation inventory", validation_note if checks else "Validation summary pending; individual supplied envelope and spatial checks remain in their tables."),
        ("References", "[1] C. Carminati, S. Marmi, D. Sauzin and A. Sorrentino, On the regularity of Mather's beta-function for standard-like twist maps, Advances in Mathematics 377, 107460 (2021), https://doi.org/10.1016/j.aim.2020.107460. Application here uses the harmonic-neighbor FK generating function and the ensemble stated above.\n\n[2] M. Gulacsi and K. S. Bedell, Theory of metal insulator transition in strongly correlated electron systems (1994), https://www.osti.gov/servlets/purl/10157032, classical exponential soliton-repulsion discussion on PDF page 4. This benchmark is kept separate from quantum or thermal square-root laws.\n\nLocal derivations and protocol: docs/THEORY.md and docs/STAGE03_PLAN.md. The latter records the scientific evidence gates and scope before this calculation."),
    ]


def _precision_figure(out,reference,precision):
    """Copy a previously generated, hash-verified supplement illustration."""
    paths={}
    for relative in precision.get("figures",[]):
        source=reference/relative
        expected=precision.get("artifacts_sha256",{}).get(relative)
        if expected is None or hashlib.sha256(source.read_bytes()).hexdigest()!=expected:
            raise ValueError("Precision-reference figure hash mismatch: "+str(source))
        extension=source.suffix.lstrip(".")
        destination=out/"figures"/("11_precision_interaction_reference."+extension)
        shutil.copy2(source,destination)
        paths[extension]=destination.relative_to(out).as_posix()
    if "png" not in paths:
        raise ValueError("Precision-reference supplement lacks its verified PNG figure")
    return dict(stem="11_precision_interaction_reference",
        title="Arbitrary-precision stationary-branch interaction reference",paths=paths,
        question="Can positive interaction excess survive below ordinary precision on a specified stationary branch?",
        physics="The four panels draw the independent, saved arbitrary-precision reference calculation. Panel A plots log10 of the positive finite-period excess Y=E[p,1]−E[reference,1] against p/ξ. Panel B plots its deterministic margin over 100 times the empirical allowance. Panel C removes the leading exponential by plotting ln(Y)+p/ξ. Panel D compares the energy change on precision doubling with the interaction allowance. Tiny positive values remain positive; logarithms are evaluated in arbitrary precision before conversion to plotting floats.",
        algorithm="Each even-period cell has j=1 and the explicit bond-centered reflection u[p−1−i]=1−u[i]. A half-cell tridiagonal Newton solve with backtracking is performed independently at d and 2d decimal digits; all reconstructed full-chain force equations are checked. A separate unrestricted float64 Hessian screen retains positive-curvature or soft/unresolved labels. The interaction allowance adds both cells' precision changes and conservative precision-scaled arithmetic allowances. Resolved means Y>100 times that allowance, not statistical significance. Optional repeated arrays use C[N,j]=jE[p,1] at N=jp and are not independently minimized large cells.",
        panel_guide=[
            "Panel A — logarithmic interaction excess: the horizontal coordinate p/ξ uses the independent exact discrete tail reference ξ=[arcosh(1+2π²g)]⁻¹. The ordinate log10(Y)=−100 denotes a positive 10⁻¹⁰⁰ excess, not zero. Dashed benchmarks have fixed exponent −p/ξ, anchored at the most isolated resolved point with p/ξ≥8. No slope is fitted to manufacture agreement. Less isolated cells can show overlap corrections.",
            "Panel B — numerical resolution margin: log10[Y/(100 allowance)] above zero passes the stated numerical screen. This compares deterministic arithmetic convergence, not repeated physical experiments or a confidence level. It separates an extremely small positive number from one whose sign remains unresolved at the precision used.",
            "Panel C — exponential rescaling: adding p/ξ to ln(Y) removes the leading decay. A nearly flat trace supports an approximately constant prefactor over the displayed branch and range. Curvature can reflect overlap corrections or the finite reference. It does not establish a universal exponent, a thermodynamic phase boundary or a phason gap.",
            "Panel D — precision change and allowance: solid traces are |E[d]−E[2d]| for each plotted cell; dashed traces are the two-cell interaction allowance, including the larger reference. Different couplings deliberately use different decimal precisions and hence different floors. The sign of Y is accepted only when its magnitude in Panel A exceeds this allowance by the stated factor.",
        ],
        sources="../stage03_precision_reference/precision_reference.json; its GUIDE.md and PRECISION_REFERENCE_REPORT.pdf; saved decimal coordinates, Newton histories, and float64 Hessian controls",
        limits="These are reflection/repetition-restricted stationary branches, with no global-minimum proof. The larger reference remains finite. Nominal decimal MP g differs slightly from the exact binary64 C coupling; all subtractions stay within one MP convention. No MP energy replaces the production unrestricted C envelope. Positive restricted-branch excess supports the numerical-resolution explanation for apparent insertion ties; it does not settle global transition order.")


def _equations_page(pdf,footer):
    fig=plt.figure(figsize=(8.27,11.69));ax=fig.add_axes([0,0,1,1]);ax.axis("off")
    ax.text(.075,.95,"Working equations and observable definitions",fontsize=14,weight="bold",va="top")
    equations=[
        (r"$\mathcal{U}=\sum_{n=0}^{N-1}\left[\frac{(u_{n+1}-u_n-\delta)^2}{2}+g(1-\cos 2\pi u_n)\right]$",
         r"$u_{n+N}=u_n+j,\qquad M=N+j,\qquad L/b=M$",
         "N particles; fixed integer winding j in each minimization. Comparing sectors allows the physical cell length to change."),
        (r"$E_{N,j}(\delta)=C_{N,j}-\delta j+\frac{N\delta^2}{2}$",
         r"$B_j(\delta)=C_{N,j}-\delta j,\qquad e_N=\frac{\delta^2}{2}+\frac{1}{N}\min_j B_j$",
         "Exact branch reweighting; neither forces nor the fixed-sector Hessian depend on mismatch."),
        (r"$s_N=\frac{j_{\rm eq}}{N},\qquad e'_N=\delta-s_N$",
         r"$\Delta s=\frac{k-j}{N},\qquad\Delta e'_N=-\Delta s$",
         "A sector crossing changes density and the energy slope. Equilibrium energy remains continuous."),
        (r"$\delta_{jk}=\frac{C_{N,k}-C_{N,j}}{k-j},\qquad\delta_{c,N}=\min_{j>0}\frac{C_{N,j}-C_{N,0}}{j}$",
         r"$\epsilon_{\delta,jk}=\frac{\epsilon_j+\epsilon_k}{|k-j|}$",
         "This is a pairwise empirical branch allowance; the full selection range comes from simultaneous all-sector inequalities."),
        (r"$C_{N,j}\geq\frac{j^2}{2N},\qquad B_j(\delta)\geq\frac{j^2}{2N}-\delta j$",
         r"$j>2N\delta_{\max}\ \Longrightarrow\ B_j(\delta)>B_0=0$",
         "The exact quadratic bound excludes remote windings. Potentially competitive missing sectors are retained explicitly."),
        (r"$\xi_{\rm tail}=\left[\operatorname{arcosh}(1+2\pi^2g)\right]^{-1}$",
         r"$\overline{\ell}_{\rm physical}/b=\frac{N+j}{|j|},\qquad n_{\rm defects}=|j|$",
         "Tail width is measured in particle-index units; mean physical spacing is a geometric identity and a different observable."),
    ]
    y=.88
    for equation,second,note in equations:
        ax.text(.075,y,equation,fontsize=13,va="top");y-=.045
        ax.text(.075,y,second,fontsize=12,va="top");y-=.037
        for line in textwrap.wrap(note,100):
            ax.text(.075,y,line,fontsize=9,va="top");y-=.015
        y-=.025
    ax.text(.075,.035,footer,fontsize=7.5,color="#555555")
    pdf.savefig(fig);plt.close(fig)


def build_report(out,preliminary=False):
    out=Path(out).resolve()
    data=json.loads((out/"analysis_summary.json").read_text(encoding="utf-8"))
    independent_path=out/"validation/independent_audit.json"
    if independent_path.is_file():
        # Only local report data changes; the audit may hash the input summary.
        data["independent_audit"]=json.loads(independent_path.read_text(encoding="utf-8"))
    precision_directory=out.parent/"stage03_precision_reference"
    precision_path=precision_directory/"precision_reference.json"
    if precision_path.is_file() and not preliminary:
        # Supplement data are separate from the production sector library.
        data["precision_reference"]=json.loads(precision_path.read_text(encoding="utf-8"))
    (out/"figures").mkdir(parents=True,exist_ok=True);report=out/"report";report.mkdir(exist_ok=True)
    figures=[]
    with plt.rc_context(FONT):
        for stem,title,plotter,question,physics,algorithm,sources,limits in GUIDES:
            fig=plotter(data,out) if plotter in (_fig_profiles,_fig_lengths) else plotter(data)
            figures.append(_save(fig,out,stem,title,preliminary,
                dict(question=question,physics=physics,algorithm=algorithm,sources=sources,limits=limits)))
        if data.get("precision_reference") is not None:
            figures.append(_precision_figure(out,precision_directory,data["precision_reference"]))
        methods=_methods(data,preliminary)
        report_date="21 October 2026" if preliminary else "22 October 2026"
        footer="FK Stage 3 | Static equilibrium study | "+report_date + (" | PRELIMINARY" if preliminary else "")
        with PdfPages(report/"STAGE03_REPORT.pdf",metadata={"Title":"FK Stage 3: equilibrium transition and spatial scales",
                       "Author":"Smectic-A-Soliton numerical experiment","Subject":"Static equilibrium, qualified numerical resolution and finite-size evidence"}) as pdf:
            _paragraph_pages(pdf,"Stage 3: equilibrium and spatial scales",methods,footer)
            _equations_page(pdf,footer)
            for index,item in enumerate(figures,1):
                fig=plt.figure(figsize=(8.27,11.69));ax=fig.add_axes([0,0,1,1]);ax.axis("off")
                ax.text(.065,.95,f"Figure {index}. {item['title']}",fontsize=13,weight="bold",va="top")
                ax.text(.065,.912,item["question"],fontsize=10,va="top",color="#444444")
                image_ax=fig.add_axes([.045,.415,.91,.46]);image_ax.axis("off")
                image_ax.imshow(plt.imread(out/item["paths"]["png"]))
                body=item["physics"]+"\n\n"+item["limits"]
                y=.39
                for paragraph in body.split("\n\n"):
                    for line in textwrap.wrap(paragraph,105):
                        ax.text(.065,y,line,fontsize=9,va="top");y-=.0148
                    y-=.012
                ax.text(.065,.063,"Data: "+textwrap.shorten(item["sources"],width=115),fontsize=7.8,va="top")
                ax.text(.065,.035,footer,fontsize=7.5,color="#555555")
                pdf.savefig(fig);plt.close(fig)
    markdown=["# Stage 3: equilibrium transition and spatial scales",""]
    markdown.extend(["[Detailed theorem-to-model mapping and numerical claim limits](../../../docs/STAGE03_THEORY_CONTEXT.md)",""])
    if independent_path.is_file():
        markdown.extend(["[Independent post-campaign audit inventory](../validation/independent_audit.json)",""])
    if data.get("precision_reference") is not None:
        markdown.extend(["Separate restricted-branch supplement: [PDF report](../../stage03_precision_reference/PRECISION_REFERENCE_REPORT.pdf), "
                         "[detailed methods and four-panel guide](../../stage03_precision_reference/GUIDE.md), "
                         "[saved precision-reference data](../../stage03_precision_reference/precision_reference.json).",""])
    for heading,body in methods:markdown.extend(["## "+heading,"",body,""])
    guide=["# Stage 3 figure-by-figure physics and numerical guide", "",
           "All figures concern the classical zero-temperature model in reduced units. They draw saved numerical outputs; unavailable evidence remains explicitly pending.",""]
    for index,item in enumerate(figures,1):
        guide.extend([f"## Figure {index}: {item['title']}","",f"File: `figures/{item['stem']}.png` (also PDF and SVG).","",
                      "**Question.** "+item["question"],"","**Physics and axes.** "+item["physics"],"",
                      "**Numerical procedure.** "+item["algorithm"],"","**Data and validation.** "+item["sources"],"",
                      "**Interpretation limits.** "+item["limits"],""])
        for panel in item.get("panel_guide",[]):
            guide.extend([panel,""])
        markdown.extend([f"## Figure {index}: {item['title']}","",f"![{item['title']}](../{item['paths']['png']})","",item["physics"],"",item["limits"],""])
    (report/"REPORT.md").write_text("\n".join(markdown),encoding="utf-8")
    (report/"FIGURE_GUIDE.md").write_text("\n".join(guide),encoding="utf-8")
    page=["<!doctype html><html lang='en'><meta charset='utf-8'><title>FK Stage 3 equilibrium report</title>",
          "<style>body{font:17px/1.55 system-ui;max-width:1150px;margin:35px auto;padding:0 25px;color:#222}img{width:100%;height:auto}section{border-top:1px solid #ddd;margin-top:35px;padding-top:20px}.status{background:#fff2dd;padding:15px}a{color:#2059a5}small{color:#555}</style>",
          "<h1>Stage 3: equilibrium transition and spatial scales</h1>",
          "<p class='status'>"+html.escape(str(data.get("stage_status","Preliminary" if preliminary else "Supplied analysis")))+"</p>",
          "<p><a href='STAGE03_REPORT.pdf'>PDF report</a> · <a href='REPORT.md'>Methods and results</a> · <a href='FIGURE_GUIDE.md'>Detailed figure guide</a> · <a href='../analysis_summary.json'>Numerical summary</a></p>"]
    page.append("<p><a href='../../../docs/STAGE03_THEORY_CONTEXT.md'>Detailed theorem-to-model mapping and numerical claim limits</a></p>")
    if independent_path.is_file():
        page.append("<p><a href='../validation/independent_audit.json'>Independent audit inventory</a></p>")
    if data.get("precision_reference") is not None:
        page.append("<p>Separate restricted-branch supplement: <a href='../../stage03_precision_reference/PRECISION_REFERENCE_REPORT.pdf'>PDF report</a> · "
                    "<a href='../../stage03_precision_reference/GUIDE.md'>Detailed panel guide</a> · "
                    "<a href='../../stage03_precision_reference/precision_reference.json'>Saved precision data</a></p>")
    for heading,body in methods:
        page.append("<h2>"+html.escape(heading)+"</h2><p>"+html.escape(body).replace("\n\n","</p><p>")+"</p>")
    for index,item in enumerate(figures,1):
        page.extend([f"<section><h2>Figure {index}. {html.escape(item['title'])}</h2>",
                     "<p><strong>"+html.escape(item["question"])+"</strong></p>",
                     "<a href='../"+item["paths"]["png"]+"'><img loading='lazy' src='../"+item["paths"]["png"]+"' alt='"+html.escape(item["title"])+"'></a>",
                     "<p>"+html.escape(item["physics"])+"</p><p>"+html.escape(item["algorithm"])+"</p>",
                     "<p><strong>Limits:</strong> "+html.escape(item["limits"])+"</p>"])
        for panel in item.get("panel_guide",[]):page.append("<p>"+html.escape(panel)+"</p>")
        page.append("<small>Data: "+html.escape(item["sources"])+"</small></section>")
    page.append("</html>");(report/"index.html").write_text("\n".join(page),encoding="utf-8")
    manifest={"preliminary":preliminary,"figures":figures,"report":"report/STAGE03_REPORT.pdf",
              "guide":"report/FIGURE_GUIDE.md","offline_gallery":"report/index.html"}
    if independent_path.is_file():
        manifest["independent_audit"]={"path":"validation/independent_audit.json",
                    "sha256":hashlib.sha256(independent_path.read_bytes()).hexdigest()}
    if data.get("precision_reference") is not None:
        manifest["precision_reference"]={"path":"../stage03_precision_reference/precision_reference.json",
                    "sha256":hashlib.sha256(precision_path.read_bytes()).hexdigest(),
                    "scope":"separate restricted stationary-branch precision diagnostic; production envelope unchanged"}
    (report/"report_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n",encoding="utf-8")
    return manifest


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("out",type=Path)
    parser.add_argument("--preliminary",action="store_true");args=parser.parse_args()
    result=build_report(args.out,args.preliminary)
    print(json.dumps({"report":result["report"],"figure_count":len(result["figures"]),"preliminary":args.preliminary}))
