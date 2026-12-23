#!/usr/bin/env python3
"""Read-only scientific report for static density spectra and harmonic pinning.

Figures derive exclusively from persisted numerical records.  This renderer
does not minimize, fit a transition threshold, alter signed eigenvalues, or
write into the numerical tables.  Report files and their manifest live under
the run's separate report directory.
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
from matplotlib.colors import LogNorm
import numpy as np


COLORS = ["#264653", "#2a9d8f", "#cf603d", "#9970ab", "#b59922", "#4d7ea8",
          "#687d33", "#bd518a", "#98672a", "#706f80"]
FIGURE_NAMES = [
    "00_analytic_dispersion_and_density_controls",
    "01_physical_and_soliton_structure_factors",
    "02_fft_representation_and_grid_convergence",
    "03_collective_mode_character",
    "04_bloch_dispersion_and_density_visibility",
    "05_gap_resolution_and_pinning_dependence",
    "06_low_band_width_and_approximants",
    "07_relaxed_mean_phase_corrugation",
    "08_hull_geometry_and_numerical_validation",
]


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def load_npz(path):
    with np.load(path, allow_pickle=False) as raw:
        return {key: raw[key].copy() for key in raw.files}


def style():
    plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":9,
        "axes.titlesize":10, "axes.labelsize":9, "figure.titlesize":15,
        "legend.fontsize":7, "axes.spines.top":False,"axes.spines.right":False,
        "axes.grid":True,"grid.alpha":.18,"grid.linewidth":.6,
        "savefig.facecolor":"white","svg.fonttype":"none","pdf.fonttype":42})


def grid(title, subtitle):
    fig, axs = plt.subplots(2,2,figsize=(12.2,8.5))
    fig.suptitle(title,y=.98,fontweight="bold")
    fig.text(.5,.935,subtitle,ha="center",fontsize=9,color="#555555")
    fig.subplots_adjust(left=.085,right=.965,bottom=.10,top=.86,wspace=.29,hspace=.44)
    return fig,axs


def label(ax, title, x, y):
    ax.set_title(title,loc="left",fontweight="bold")
    ax.set_xlabel(x);ax.set_ylabel(y)


def missing(ax, message):
    ax.axis("off");ax.text(.5,.5,textwrap.fill(message,62),ha="center",va="center",transform=ax.transAxes)


def positive(values):
    return np.maximum(np.asarray(values,dtype=float),np.finfo(float).tiny)


def sci(value):
    return f"{float(value):.3g}"


class Dataset:
    def __init__(self, run):
        self.run=Path(run)
        self.input_hashes={}
        raw=(self.run/"results.json").read_bytes()
        self.result=json.loads(raw)
        self.input_hashes[self.run/"results.json"]=hashlib.sha256(raw).hexdigest()
        self.states=sorted(self.result["states"],key=lambda r:(r["g"],r["N"]))
        self.gs=sorted({r["g"] for r in self.states})
        self.ns=sorted({r["N"] for r in self.states})
        self.colors={g:COLORS[i%len(COLORS)] for i,g in enumerate(self.gs)}
        self.phase_path=self.run/"phases.json"
        self.phases=None
        if self.phase_path.exists():
            raw=self.phase_path.read_bytes();self.phases=json.loads(raw)
            self.input_hashes[self.phase_path]=hashlib.sha256(raw).hexdigest()
        self.inputs={self.run/"results.json"}
        if self.phases is not None:self.inputs.add(self.phase_path)
        self.controls_path=self.run/"validation"/"controls"/"controls.json"
        self.controls=None
        if self.controls_path.exists():
            raw=self.controls_path.read_bytes();self.controls=json.loads(raw)
            self.input_hashes[self.controls_path]=hashlib.sha256(raw).hexdigest()
            self.inputs.add(self.controls_path)
        self.audit_path=self.run/"validation"/"audit_final.json"
        self.audit=None
        if self.audit_path.exists():
            raw=self.audit_path.read_bytes();self.audit=json.loads(raw)
            self.input_hashes[self.audit_path]=hashlib.sha256(raw).hexdigest()
            self.inputs.add(self.audit_path)
        self.algorithm_reviews=[]
        for name in ("backend_comparison.json","static_compliance_review.json"):
            path=self.run/"validation"/"backend_comparison"/name
            if path.exists():
                raw=path.read_bytes();self.algorithm_reviews.append(json.loads(raw))
                self.inputs.add(path);self.input_hashes[path]=hashlib.sha256(raw).hexdigest()
        self._spectra={};self._modes={}

    def control_npz(self,name):
        path=self.controls_path.parent/self.controls["analytic"][name]
        self.inputs.add(path);self.input_hashes[path]=sha256(path)
        return load_npz(path)

    def all_checks(self):
        return (self.result.get("checks",[])+
            (self.phases.get("checks",[]) if self.phases else [])+
            (self.phases.get("derived_checks",[]) if self.phases else [])+
            (self.controls.get("checks",[]) if self.controls else []))

    def representative(self,g):
        return max((r for r in self.states if r["g"]==g),key=lambda r:r["N"])

    def spectrum(self,row):
        path=self.run/row["spectrum_path"];self.inputs.add(path)
        if path not in self._spectra:
            self.input_hashes[path]=sha256(path);self._spectra[path]=load_npz(path)
        return self._spectra[path]

    def modes(self,row,theta=0):
        branch=min(row["branches"],key=lambda r:abs(r["theta"]-theta))
        path=self.run/branch["path"];self.inputs.add(path)
        if path not in self._modes:
            self.input_hashes[path]=sha256(path);self._modes[path]=load_npz(path)
        return self._modes[path]

    def rows(self,g):
        return sorted((r for r in self.states if r["g"]==g),key=lambda r:r["N"])


def sparse_symlog_ticks(ax,axis="y"):
    lower,upper=ax.get_ylim() if axis=="y" else ax.get_xlim()
    values=np.r_[-10.**np.arange(0,-13,-4),0,10.**np.arange(-12,1,4)]
    values=sorted(v for v in values if lower<=v<=upper)
    if axis=="y":ax.set_yticks(values)
    else:ax.set_xticks(values)


def controls_figure(d):
    fig,a=grid("0 | Analytic controls for dispersion and physical diffraction",
        "Exact harmonic spectra and explicitly repeated cells validate the Bloch and density conventions")
    if d.controls is None:
        for ax in a.flat:missing(ax,"The analytic control dataset has not yet been supplied.")
        return fig
    s=d.control_npz("dispersion_npz");p=d.control_npz("diffraction_npz");r=d.control_npz("explicit_repetition_npz")
    for name,color in (("free",COLORS[0]),("locked",COLORS[2])):
        a[0,0].plot(s["theta"],s[f"exact_{name}_lambda"][:,0],color=color,lw=1.5,label=f"{name}: analytic")
        a[0,0].plot(s["theta"][::3],s[f"{name}_lambda"][::3,0],"o",mfc="none",color=color,ms=4,label=f"{name}: eigensolver")
        error=np.max(abs(s[f"{name}_lambda"]-s[f"exact_{name}_lambda"]),axis=1)
        a[0,1].semilogy(s["theta"],positive(error),".-",ms=3,color=color,label=name)
    for name,color in (("locked",COLORS[0]),("uniform_twisted",COLORS[1])):
        a[1,0].plot(p[f"{name}_Q"]/(2*np.pi),p[f"{name}_S"],"o",mfc="none",ms=4,color=color,label=name.replace("_"," "))
        a[1,0].plot(p[f"{name}_Q"]/(2*np.pi),p[f"{name}_exact_S"],"+",ms=4,color=color)
    a[1,1].plot(np.arange(len(r["explicit_lambda"])),r["explicit_lambda"],"k-",lw=1.2,label="Explicit repeated-cell matrix")
    a[1,1].plot(np.arange(len(r["union_Bloch_lambda"])),r["union_Bloch_lambda"],"o",mfc="none",ms=4,color=COLORS[2],label="Union of Bloch sectors")
    label(a[0,0],"(a) Lowest free and locked-chain curvatures",r"Bloch phase $\theta$",r"$\lambda_0=\Omega_0^2$")
    label(a[0,1],"(b) All-band error against the exact formulas",r"$\theta$",r"Maximum $|\lambda-\lambda_{exact}|$")
    label(a[1,0],"(c) Correct Bragg positions on physical rings",r"$Q/(2\pi)$",r"$S_p(Q)$")
    label(a[1,1],"(d) Explicit repetition equals Bloch decomposition","Sorted eigenvalue index",r"Signed $\lambda$")
    for ax in a.flat:ax.legend(loc="best")
    return fig


def structure_figure(d):
    fig,a=grid("1 | Density structure in physical and particle-index coordinates",
        "Static coherent structure factors at fixed soliton density; zero-temperature configurations")
    for g in d.gs:
        r=d.representative(g);s=d.spectrum(r);c=d.colors[g];tag=f"g={g:g}, N={r['N']}"
        sat=(s["k"]-r["L"])/r["j"]
        take=abs(sat)<=4.1
        a[0,0].semilogy(sat[take],positive(s["particle_S"][take]/r["N"]),".-",lw=.8,ms=2,color=c,label=tag)
        a[0,1].semilogy(s["soliton_k"]/r["j"],positive(s["soliton_S"]/r["j"]),".-",lw=.8,ms=2,color=c,label=f"g={g:g}")
        take=(s["topological_k"]>=0)&(s["topological_k"]<=6*r["j"])
        scale=max(float(np.max(s["topological_S"])),1e-300)
        a[1,0].semilogy(s["topological_k"][take]/r["j"],positive(s["topological_S"][take]/scale),".-",lw=.8,ms=2,color=c,label=f"g={g:g}")
        count=min(r["N"],int(np.ceil(2.7*r["N"]/r["j"])))
        a[1,1].plot(np.arange(count),s["rho_topological"][:count],color=c,lw=1,label=f"g={g:g}")
    label(a[0,0],"(a) Particle peaks around the substrate reciprocal vector",r"Satellite coordinate $(k-L)/j$",r"$S_p(Q_k)/N$")
    label(a[0,1],"(b) Physical soliton-center density",r"Reciprocal index $k/j$",r"$S_s(Q_k)/N_s$")
    label(a[1,0],"(c) Connected topological-density spectrum",r"Particle-index reciprocal index $k/j$","Power / maximum at this g")
    label(a[1,1],"(d) Nonlinear profiles behind the peaks","Particle-index bond i",r"$u_{i+1}-u_i$")
    for ax in a.flat:ax.legend(loc="best")
    for ax in (a[0,0],a[0,1],a[1,0]):ax.set_ylim(1e-16,2)
    return fig


def fft_figure(d):
    fig,a=grid("2 | Physical-grid FFT checked against direct Fourier sums",
        "CIC assignment-window correction retains alias errors; matched physical reciprocal points are essential")
    for g in d.gs:
        rows=[r for r in d.result["fft_rows"] if r["g"]==g]
        n=max(r["N"] for r in rows);rows=sorted((r for r in rows if r["N"]==n),key=lambda r:r["grid_size"])
        c=d.colors[g]
        a[0,0].loglog([r["grid_size"] for r in rows],positive([r["amplitude_error_corrected"] for r in rows]),"o-",color=c,label=f"g={g:g}, N={n}")
        a[0,1].loglog([r["grid_size"] for r in rows],positive([r["power_error_corrected"] for r in rows]),"o-",color=c,label=f"g={g:g}")
        r=d.representative(g);s=d.spectrum(r)
        factors=sorted(int(key.rsplit("_",1)[-1]) for key in s if key.startswith("fft_S_"))
        error=abs(s[f"fft_S_{max(factors)}"]-s["particle_S"])/r["N"]
        a[1,0].semilogy(s["Q"]/(2*np.pi),np.where(error>0,error,np.nan),lw=.7,color=c,label=f"g={g:g}")
    r=d.representative(d.gs[0]);s=d.spectrum(r);take=abs(s["k"]-r["L"])<=3*r["j"]
    xx=(s["k"][take]-r["L"])/r["j"]
    a[1,1].semilogy(xx,positive(s["particle_S"][take]/r["N"]),"k.-",lw=1,ms=3,label="Direct point sum")
    factors=sorted(int(key.rsplit("_",1)[-1]) for key in s if key.startswith("fft_S_"))
    for i,factor in enumerate(factors):
        ls=[":","--","-.","-"][i%4]
        a[1,1].semilogy(xx,positive(s[f"fft_S_{factor}"][take]/r["N"]),ls,lw=.8,label=f"CIC FFT factor {factor}")
    label(a[0,0],"(a) Grid refinement: complex-amplitude error","Number of physical-grid nodes M",r"$\max |A_{FFT}-A_{direct}|/N$")
    label(a[0,1],"(b) Grid refinement: power error","Number of physical-grid nodes M",r"$\max |S_{FFT}-S_{direct}|/N$")
    label(a[1,0],"(c) Finest-grid error over physical wavevector",r"$Q/(2\pi)$",r"$|S_{FFT}-S_{direct}|/N$")
    a[1,0].set_ylim(1e-16,1e-2)
    label(a[1,1],"(d) Resolved satellite pattern at weak coupling",r"$(k-L)/j$",r"$S_p/N$")
    a[1,1].set_ylim(1e-16,2)
    for ax in a.flat:ax.legend(loc="best")
    return fig


def mode_figure(d):
    fig,a=grid("3 | Collective motion must be identified before calling it a phason",
        "Signed curvatures, overlap with modulation translation, subspace reconstruction and mode extent")
    for g in d.gs:
        r=d.representative(g);m=d.modes(r);c=d.colors[g];count=min(len(m["eigenvalues"]),r["j"]+4)
        xx=np.arange(count)/r["j"]
        a[0,0].plot(xx,m["eigenvalues"][:count],".-",lw=.8,ms=3,color=c,label=f"g={g:g}, N={r['N']}")
        a[0,1].plot(xx,m["phase_overlap"][:count],".-",lw=.8,ms=3,color=c,label=f"g={g:g}")
        a[1,1].scatter(m["eigenvalues"][:count],m["participation"][:count],s=15,color=c,label=f"g={g:g}")
    r=d.representative(d.gs[0]);m=d.modes(r);v=m["eigenvectors"][:,:r["j"]];t=m["phase_tangent"]
    projection=v@(v.conj().T@t)
    norm=max(float(np.max(abs(t))),1e-300);cut=min(r["N"],int(np.ceil(2.7*r["N"]/r["j"])))
    a[1,0].plot(np.arange(cut),np.real(t[:cut])/norm,"k-",lw=1.5,label="Modulation-translation tangent")
    a[1,0].plot(np.arange(cut),np.real(projection[:cut])/norm,color=d.colors[d.gs[0]],lw=1,ls="--",label="Projection onto first j modes")
    label(a[0,0],"(a) Lowest signed Hessian eigenvalues",r"Sorted mode index / j",r"$\lambda=\Omega^2$")
    a[0,0].set_yscale("symlog",linthresh=1e-12)
    sparse_symlog_ticks(a[0,0])
    label(a[0,1],"(b) Individual overlap with collective phase tangent",r"Sorted mode index / j","Squared normalized overlap")
    a[0,1].set_ylim(-.03,1.03)
    label(a[1,0],"(c) Phase tangent recovered by the low-mode subspace","Particle index i","Displacement / maximum tangent")
    label(a[1,1],"(d) Spatial extent of the modes",r"Signed curvature $\lambda$","Participation fraction")
    a[1,1].set_xscale("symlog",linthresh=1e-12);a[1,1].set_ylim(-.03,1.03)
    sparse_symlog_ticks(a[1,1],"x")
    for ax in a.flat:ax.legend(loc="best")
    return fig


def dispersion_figure(d):
    fig,a=grid("4 | Bloch dispersion and density visibility",
        "Perturbation wavevector q=theta/L; a small-q spectrum is separate from the structural carrier Q")
    scatter=None
    for g in d.gs:
        r=d.representative(g);c=d.colors[g];bs=sorted(r["branches"],key=lambda x:x["theta"])
        theta=np.array([b["theta"] for b in bs]);lam=np.array([b["lambda0"] for b in bs]);floor=np.array([b["resolution"] for b in bs])
        a[0,0].plot(theta,lam,"o-",ms=4,color=c,label=f"g={g:g}, N={r['N']}")
        a[0,0].fill_between(theta,-floor,floor,color=c,alpha=.10)
        a[0,1].plot(theta,[b["low_band_phase_overlap"] for b in bs],"o-",ms=4,color=c,label=f"g={g:g}")
        a[1,0].plot(theta,[b["low_band_width"] for b in bs],"o-",ms=4,color=c,label=f"g={g:g}")
    r=d.representative(d.gs[0])
    for b in r["branches"]:
        m=d.modes(r,b["theta"]);take=m["eigenvalues"]>b["resolution"]
        # Weight near the physical particle carrier (second row in persisted API).
        weight=m["density_weights"][1,take] if m["density_weights"].shape[0]>1 else m["density_weights"][0,take]
        scatter=a[1,1].scatter(np.full(np.count_nonzero(take),b["theta"]),np.sqrt(m["eigenvalues"][take]),
            c=positive(weight),cmap="viridis",norm=LogNorm(vmin=1e-8,vmax=max(1.,float(np.max(weight)) if len(weight) else 1.)),s=30)
    label(a[0,0],"(a) Lowest signed branch and resolution band",r"Bloch phase $\theta=qL$",r"$\lambda_0(\theta)$")
    a[0,0].set_yscale("symlog",linthresh=1e-12)
    sparse_symlog_ticks(a[0,0])
    label(a[0,1],"(b) Collective tangent contained in first j modes",r"$\theta=qL$","Squared subspace overlap")
    a[0,1].set_ylim(-.03,1.03)
    label(a[1,0],"(c) Width of the low-mode cluster",r"$\theta=qL$",r"$\lambda_{j-1}-\lambda_0$")
    a[1,0].set_yscale("symlog",linthresh=1e-13)
    label(a[1,1],f"(d) Resolved modes visible near particle carrier, g={r['g']:g}",r"$\theta=qL$",r"Resolved $\Omega$")
    if scatter is not None:fig.colorbar(scatter,ax=a[1,1],label="Harmonic density-projection weight",fraction=.045,pad=.04)
    for ax in (a[0,0],a[0,1],a[1,0]):ax.legend(loc="best")
    return fig


def gap_figure(d):
    fig,a=grid("5 | Gap diagnosis retains numerical resolution",
        "Open downward markers denote unresolved frequency scales, not measured zero frequencies")
    for ni,n in enumerate(d.ns):
        rows=sorted((r for r in d.states if r["N"]==n),key=lambda r:r["g"]);x=np.array([r["g"] for r in rows]);color=COLORS[ni%len(COLORS)]
        lam=np.array([r["lambda0"] for r in rows]);res=np.array([r["lambda_resolution"] for r in rows])
        a[0,0].plot(x,lam,"o-",color=color,ms=4,label=f"N={n}");a[0,0].fill_between(x,-res,res,color=color,alpha=.12)
        resolved=[r for r in rows if r["omega0"] is not None]
        unresolved=[r for r in rows if r["omega0"] is None]
        if resolved:a[0,1].loglog([r["g"] for r in resolved],[r["omega0"] for r in resolved],"o-",color=color,ms=4,label=f"N={n}, resolved")
        if unresolved:a[0,1].loglog([r["g"] for r in unresolved],[r["omega_resolution"] for r in unresolved],"v",mfc="none",color=color,ms=6,label=f"N={n}, unresolved scale")
        a[1,1].semilogx(x,lam/res,"o-",color=color,ms=4,label=f"N={n}")
    for g in d.gs:
        tag=(f"g={g:.2e}").replace("e-0","e-").replace("e+0","e+")
        rows=d.rows(g);a[1,0].plot([r["N"] for r in rows],[r["low_band_phase_overlap"] for r in rows],"o-",color=d.colors[g],ms=4,label=tag)
        a[1,0].plot([r["N"] for r in rows],[r["phase_overlap_lowest"] for r in rows],"x:",color=d.colors[g],ms=4,label="_nolegend_")
    label(a[0,0],"(a) Signed q=0 curvature and accuracy bands","Substrate coupling g",r"$\lambda_0$ and $\pm\epsilon_\lambda$")
    a[0,0].set_xscale("log");a[0,0].set_yscale("symlog",linthresh=1e-12)
    lower=-1.4*max(r["lambda_resolution"] for r in d.states)
    upper=1.5*max(max(r["lambda0"],r["lambda_resolution"]) for r in d.states)
    a[0,0].set_ylim(lower,upper);sparse_symlog_ticks(a[0,0])
    label(a[0,1],"(b) Positive gap versus unresolved frequency scale","Substrate coupling g",r"$\Omega_0$ or $\sqrt{\epsilon_\lambda}$")
    label(a[1,0],"(c) Solid: low subspace; dotted: lowest individual mode","Particle count N","Squared phase-tangent overlap")
    a[1,0].set_ylim(-.03,1.03)
    label(a[1,1],"(d) Curvature-to-resolution ratio","Substrate coupling g",r"$\lambda_0/\epsilon_\lambda$")
    a[1,1].axhline(1,color="k",lw=.8,ls="--");a[1,1].axhline(-1,color="k",lw=.8,ls=":");a[1,1].set_yscale("symlog",linthresh=2)
    for ax in a.flat:
        if ax is a[1,0]:ax.legend(loc="center right",fontsize=6.5,ncol=2,columnspacing=.8,handlelength=1.4)
        else:ax.legend(loc="best",fontsize=6.5)
    return fig


def bandwidth_figure(d):
    fig,a=grid("6 | Collective-band width and rational approximants",
        "N changes the rational approximation at nearly fixed density; these are not critical-window scaling fits")
    for ni,n in enumerate(d.ns):
        rows=sorted((r for r in d.states if r["N"]==n),key=lambda r:r["g"]);c=COLORS[ni%len(COLORS)]
        a[0,0].loglog([r["g"] for r in rows],positive([r["low_band_width"] for r in rows]),"o-",color=c,ms=4,label=f"N={n}")
        a[0,1].semilogx([r["g"] for r in rows],[r["low_band_width"]/r["lambda_resolution"] for r in rows],"o-",color=c,ms=4,label=f"N={n}")
    for g in d.gs:
        rows=d.rows(g);a[1,0].loglog([r["N"] for r in rows],positive([r["low_band_width"] for r in rows]),"o-",color=d.colors[g],ms=4,label=f"g={g:g}")
        r=d.representative(g);m=d.modes(r);j=min(r["j"],len(m["eigenvalues"]))
        a[1,1].plot(np.arange(j)/r["j"],m["eigenvalues"][:j],".-",color=d.colors[g],ms=3,label=f"g={g:g}, N={r['N']}")
    label(a[0,0],"(a) Low-band curvature width at q=0","Substrate coupling g",r"$W_\lambda=\lambda_{j-1}-\lambda_0$")
    label(a[0,1],"(b) Can the width itself be resolved?","Substrate coupling g",r"$W_\lambda/\epsilon_\lambda$")
    a[0,1].set_yscale("log");a[0,1].axhline(1,color="k",lw=.8,ls="--")
    label(a[1,0],"(c) Width across increasingly accurate approximants","Particle count N",r"$W_\lambda$")
    label(a[1,1],"(d) Resolved or clustered curvature pattern",r"Sorted mode index / j",r"Signed $\lambda$")
    a[1,1].set_yscale("symlog",linthresh=1e-12)
    for ax in a.flat:ax.legend(loc="best")
    return fig


def _field(row, *names, default=None):
    for name in names:
        if name in row and row[name] is not None:return row[name]
    return default


def phase_figure(d):
    fig,a=grid("7 | Relaxed mean-phase energy corrugation",
        "A constrained collective-coordinate path is a diagnostic, not a certified minimum-energy migration barrier")
    if d.phases is None:
        for ax in a.flat:missing(ax,"The relaxed mean-phase scan has not yet been supplied. This panel is intentionally uncomputed.")
        return fig
    rows=d.phases.get("rows",[]);summaries=d.phases.get("summaries",[])
    compliance_available=any(r.get("static_mean_stiffness_intensive") is not None for r in summaries)
    for g in sorted({r["g"] for r in rows}):
        ns=sorted({r["N"] for r in rows if r["g"]==g});n=ns[-1]
        allrows=[r for r in rows if r["g"]==g and r["N"]==n]
        grouped={t:[r for r in allrows if r["t_fraction"]==t] for t in sorted({r["t_fraction"] for r in allrows})}
        rr=[min(group,key=lambda r:float(_field(r,"energy_relative","energy_relative_total",default=0))) for group in grouped.values()]
        color=d.colors.get(g,COLORS[0]);tag=f"g={g:g}, N={n}"
        e=np.array([float(_field(r,"energy_relative","energy_relative_total",default=0)) for r in rr])
        a[0,0].plot([r["t_fraction"] for r in rr],e/n,"o-",color=color,ms=3,label=tag)
        upper=[max(float(_field(r,"energy_relative","energy_relative_total",default=0)) for r in group)/n for group in grouped.values()]
        a[0,0].fill_between([r["t_fraction"] for r in rr],e/n,upper,color=color,alpha=.12)
        period=float(rr[0]["phase_period"])
        a[1,0].plot([r["t_fraction"] for r in rr],e/(n*period**2),"o-",color=color,ms=3,label=tag)
        if not compliance_available:
            force=[float(_field(r,"projected_max_force","projected_force",default=np.nan)) for r in rr]
            a[1,1].semilogy([r["t_fraction"] for r in rr],positive(force),"o-",color=color,ms=3,label=tag)
    for ni,n in enumerate(sorted({r["N"] for r in summaries})):
        rr=sorted((r for r in summaries if r["N"]==n),key=lambda r:r["g"]);color=COLORS[ni%len(COLORS)]
        corr=[float(_field(r,"corrugation_total",default=np.nan)) for r in rr]
        floor=[float(_field(r,"empirical_energy_floor",default=np.nan)) for r in rr]
        resolved=np.array(corr)>np.array(floor)
        if np.any(resolved):
            a[0,1].loglog(np.array([r["g"] for r in rr])[resolved],np.array(corr)[resolved],"o-",color=color,ms=4,label=f"N={n}, resolved range")
        if np.any(~resolved):
            a[0,1].loglog(np.array([r["g"] for r in rr])[~resolved],np.array(floor)[~resolved],"v",mfc="none",color=color,ms=5,label=f"N={n}, unresolved scale")
        a[0,1].loglog([r["g"] for r in rr],positive(floor),"x:",color=color,ms=4,alpha=.7)
        stiffness=[r for r in rr if r.get("static_mean_stiffness_intensive") is not None]
        if compliance_available and stiffness:
            a[1,1].loglog([r["g"] for r in stiffness],[r["static_mean_stiffness_intensive"] for r in stiffness],
                "o-",color=color,ms=4,label=f"N={n}, inverse-H compliance")
            for r in stiffness:
                probes=r.get("local_curvature_probes",[])
                valid=[p for p in probes if p.get("force_probe_status")=="resolved_local_force_response"
                    and p.get("kappa_force_intensive") is not None and p["kappa_force_intensive"]>0]
                if valid:a[1,1].loglog([r["g"]]*len(valid),[p["kappa_force_intensive"] for p in valid],
                    "x",color=color,ms=5,ls="none")
    label(a[0,0],"(a) Energy along a relaxed constrained phase path","Fraction of exact rational phase period",r"$(E-E_{min})/N$")
    label(a[0,1],"(b) Corrugation versus empirical energy resolution","Substrate coupling g","Total constrained energy range")
    label(a[1,0],"(c) Remove the shrinking rational phase period","Fraction of exact rational phase period",r"$(E-E_{min})/(N T_{phase}^2)$")
    if compliance_available:
        label(a[1,1],"(d) Independent intensive mean-stiffness checks","Substrate coupling g",r"$\kappa_{mean}$ (crosses: local force probes)")
        probes=[p for r in summaries for p in r.get("local_curvature_probes",[])]
        resolved=sum(p.get("force_probe_status")=="resolved_local_force_response" for p in probes)
        a[1,1].text(.03,.04,f"Local-force probes: {resolved} resolved; {len(probes)-resolved} unresolved (omitted)",
            transform=a[1,1].transAxes,fontsize=6.3,bbox=dict(facecolor="white",alpha=.8,edgecolor="none"))
    else:
        label(a[1,1],"(d) Residual force orthogonal to the constraint","Fraction of exact rational phase period","Maximum projected force")
    for ax in a.flat:ax.legend(loc="best",fontsize=6.5)
    return fig


def hull_figure(d):
    fig,a=grid("8 | Equilibrium hull geometry, approximant accuracy and checks",
        "Ordering and numerical consistency are assessed before interpreting possible pinning")
    for g in d.gs:
        r=d.representative(g);u=d.spectrum(r)["u"];i=np.arange(r["N"])
        phase=(i*r["j"] % r["N"])/r["N"];lift=u-np.floor(i*r["j"]/r["N"]);order=np.argsort(phase)
        phase=phase[order];lift=lift[order];lift-=lift[0]
        step=np.r_[np.diff(lift),lift[0]+1-lift[-1]]
        a[0,0].plot(phase,lift,".",ms=2,color=d.colors[g],label=f"g={g:g}, N={r['N']}")
        a[0,1].plot(phase,abs(step),".",ms=2,color=d.colors[g],label=f"g={g:g}")
    for g in d.gs:
        rows=d.rows(g);a[1,0].loglog([r["N"] for r in rows],positive([abs(r.get("density_error",r["s"]-d.result["config"]["target_density"])) for r in rows]),"o-",ms=4,color=d.colors[g],label=f"g={g:g}")
    checks=d.all_checks();passed=sum(bool(r["passed"]) for r in checks)
    categories=Counter()
    for r in checks:
        key=r["name"].split(":")[-1].split("_theta")[0]
        categories[key]+=1
    a[1,1].axis("off")
    lines=[f"Numerical checks: {passed}/{len(checks)} pass",f"Saved equilibrium states: {len(d.states)}",f"Rational approximants: {len(d.ns)}",f"Coupling values: {len(d.gs)}",""]
    if d.audit:
        audit=d.audit["summary"]
        lines[1:1]=[f"Independent audit: {audit['passed_check_count']}/{audit['check_count']} pass"]
    if d.algorithm_reviews:
        lines[2:2]=["Algorithm crosschecks: "+str(sum(r['passed'] for r in d.algorithm_reviews))+"/"+str(sum(r['total_checks'] for r in d.algorithm_reviews))+" pass"]
    for name,count in categories.most_common(9):lines.append(f"{name.replace('_',' ')}: {count}")
    a[1,1].text(.03,.97,"\n".join(lines),va="top",transform=a[1,1].transAxes,fontsize=9)
    label(a[0,0],"(a) Lifted equilibrium hull on the rotation circle",r"Rotation phase $(ij\ \mathrm{mod}\ N)/N$",r"$h(\alpha)-h(0)$")
    label(a[0,1],"(b) Neighboring sampled hull increments","Rotation phase","Absolute cyclic increment")
    a[0,1].set_yscale("symlog",linthresh=1e-13);sparse_symlog_ticks(a[0,1])
    label(a[1,0],"(c) Fixed irrational-target density approximation","Particle count N",r"$|j/N-s_\infty|$")
    for ax in (a[0,0],a[0,1],a[1,0]):ax.legend(loc="best")
    return fig


EXPLANATIONS = [
    ("Analytic dispersion and density controls",
     "The free spring chain has exact Bloch curvatures lambda_m=4 sin²[(theta+2 pi m)/(2N)]. A locked chain at the substrate minimum adds 4 pi² g to each curvature. Panel (a) compares the lowest bands with the exact formulas, and panel (b) shows the maximum error over all computed bands. Panel (c) checks physical point-density diffraction for both an unstrained commensurate ring and a uniformly strained twisted ring; their Bragg positions differ through the physical length L=N+j. Panel (d) compares a matrix built from an explicitly repeated equilibrium with the union of the allowed Bloch sectors of its primitive cell. Agreement tests boundary phases and zone folding independently of the large production calculation. The numerical controls also preserve negative curvature in an unstable reference and reuse an immutable Stage 3 multisoliton state, with provenance and signed soft-mode limitations recorded in controls.json. These checks establish the numerical conventions before a phason interpretation is attempted. They are not substitutes for equilibrium accuracy or irrational-approximant convergence in the production dataset."),
    ("Physical and soliton structure factors",
     "The particle spectrum is the coherent point-density power S_p(Q)=|sum exp(-iQx_n)|^2/N at exact physical ring reciprocal points Q=2 pi k/L. Panel (a) centers on the substrate carrier k=L and measures satellite displacement in units j; peak heights are divided by N. Panel (b) uses physical soliton-center coordinates and normalization by their count. These centers use half-level crossings and piecewise linear interpolation, so weak center-spectrum sidebands require an interpolation-sensitivity check before physical interpretation. The particle spectrum does not depend on center extraction. Panel (c) instead uses connected bond strain on the particle-index ring, with wavevector 2 pi k/N. Its separately normalized ordinate cannot compare absolute scattering strengths across g. Panel (d) shows the nonlinear strain profiles. These three density definitions answer complementary questions, and their coordinates must not be interchanged. A sharp finite-state peak is evidence of spatial organization, not proof of an infinite-system sliding phase, a phason gap, a thermal correlation length or a lifetime. The full particle spectrum includes the forward peak S_p(0)=N, omitted from panel (a)."),
    ("FFT representation and convergence",
     "The direct Fourier sum is the reference, while the FFT is an independently checked physical-space representation. Particles are assigned to a periodic uniform grid by cloud-in-cell weights, conserving total particle count. The corresponding sinc-squared assignment window is divided out. This removes the leading smoothing window but does not remove aliases, so refinement at the same physical wavevectors is essential. Panels (a) and (b) show maximum absolute amplitude and power errors normalized by N rather than dividing by possibly vanishing peak intensities. Individual power-error maxima need not decrease monotonically across these three grids. Panel (c) exposes the finest-grid error versus physical wavevector; values below 1e-16 are outside its display range. Panel (d) compares satellite points across the direct sum and all saved grids. The grid factors determine a power-of-two node count at least factor times L; actual counts are stored in the tables. The direct spectrum remains necessary for weak peaks near FFT alias errors. Grid refinement does not create additional physical wavevector resolution, which remains fixed by the ring length."),
    ("Collective mode character",
     "A Hessian eigenvalue supplies a squared harmonic frequency, but the lowest eigenvector is not automatically a phason. Panel (a) retains signed eigenvalues rather than clipping negative values. Panel (b) measures squared overlap with the normalized modulation-translation tangent. In a cluster of nearly degenerate eigenvalues an eigensolver may rotate individual eigenvectors, redistributing their individual overlaps while preserving the subspace. Panel (c) therefore projects the tangent onto the complete first-j-mode subspace and compares the resulting displacement pattern with the original tangent. This is a coherent linear combination used to identify mode character; it is not a separately fitted exact eigenmode. Panel (d) measures participation fraction, which distinguishes displacement concentrated near a few cores from motion spread over the array. Collective motion can itself have a core-weighted microscopic pattern; a participation fraction below one does not alone disqualify a phason-like mode. Strong tangent capture by a low-mode cluster supports the physical identification but does not resolve a gap below the stated numerical floor."),
    ("Bloch dispersion and visibility",
     "Bloch perturbations satisfy eta_(n+N)=exp(i theta) eta_n while the equilibrium retains its twisted winding. The perturbation wavevector is q=theta/L. The structural density is probed at a carrier Q=G+q, so q and the full scattering wavevector Q have distinct meanings. Panel (a) shows the lowest signed eigenvalue and a band around zero set by the numerical resolution. Panel (b) tests whether the low-mode subspace continues to contain a modulation translation as theta changes. Panel (c) follows the curvature width within the first j modes. Panel (d) colors only resolved positive modes by their linear density-projection weight near the physical particle carrier; unresolved or negative curvatures are not converted into invented frequencies. These weights express visibility under an infinitesimal displacement of a normalized eigenvector. They are not a thermally populated dynamic structure factor, a measured linewidth or a lifetime. The sparse Bloch samples are a convergence pilot, so no long-wavelength velocity law or thermodynamic gap is inferred from their visual shape alone."),
    ("Gap and resolution",
     "The harmonic gap must be distinguished from the accuracy with which it can be measured. The resolution combines represented-operator roundoff, eigenpair residuals and the observed Hessian change upon additional coordinate refinement. It is an empirical diagnostic, not a theorem bounding distance to the global minimizer. Panel (a) displays signed q=0 curvature and its zero-centered resolution band. Panel (b) plots a measured positive frequency only when the curvature exceeds the floor. Open downward triangles indicate the scale sqrt(epsilon_lambda) for unresolved results; they are not points at zero frequency and are not rigorous thermodynamic upper confidence bounds. Panel (c) contrasts individual-mode and low-subspace tangent overlaps to expose degeneracy. Panel (d) makes the resolution decision explicit through lambda/epsilon_lambda. Positive resolved gaps in rational cells can arise from commensuration; their convergence toward the chosen irrational limit must be checked separately. A plotted unresolved point neither proves exact gaplessness nor establishes a pinning threshold."),
    ("Low-band width and approximants",
     "There are j solitons in each rational cell. The first j low modes can represent different relative displacements of their cores, and their squared-frequency width W_lambda=lambda_(j-1)-lambda_0 is a useful measure of their coupling. Panel (a) compares this width across g; panel (b) asks whether it exceeds the same accuracy scale used in the gap diagnosis. Panel (c) compares successively improved approximants to the same irrational density; it is not a finite-size critical-window fit. Panel (d) displays the actual low-eigenvalue cluster rather than compressing it into one width. A narrow band can indicate weak coupling between spatially separated solitons, but a width below the numerical floor is reported as unresolved. The band width, its absolute offset, and its phase-tangent content carry different information: a band can be narrow and gapped, narrow and numerically soft, or broaden as interactions grow. No common power law in N or a universal critical exponent is imposed."),
    ("Relaxed mean-phase corrugation",
     "The phase scan constrains mean displacement while relaxing orthogonal directions. The rational phase period T_phase is 1/N for the coprime production cells. Its energy range is corrugation of this specified path, not a certified depinning barrier. Panel (a) shows the lowest sampled energy per particle and shades branch spread. Panel (b) compares the range with an empirical floor; open markers represent unresolved scales. Panel (c) plots (E-E_min)/(N T_phase²): shrinking raw corrugation need not imply sliding when the period also shrinks. Panel (d), where available, compares intensive stiffness N/(1^T H^-1 1) with resolved local constrained-force probes (crosses). Failed-resolution probes are omitted even if their values happen to agree. The force-resolution estimate is a heuristic scale based on projected tolerance, not a rigorous multiplier-error bound. Small linear-solve backward error also does not guarantee small forward error for an ill-conditioned Hessian. Independent algorithms supply consistency checks, not separate physical replications. A checkpoint without compliance data shows projected stationarity instead. Residuals and all unresolved probes remain in the tables. These diagnostics do not alone fix the infinite-approximant Aubry threshold."),
    ("Hull geometry and numerical acceptance",
     "The rational equilibrium can be arranged by rotation phase alpha=(ij mod N)/N. Removing the integer lift from u gives a sampled hull h(alpha), shown in panel (a). Panel (b) displays neighboring cyclic increments. A discontinuous or steep hull can support a pinned interpretation, but a finite sample always has discrete gaps; the apparent geometry must be checked as the approximant denominator increases. Numerical ordering is also useful for screening states that are unlikely to be ordered ground states, without becoming a global-minimum certificate. Panel (c) shows the actual arithmetic density error relative to the prescribed irrational target. Changing this error is separate from repeating one rational cell to access small Bloch q. Panel (d) summarizes the numerical acceptance records. Detailed values, tolerances, selected attempts, eigenpair residuals and backend names remain in the JSON/CSV tables. Lifetime, thermal sampling, and mismatch-critical exponent extraction are outside this experiment."),
]


def text_page(title, paragraphs, footer=None):
    fig=plt.figure(figsize=(8.27,11.69));fig.patch.set_facecolor("white")
    fig.text(.085,.95,title,fontweight="bold",fontsize=15,va="top")
    y=.90
    for paragraph in paragraphs:
        for line in textwrap.wrap(paragraph,width=91,break_long_words=False,break_on_hyphens=False):
            fig.text(.085,y,line,fontsize=9.3,va="top");y-=.0185
        y-=.020
    if footer:fig.text(.085,.035,footer,fontsize=7,color="#666666")
    return fig


def overview(d):
    checks=d.all_checks();passed=sum(bool(r["passed"]) for r in checks)
    status=Counter(r["gap_status"] for r in d.states)
    gs=", ".join(f"{g:g}" for g in d.gs)
    paragraphs=[
        "This experiment examines physical density structure factors and the coupling dependence of collective harmonic modes in the classical, equal-mass FK chain at T=0. The soliton density is held near a prescribed irrational target by a sequence of rational cells. The mismatch-critical finite-size-scaling study and excitation-lifetime problem remain paused. No physical-time trajectories or finite-temperature samples are generated here.",
        f"The persisted dataset contains {len(d.states)} best-found stationary configurations, {len(d.ns)} rational approximants, and substrate couplings g = {gs}. The target density is s_infinity = {d.result['config']['target_density']:.12g}; the pairs (N,j) are "+", ".join(f"({n},{next(r['j'] for r in d.states if r['N']==n)})" for n in d.ns)+".",
        f"The numerical record reports {passed}/{len(checks)} passing checks. The finite-cell q=0 classifications are "+", ".join(f"{name}: {count}" for name,count in sorted(status.items()))+". These classifications refer to each represented finite equilibrium and its stated empirical accuracy, not to an already extrapolated thermodynamic pinning threshold.",
        "Direct physical point-density sums provide the reference static spectra. Uniform-grid FFTs are checked by the persisted grid-refinement sequence and explicit CIC assignment-window correction. Harmonic eigenvectors are identified through their overlap with a modulation-translation tangent, their spatial participation and their density visibility. The low-mode subspace is retained to avoid overinterpreting arbitrary eigenvectors within near-degenerate clusters.",
        "The report deliberately does not assign a universal g_A, clip signed curvatures to zero, interpret unresolved values as exact gaplessness, infer a lifetime from a static spectrum, or treat these approximant checks as a critical-window exponent fit. The phase-path corrugation is a specifically constrained relaxed diagnostic rather than a certified depinning barrier.",
    ]
    if d.audit:
        audit=d.audit["summary"]
        paragraphs.insert(3,f"A separate final numerical audit reports {audit['passed_check_count']}/{audit['check_count']} passing checks. It re-evaluates saved coordinates, winding, spectra, FFT representations, signed modes, subspace diagnostics and constrained phase records independently of the production acceptance flags. Its full record and scientific qualifications are retained in validation/audit_final.json.")
    if d.algorithm_reviews:
        total=sum(r["total_checks"] for r in d.algorithm_reviews);passed_alg=sum(r["passed"] for r in d.algorithm_reviews)
        paragraphs.append(f"Separate CPU/GPU and static-compliance algorithm comparisons report {passed_alg}/{total} passing checks. These validate numerical consistency on the same physical inputs; their counts are separate from the production checks and final audit, and are not independent physical replications.")
    return text_page("Stage 04 | Density structure and harmonic pinning",paragraphs,
        "Read-only report. Numerical decisions and full provenance remain in the run JSON/CSV/NPZ records.")


def methods_page(d):
    return text_page("Model, algorithms and interpretation",[
        "Model and coordinates. With substrate period and equal mass set to one, x_n=n+u_n and the physical cell length is L=N+j. The displacement twist is u_(n+N)=u_n+j. Physical density reciprocal points are Q_k=2 pi k/L, while the connected topological bond density lives on the particle-index ring with q_k=2 pi k/N. Keeping these two coordinates distinct is essential.",
        "Equilibrium. The C field/lattice framework relaxes several independent starting profiles and continues from neighboring couplings where available. Candidates are compared within a documented empirical energy allowance; ordering is preferred only among competitive candidates. Additional tighter refinements measure force and Hessian changes. The selected state is a best-found stationary configuration, with no assertion of a global-minimum certificate.",
        "Harmonic modes. H e=lambda e, with lambda=Omega^2 in the reduced equal-mass units. At q=0 the configured real eigensolver is used; nonzero Bloch phases use the complex Hermitian periodic operator. Residuals and orthogonality are checked. The frequency floor is inferred from the larger of eigenpair/roundoff diagnostics and measured curvature changes between coordinate refinements. Its construction is empirical and all terms remain available in the records.",
        "Mode identification. The centered finite-difference derivative -du/dn defines a candidate collective translation tangent. Overlap with the first-j-mode subspace supplements individual eigenvector overlap, because numerical eigensolvers can rotate an almost degenerate cluster. Linear density visibility uses -i Q sum_n e_n exp(-iQx_n), with the mode normalization stated in the methods source.",
        "Pinning diagnostics. The q=0 curvature, Bloch variation, low-band width, hull geometry and relaxed mean-phase corrugation are compared across g and rational approximants. This is a fixed-density test. It is distinct from varying mismatch to locate commensurate-incommensurate onset. Finite rational pinning and unresolved numerical softness require explicit convergence checks before assigning an irrational-limit threshold.",
        "Scientific limits. Static coherent peaks describe organization of the saved equilibrium, not a finite-temperature dynamic structure factor. No damping, stochastic bath, line-width fitting, or soliton-lifetime estimate is introduced. No critical exponent is fitted. All new numerical work is separate from the immutable Stage 3 and density-correlation records.",
    ])


def findings_pages(d):
    paragraphs=[]
    for g in d.gs:
        rows=d.rows(g);resolved=[r for r in rows if r["omega0"] is not None]
        text=f"g={g:g}: {len(resolved)}/{len(rows)} finite cells have a resolved positive q=0 curvature. "
        if resolved:text+="The resolved frequencies span "+sci(min(r["omega0"] for r in resolved))+" to "+sci(max(r["omega0"] for r in resolved))+". "
        if len(resolved)<len(rows):
            un=[r for r in rows if r["omega0"] is None]
            text+="Unresolved frequency scales span "+sci(min(r["omega_resolution"] for r in un))+" to "+sci(max(r["omega_resolution"] for r in un))+". "
        text+="The minimum measured phase-tangent capture by the first j modes is approximately "+f"{min(r['low_band_phase_overlap'] for r in rows):.8f}"+"."
        paragraphs.append(text)
    qualifications = [
        "The configured coupling grid and these finite-cell resolution decisions do not alone locate an infinite-approximant Aubry threshold. The structure-factor and mode-visibility calculations are validated independently of that interpretation. No lifetime or critical exponent is estimated.",
        "Raw phase corrugation must be interpreted together with the scanned phase period T_phase. For coprime cells that period shrinks as 1/N, so a decreasing total energy range need not mean weaker intensive restoring stiffness. Figure 7 therefore displays the scaled quantity (E-E_min)/(N T_phase²) as well as the raw energy range and its floor."]
    pages=[]
    for start in range(0,len(paragraphs),4):
        block=paragraphs[start:start+4]
        if start+4>=len(paragraphs):block+=qualifications
        pages.append(text_page("Observed finite-cell results and their limits",block))
    return pages


def write_guide(d,out,files):
    lines=["# Stage 04 figure guide: structure factors and harmonic pinning","",
        "This guide explains each generated PNG and its PDF/SVG counterpart. The renderer reads the numerical records and does not alter them. Lifetime, finite-temperature sampling and critical-window scaling remain paused.",""]
    for i,((title,body),paths) in enumerate(zip(EXPLANATIONS,files),0):
        lines += [f"## {i:02d}. {title}","",f"![{html.escape(title)}]({paths['png']})","",body,"",
            f"Files: [PNG]({paths['png']}), [PDF]({paths['pdf']}), [SVG]({paths['svg']}).",""]
    lines += ["## Data and reproducibility","",
        "`../results.json` contains equilibrium metadata, signed gap classifications, Bloch branches and numerical checks. `../spectra/*.npz` preserves complex point-density amplitudes and every saved FFT grid. `../modes/*.npz` preserves eigenvalues, eigenvectors, residuals, tangent overlaps, participation and density weights. `../phases.json`, when present, preserves the constrained phase scan. CSV tables provide convenient tabular access. `report_manifest.json` records the exact report inputs and generated outputs.","",
        "The physical particle convention is S_p=|sum exp(-iQx)|²/N, with Q=2πk/[N+j]. The soliton-center convention divides by N_s=j. The connected topological convention is |FFT(rho-mean rho)|²/N on the particle-index ring. It equals N times the power normalization stored by the earlier density-correlation pilot.","",
        "Detailed methods are preserved in the source snapshot: STRUCTURE_FACTOR_METHODS.md, BLOCH_MODES_METHODS.md and STAGE04_PHASE_DRIVER.md. Scientific-audit qualifications are in STAGE04_PINNING_SCIENTIFIC_AUDIT.md. No thermodynamic transition threshold should be quoted solely from this pilot's finite rational cells.",""]
    (out/"FIGURE_GUIDE.md").write_text("\n".join(lines))
    cards=[]
    for (title,body),paths in zip(EXPLANATIONS,files):
        cards.append(f'<article><h2>{html.escape(title)}</h2><a href="{paths["png"]}"><img src="{paths["png"]}" alt="{html.escape(title)}"></a><p>{html.escape(body)}</p><p><a href="{paths["pdf"]}">PDF</a> · <a href="{paths["svg"]}">SVG</a></p></article>')
    body='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Stage 04 density structure and harmonic pinning</title><style>body{max-width:1150px;margin:2rem auto;padding:0 1rem;font:17px/1.6 system-ui;color:#203036;background:#fbfcfc}h1,h2{line-height:1.2}article{margin:3rem 0}img{max-width:100%;height:auto;border:1px solid #d7dddd;background:white}a{color:#08636b}p{max-width:1000px}.notice{padding:1rem;background:#edf5f4;border-left:4px solid #2a9d8f}</style><h1>Density structure and harmonic pinning</h1><p class="notice">Static T=0 spectra and Bloch modes at nearly fixed irrational filling. Lifetimes, thermal sampling and critical-window exponent fitting remain paused.</p><p><a href="STAGE04_PHASON_PINNING_REPORT.pdf">Complete illustrated PDF</a> · <a href="FIGURE_GUIDE.md">Detailed figure guide</a> · <a href="report_manifest.json">Report input/output hashes</a></p>'''+"".join(cards)+"</html>"
    (out/"index.html").write_text(body)


def render(run,allow_incomplete=False):
    style();d=Dataset(run)
    if not d.states:raise ValueError("No saved numerical states to render")
    if (d.phases is None or d.controls is None) and not allow_incomplete:
        raise ValueError("phases.json or analytic controls absent; use --allow-incomplete only for a preliminary checkpoint")
    out=d.run/"report";out.mkdir(exist_ok=True);(out/"figures").mkdir(exist_ok=True)
    (out/"source").mkdir(exist_ok=True)
    (out/"source"/"report_phason_pinning.py").write_bytes(Path(__file__).read_bytes())
    functions=[controls_figure,structure_figure,fft_figure,mode_figure,dispersion_figure,gap_figure,bandwidth_figure,phase_figure,hull_figure]
    files=[]
    pdfpath=out/"STAGE04_PHASON_PINNING_REPORT.pdf"
    with PdfPages(pdfpath,metadata={"Title":"Stage 04: density structure and harmonic pinning","Author":"FK Chain numerical experiment","Subject":"Static structure factors, Bloch modes, resolution and constrained phase corrugation"}) as pdf:
        for fig in [overview(d),*findings_pages(d),methods_page(d)]:pdf.savefig(fig);plt.close(fig)
        for name,function,(title,explanation) in zip(FIGURE_NAMES,functions,EXPLANATIONS):
            fig=function(d);paths={}
            for ext in ("png","pdf","svg"):
                target=out/"figures"/(name+"."+ext)
                fig.savefig(target,dpi=180,bbox_inches="tight");paths[ext]=str(target.relative_to(out))
            pdf.savefig(fig,bbox_inches="tight");plt.close(fig);files.append(paths)
            fig=text_page(title,[explanation],footer=f"Figure source: {paths['png']}; full arrays in the numerical NPZ files.")
            pdf.savefig(fig);plt.close(fig)
    write_guide(d,out,files)
    changed=[str(path) for path in d.inputs if sha256(path)!=d.input_hashes[path]]
    if changed:raise RuntimeError("Report inputs changed during rendering: "+", ".join(changed))
    manifest=dict(schema_version=1,renderer_sha256=sha256(__file__),
        preliminary=bool(d.phases is None or d.controls is None or d.audit is None or not d.audit.get("final",False)),
        inputs=[dict(path=str(path.relative_to(d.run)),sha256=d.input_hashes[path],bytes=path.stat().st_size) for path in sorted(d.inputs)],
        outputs=[dict(path=str(path.relative_to(out)),sha256=sha256(path),bytes=path.stat().st_size)
                 for path in sorted(out.rglob("*")) if path.is_file() and path.name!="report_manifest.json"])
    (out/"report_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    return dict(report=str(pdfpath),figures=len(files),inputs=len(manifest["inputs"]),preliminary=manifest["preliminary"])


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run",required=True,type=Path)
    parser.add_argument("--allow-incomplete",action="store_true")
    args=parser.parse_args()
    print(json.dumps(render(args.run,args.allow_incomplete),indent=2))
