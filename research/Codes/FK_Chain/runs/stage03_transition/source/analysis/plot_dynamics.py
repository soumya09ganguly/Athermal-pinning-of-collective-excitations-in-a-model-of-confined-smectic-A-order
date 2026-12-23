#!/usr/bin/env python3
"""Plot and animate recorded FK-chain trajectories.

The input is real C integrator output packed in ``trajectory.npz`` by the run
driver.  Animation frames select saved records; they never construct motion
from a harmonic ansatz.  Matplotlib's Agg backend makes the module usable on a
headless machine.  GIF is always supported; MP4 is optional when ffmpeg exists.
"""

from __future__ import annotations

import argparse
import gc
import json
from pathlib import Path
import subprocess

import matplotlib

matplotlib.use("Agg")
import matplotlib.animation as animation
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
import numpy as np


plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8,
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
})


def _load(case_dir: Path):
    summary = json.loads((case_dir / "summary.json").read_text())
    with np.load(case_dir / "trajectory.npz", allow_pickle=False) as archive:
        data = {name: np.asarray(archive[name], dtype=float).copy()
                for name in ("time", "u", "v", "equilibrium", "mode")}
    t, u, v, equilibrium, mode = (data[k] for k in data)
    n = int(summary["n"])
    if (t.ndim != 1 or len(t) < 2 or u.shape != (len(t), n)
            or v.shape != u.shape or equilibrium.shape != (n,)
            or mode.shape != (n,) or not np.all(np.diff(t) > 0)):
        raise ValueError(f"Inconsistent trajectory shapes or times: {case_dir}")
    if not all(np.all(np.isfinite(a)) for a in data.values()):
        raise ValueError(f"Non-finite trajectory data: {case_dir}")
    amplitude = float(summary["amplitude"])
    if amplitude <= 0 or np.dot(mode, mode) <= 0:
        raise ValueError("Positive amplitude and a nonzero mode are required")
    eta = u - equilibrium
    projection = (eta @ mode) / (amplitude * np.dot(mode, mode))
    return summary, data, eta, projection


def _parameters(summary):
    return (f"N = {int(summary['n'])}, j = {int(summary['j'])}, "
            f"g = {float(summary['g']):g}; "
            f"{summary['method']}, Δτ = {float(summary['dt']):g}; "
            f"A = {float(summary['amplitude']):g}")


def _save_static(fig, base):
    paths = {}
    for suffix in ("png", "pdf", "svg"):
        path = base.with_suffix("." + suffix)
        fig.savefig(path, dpi=180, bbox_inches="tight")
        paths[suffix] = str(path)
    plt.close(fig)
    return paths


def _static(case_dir, summary, data, eta, projection):
    t, equilibrium, mode = data["time"], data["equilibrium"], data["mode"]
    n = len(equilibrium)
    amplitude = float(summary["amplitude"])
    omega = float(summary["omega_mode"])
    fig = plt.figure(figsize=(10.7, 10.2), layout="constrained")
    grid = fig.add_gridspec(3, 1, height_ratios=(1.05, 2.0, 1.2))
    ax_eq = fig.add_subplot(grid[0])
    ax_time = fig.add_subplot(grid[1])
    ax_projection = fig.add_subplot(grid[2])
    title = summary.get("case_title", case_dir.name.replace("_", " ").title())
    fig.suptitle(title + " — recorded conservative dynamics\n" + _parameters(summary),
                 fontsize=13)

    ax_eq.plot(np.arange(n), equilibrium, color="#374151", lw=1.7,
               label=r"Equilibrium $u_n^*$")
    ax_eq.set(xlabel="Particle index n", ylabel=r"Equilibrium $u_n^*$",
              title="The relaxed configuration and the excited mode")
    ax_eq.grid(alpha=0.18)
    ax_mode = ax_eq.twinx()
    ax_mode.plot(np.arange(n), mode, color="#ca6922", lw=1.1,
                 label=r"Mode $e_n$; max $|e_n|=1$")
    ax_mode.set(ylabel=r"Normalized mode $e_n$", ylim=(-1.15, 1.15))
    handles, labels = ax_eq.get_legend_handles_labels()
    handles2, labels2 = ax_mode.get_legend_handles_labels()
    ax_eq.legend(handles + handles2, labels + labels2, loc="upper left",
                 framealpha=0.9)

    image = ax_time.imshow(eta / amplitude, origin="lower", aspect="auto",
                           interpolation="nearest", cmap="RdBu_r", vmin=-1.1,
                           vmax=1.1, extent=(-0.5, n - 0.5, t[0], t[-1]))
    fig.colorbar(image, ax=ax_time, label=r"$\eta_n(\tau)/A$", pad=0.015,
                 shrink=0.9)
    ax_time.set(xlabel="Particle index n", ylabel=r"Reduced time $\tau$",
                title=r"Space–time map: $\eta_n(\tau)=u_n(\tau)-u_n^*$")

    ax_projection.plot(t, projection, color="#17687b", lw=1.4,
                       label="Projection of the C trajectory")
    ax_projection.plot(t, np.cos(omega * t), color="black", ls="--", lw=1.0,
                       label=r"Harmonic prediction $\cos(\Omega\tau)$")
    ax_projection.set(xlabel=r"Reduced time $\tau$",
                      ylabel=r"$\langle\eta,e\rangle/(A\langle e,e\rangle)$",
                      title=f"Mode coordinate; Hessian prediction Ω = {omega:.8g}")
    ax_projection.legend(loc="lower left")
    ax_projection.grid(alpha=0.2)
    ax_projection.set_xlim(t[0], t[-1])
    return _save_static(fig, case_dir / f"time_domain_{case_dir.name}")


def _window(equilibrium, j):
    n = len(equilibrium)
    # A short real-space window makes the small displacement visible; the two
    # lower panels always retain the complete chain.
    count = min(n, 24 if abs(j) == 1 else (40 if j else 32))
    if abs(j) == 1 and n > count:
        # An unwrapped window keeps a kink crossing the periodic boundary whole.
        differences = np.diff(np.r_[equilibrium, equilibrium[0] + j])
        center = int(np.argmax(np.abs(differences)))
        indices = np.arange(center - count // 2, center - count // 2 + count)
    else:
        indices = np.arange(count)
    wraps, base = np.divmod(indices, n)
    x_eq = indices + equilibrium[base] + wraps * j
    return indices, base, x_eq


def _movie(case_dir, summary, data, eta, projection, ffmpeg_path=None):
    t, equilibrium = data["time"], data["equilibrium"]
    n, j = int(summary["n"]), int(summary["j"])
    amplitude = float(summary["amplitude"])
    # This is a display transform only.  Every numerical analysis uses eta itself.
    magnification = float(summary.get("movie_displacement_magnification", 300.0))
    frames = np.unique(np.rint(np.linspace(0, len(t) - 1, min(180, len(t)))).astype(int))
    # GIF delays are multiples of 10 ms; 10 fps is exact in both formats.
    fps = 10
    indices, base, x_eq = _window(equilibrium, j)
    # Both pixel dimensions are even, as required by yuv420p MP4 encoders.
    fig = plt.figure(figsize=(10.6, 7.2), dpi=90, layout="constrained")
    grid = fig.add_gridspec(3, 2, height_ratios=(1.0, 1.8, 0.09),
                           width_ratios=(1.05, 1.0))
    ax_real = fig.add_subplot(grid[0, :])
    ax_profile = fig.add_subplot(grid[1, 0])
    ax_time = fig.add_subplot(grid[1, 1])
    ax_note = fig.add_subplot(grid[2, :])
    ax_note.set_axis_off()
    title = summary.get("case_title", case_dir.name.replace("_", " ").title())
    fig.suptitle(title + " — C trajectory replay\n" + _parameters(summary), fontsize=12)

    margin = max(0.7, 1.2 * magnification * amplitude)
    ax_real.set_xlim(float(x_eq.min() - margin), float(x_eq.max() + margin))
    first_substrate = int(np.floor(x_eq.min() - margin))
    last_substrate = int(np.ceil(x_eq.max() + margin))
    substrate = np.arange(first_substrate, last_substrate + 1)
    ax_real.vlines(substrate, 0.36, 1.03, color="#dedede", lw=0.7, zorder=0)
    ax_real.scatter(x_eq, np.full(len(base), 0.92), s=9, color="#737373",
                    label="Relaxed particle positions", zorder=2)
    springs, = ax_real.plot(x_eq, np.full(len(base), 0.48), color="#a8a8a8", lw=0.8,
                            zorder=1)
    particles = ax_real.scatter(x_eq, np.full(len(base), 0.48), s=20,
                                c=eta[0, base] / amplitude, cmap="RdBu_r",
                                norm=Normalize(-1.1, 1.1), zorder=3)
    ax_real.set(ylim=(0.22, 1.12), yticks=(0.48, 0.92),
                yticklabels=("Moving", "Equilibrium"),
                xlabel=f"Position in substrate periods; moving displacement ×{magnification:g}")
    ax_real.set_title(f"Real-space window: particle indices {indices[0]}…{indices[-1]}",
                      loc="left")
    ax_real.tick_params(axis="y", length=0)
    ax_real.spines[["top", "right", "left"]].set_visible(False)
    timer = ax_real.text(0.995, 1.035, "", transform=ax_real.transAxes,
                         ha="right", fontsize=10)

    particle_indices = np.arange(n)
    profile, = ax_profile.plot(particle_indices, eta[0] / amplitude,
                               color="#17687b", lw=1.3)
    ax_profile.axhline(0, color="#aaaaaa", lw=0.7)
    ax_profile.set(xlabel="Particle index n", ylabel=r"$\eta_n(\tau)/A$",
                   xlim=(-0.5, n - 0.5), ylim=(-1.15, 1.15),
                   title="Instantaneous displacement, full chain")
    ax_profile.grid(alpha=0.18)
    ax_profile.text(0.02, 0.03,
                    r"$\eta_n=u_n-u_n^*$; physical motion before display scaling",
                    transform=ax_profile.transAxes, fontsize=7.5)

    # For the movie the map is transposed: time is horizontal, so its cursor is
    # vertical.  The static figure retains Stage 1's time-on-the-vertical-axis form.
    image = ax_time.imshow((eta / amplitude).T, origin="lower", aspect="auto",
                           interpolation="nearest", cmap="RdBu_r", vmin=-1.1,
                           vmax=1.1, extent=(t[0], t[-1], -0.5, n - 0.5))
    cursor = ax_time.axvline(t[0], color="#111111", lw=1.1)
    ax_time.set(xlabel=r"Reduced time $\tau$", ylabel="Particle index n",
                title="Recorded space–time map")
    fig.colorbar(image, ax=ax_time, label=r"$\eta/A$", fraction=0.045, pad=0.02)
    ax_note.text(0.5, 0.5,
                  "Frames select saved C integration data. Substrate marks are fixed. "
                  "Playback speed is not physical time.",
                  ha="center", va="center", fontsize=7.5, color="#555555")

    def update(saved_frame):
        display_x = x_eq + magnification * eta[saved_frame, base]
        particles.set_offsets(np.column_stack((display_x, np.full(len(base), 0.48))))
        particles.set_array(eta[saved_frame, base] / amplitude)
        springs.set_xdata(display_x)
        profile.set_ydata(eta[saved_frame] / amplitude)
        cursor.set_xdata([t[saved_frame], t[saved_frame]])
        timer.set_text(f"τ = {t[saved_frame]:.2f} / {t[-1]:.2f}")
        return particles, springs, profile, cursor, timer

    # Solve the layout once: all frames share the same axes and dimensions.
    # This also avoids repeated layout work during hundreds of frame renders.
    update(int(frames[0]))
    fig.canvas.draw()
    fig.set_layout_engine(None)
    movie = animation.FuncAnimation(fig, update, frames=frames, interval=1000 / fps,
                                    blit=False, repeat=True, cache_frame_data=False)
    paths = {}
    gif_path = case_dir / f"simulation_{case_dir.name}.gif"
    movie.save(gif_path, writer=animation.PillowWriter(fps=fps), dpi=90)
    paths["gif"] = str(gif_path)
    if ffmpeg_path is None and not animation.writers.is_available("ffmpeg"):
        try:
            import imageio_ffmpeg
            ffmpeg_path = imageio_ffmpeg.get_ffmpeg_exe()
        except (ImportError, RuntimeError):
            pass
    if ffmpeg_path is not None:
        matplotlib.rcParams["animation.ffmpeg_path"] = str(ffmpeg_path)
    encoder = None
    if animation.writers.is_available("ffmpeg"):
        encoder_path = str(matplotlib.rcParams["animation.ffmpeg_path"])
        version_result = subprocess.run([encoder_path, "-version"], check=True,
                                        stdout=subprocess.PIPE,
                                        stderr=subprocess.STDOUT, text=True)
        encoder = {"path": encoder_path,
                   "version": version_result.stdout.splitlines()[0]}
        mp4_path = case_dir / f"simulation_{case_dir.name}.mp4"
        movie.save(mp4_path, writer=animation.FFMpegWriter(
            fps=fps, codec="libx264", bitrate=1500,
            extra_args=["-pix_fmt", "yuv420p", "-movflags", "+faststart"]), dpi=90)
        paths["mp4"] = str(mp4_path)
    metadata = {
        "source": "trajectory.npz; actual saved C integration records",
        "frame_selection": "nearest saved record; no trajectory interpolation",
        "saved_frame_indices": frames.tolist(),
        "saved_frame_times": t[frames].tolist(),
        "fps": fps,
        "playback_seconds": len(frames) / fps,
        "covered_reduced_time": [float(t[frames[0]]), float(t[frames[-1]])],
        "displacement_display_magnification": magnification,
        "physical_data_scaled": False,
        "real_space_particle_indices": indices.tolist(),
        "static_map_axes": {"horizontal": "particle index", "vertical": "reduced time"},
        "movie_map_axes": {"horizontal": "reduced time", "vertical": "particle index"},
        "paths": {key: Path(path).name for key, path in paths.items()},
        "mp4_encoder": encoder,
    }
    metadata_path = case_dir / "movie_metadata.json"
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n")
    paths["metadata"] = str(metadata_path)
    plt.close(fig)
    del movie
    gc.collect()
    return paths


def render_case(case_dir, make_movie=True, *, ffmpeg_path=None):
    """Return paths of figures and movies for one validated trajectory directory."""
    case_dir = Path(case_dir)
    summary, data, eta, projection = _load(case_dir)
    paths = {"figures": _static(case_dir, summary, data, eta, projection)}
    if make_movie:
        paths["movies"] = _movie(case_dir, summary, data, eta, projection,
                                 ffmpeg_path=ffmpeg_path)
    return paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path,
                        help="A case directory or parent containing case directories")
    parser.add_argument("--no-movies", action="store_true")
    parser.add_argument("--ffmpeg", type=Path)
    args = parser.parse_args()
    if (args.run_dir / "trajectory.npz").is_file():
        cases = [args.run_dir]
    else:
        cases = [d for d in sorted(args.run_dir.iterdir())
                 if d.is_dir() and (d / "trajectory.npz").is_file()]
    if not cases:
        parser.error("No trajectory.npz case directories found")
    for case in cases:
        print(json.dumps({case.name: render_case(case, not args.no_movies,
                                                ffmpeg_path=args.ffmpeg)}), flush=True)


if __name__ == "__main__":
    main()
