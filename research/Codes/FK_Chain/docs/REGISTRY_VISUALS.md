# Registry geometry and collective-gap figures

These figures translate the archived scalar FK configurations into the visual language of the three supplied PNG examples. Every black particle position comes from a saved equilibrium. The examples guide the visual representation; they are not used as numerical evidence. The original Stage02 and Stage04 datasets are read without modification.

The output directory is `runs/interpretation_visuals/static`. Each figure has a 300-dpi PNG and editable vector PDF/SVG. Its plotted numerical data are available as CSV in `static/data`; `metadata.json` gives source paths, source SHA256 values, coordinate transforms, interpretation limits, figure captions, and output hashes.

## Physical coordinates and what the drawings represent

In the units used for the calculation, the substrate period and elastic energy scale are one:

\[
 x_n=n+u_n,\qquad u_{n+N}=u_n+j,\qquad L=N+j.
\]

The dimensionless energy is

\[
 \mathcal E=\sum_{n=0}^{N-1}\left\{\frac12
 [u_{n+1}-u_n-\delta]^2+g[1-\cos(2\pi u_n)]\right\}.
\]

Because \(n\) is an integer, the physical substrate energy is equivalently

\[
 U(x_n)=g[1-\cos(2\pi x_n)]=g[1-\cos(2\pi u_n)].
\]

The green curve displays **\(U/g\)**. Each black point has the actual horizontal coordinate \(x_n\), and its display height is \(U(x_n)/g\). Its vertical coordinate is not a second spatial displacement, a potential-energy trajectory, or a measured height of a smectic layer. Dividing by \(g\) allows registry at different couplings to be compared on one scale. The coupling still determines the equilibrium horizontal positions.

The red bars lie at the same horizontal particle positions. They illustrate layer locations in a scalar model. Their height and vertical direction are graphic choices: the FK chain contains no calculated director orientation, layer curvature, or three-dimensional smectic texture. Light gray connectors make the identification of each bar and particle unambiguous.

An integer horizontal origin is subtracted to center each defect. Thus an integer substrate well remains an integer well. A fractional recentering would artificially shift particles relative to the substrate and is not applied. Periodic image positions use \(x_{n+kN}=x_n+kL\), including the imposed winding at the seam.

The local spacing is

\[
 d_n=x_{n+1}-x_n=1+u_{n+1}-u_n.
\]

A positive \(j\) puts \(N\) particles in \(N+j\) substrate periods and produces dilating discommensurations; a negative \(j\) produces compression. The sign names refer to this convention and must be stated when comparing other smectic conventions.

## Figure 01: commensurate and signed discommensurations

**Files:** `01_registry_controls.png`, `.pdf`, `.svg`.

**Inputs:** the actual Stage02 best-found states with \(N=128\), \(g=0.01\), and \(j=0,+1,-1\), selected by the archived `tables/best_found.csv`.

The commensurate control has one particle in each well. A positive discommensuration connects neighboring registry plateaus while accommodating one additional substrate period. A negative discommensuration accommodates one fewer period and locally compresses particle positions. The red marker spacings show this distinction directly.

The off-bottom core particles are the physical compromise between elastic and substrate energies. They need not individually minimize the substrate potential. Their equilibrium condition is the vanishing of the **total** force,

\[
 u_{n+1}-2u_n+u_{n-1}-2\pi g\sin(2\pi u_n)=0.
\]

A core particle near a substrate maximum therefore does not establish an instability. The full, coupled Hessian determines whether a collective perturbation lowers the total energy.

**Suggested caption.** Equilibrium registry geometry in the discrete FK chain at \(N=128\) and \(g=0.01\). Panels show the commensurate state (\(j=0\)), a dilating discommensuration (\(j=+1\)), and a compressing discommensuration (\(j=-1\)). Black points use the computed physical positions \(x_n=n+u_n\). The green display curve is the normalized substrate potential \(U/g\); red bars project the same scalar positions. An integer horizontal origin is subtracted independently in each panel. These bars do not represent a calculated smectic director field.

## Figure 02: collective coordinate, core width, and why overlap matters

**Files:** `02_equilibrium_collective_geometry.png`, `.pdf`, `.svg`.

**Inputs:** actual Stage04 \(N=643,j=5\) states at \(g=10^{-4}\) and \(10^{-2}\), and their saved zero-Bloch-phase eigenvectors.

The left column shows the full displacement profile. Each increase by one is one discommensuration; the five half-integer crossings locate the five centers. The shaded window identifies the center magnified in the middle column. At weak coupling the registry changes over a broad core. Stronger substrate coupling produces much sharper cores and leaves particles away from those cores close to well bottoms. **Core sharpening is a structural observation; it does not by itself establish a pinning transition.**

A collective translation of a continuum profile has the direction \(-\partial_n u\). We use its centered, winding-aware discrete version as a character proxy,

\[
 t_n= -\frac{u_{n+1}-u_{n-1}}{2},\qquad
 \widehat{\boldsymbol t}=\frac{\boldsymbol t}{\|\boldsymbol t\|}.
\]

This proxy is not asserted to be the exact derivative of a continuous family of discrete equilibria. It supplies an independently motivated displacement pattern against which numerical modes can be compared.

For unit-norm Hessian modes \(\boldsymbol e_\alpha\), the one-mode overlap is

\[
 \eta_\alpha=|\boldsymbol e_\alpha^\dagger\widehat{\boldsymbol t}|^2.
\]

A mode with a small eigenvalue is soft. This overlap asks the separate question: **does that soft mode actually move the soliton registry?** The answer cannot be inferred from the eigenvalue alone.

When the lowest \(j\) modes form a nearly degenerate translation band, an eigensolver may choose any orthonormal basis within that band. The invariant diagnostic is the projection onto the entire low-mode subspace:

\[
 \mathsf P_{\rm low}=\sum_{\alpha=0}^{j-1}
 \boldsymbol e_\alpha\boldsymbol e_\alpha^\dagger,\qquad
 P_{\rm low}=\widehat{\boldsymbol t}^{\dagger}
 \mathsf P_{\rm low}\widehat{\boldsymbol t}
 =\sum_{\alpha=0}^{j-1}\eta_\alpha.
\]

The right column plots the translation proxy, its projected vector \(\mathsf P_{\rm low}\widehat{\boldsymbol t}\), and one lowest eigenvector. At \(g=10^{-4}\), a single mode captures essentially all of this direction: \(\eta_0=0.999999842\). At \(g=0.01\), the individual mode shown is predominantly localized at one defect; \(\eta_0=0.200149\), while the whole five-mode band still gives \(P_{\rm low}=0.998316\). A small single-mode overlap here does not mean the collective translation degree of freedom has disappeared.

A large overlap identifies motion character. It does not establish that motion is free: a restoring force can give the same collective coordinate a positive frequency.

**Suggested caption.** Five-soliton equilibrium configurations and translation character at \(N=643,j=5\). The weak-coupling state has broad discommensurations; stronger substrate coupling sharpens their cores. The registry zooms use actual \(x_n=n+u_n\) on the normalized display potential. Unit-norm phase-translation proxies and their projections onto the lowest five modes remain close in both regimes. In the strongly pinned, nearly degenerate band, an individual lowest eigenvector can localize on one defect; the band projection is invariant to changes of eigenvector basis. Equilibrium geometry and overlap identify configuration and mode character, respectively, and are not dynamical trajectories.

## Figure 03: gap softening, Bloch dispersion, and numerical limits

**Files:** `03_gap_softening.png`, `.pdf`, `.svg`.

**Inputs:** all 28 Stage04 states, the archived gap-resolution estimates, and their Bloch-branch results. The dispersion and overlap panels use \(N=643,j=5\).

Linearizing conservative equal-mass dynamics about an equilibrium gives

\[
 \ddot{\boldsymbol\eta}=-\mathsf H\boldsymbol\eta,
 \qquad \mathsf H\boldsymbol e_\alpha
 =\lambda_\alpha\boldsymbol e_\alpha,
 \qquad \Omega_\alpha^2=\lambda_\alpha.
\]

The zero-wavevector translation gap therefore measures a **local restoring curvature**. At stronger coupling this curvature is resolved and positive. Its reduction as \(g\) decreases is the softening shown in panel (a). All four approximants agree closely on the resolved positive frequencies, so their markers are nested rather than shifted to artificial coupling values.

At sufficiently weak coupling, \(|\lambda_0|\) falls below the empirical numerical scale \(\epsilon_\lambda\). These points are plotted as open downward triangles at

\[
 \Omega_{\rm res}=\sqrt{\epsilon_\lambda},
\]

not at zero. This is an empirical resolution scale, not a rigorous statistical confidence limit. The plot supports an unresolved small-gap/sliding candidate regime; it does not demonstrate an exactly zero irrational thermodynamic gap.

Panel (b) displays the lowest branch against \(\theta=qL\), using the Bloch boundary condition

\[
 \eta_{n+N}=e^{i\theta}\eta_n.
\]

A zero-Bloch-phase eigenvalue alone cannot identify propagation: changing \(\theta\) measures how a perturbation varies between repeated equilibrium cells. At \(g=10^{-4}\), nonzero-wavevector frequencies are resolved and dispersive while the \(q=0\) gap remains unresolved. This supports a phason-like collective branch. At strong coupling the gap is positive and this dilute translation band is nearly flat on the sampled scale. At \(g=0.0013335214\), even the sampled nonzero-\(q\) frequencies are unresolved; only resolution markers are drawn. A curve is not manufactured from those values.

Panel (c) shows why spectral and mode-character evidence must be combined. The single eigenvector overlap drops when the translation band becomes nearly degenerate; the total band overlap remains close to one. Thus a soft frequency, a high overlap, and structural ordering answer different physical questions and reinforce one another only when interpreted together.

**Suggested caption.** Collective-gap softening and mode character in the Stage04 FK campaign. (a) Resolved positive zero-wavevector frequencies are shown by nested colored markers for the four coprime approximants. Open downward triangles give \(\sqrt{\epsilon_\lambda}\) for unresolved gaps; no marker denotes an exact zero. (b) The lowest Bloch branch at \(N=643,j=5\), with \(\theta=qL\), is dispersive at weak coupling and positively gapped at strong coupling. Unresolved samples are shown only at their empirical resolution scale. Lines guide the eye. (c) The lowest-five-mode subspace retains translation character even where an individual eigenvector has a small overlap. These harmonic measurements probe local collective restoring forces; a driven trajectory is required to test depinning response directly.

## Static pictures and depinning are separate evidence

A frozen equilibrium snapshot cannot show a gap closing in time or demonstrate depinning. Gap softening is established by comparing spectra at different couplings. Depinning/sliding is established by a specified force-response or time-dependent experiment, including the applied force, duration, initial condition, damping if present, and numerical convergence. A finite-amplitude animation of a harmonic eigenvector would illustrate a displacement direction but would not by itself be such a test. These static figures intentionally keep those distinctions visible.

The precise thermodynamic pinning threshold is not certified by these finite approximants. No lifetime, finite-temperature behavior, critical-window exponent, or transition order is extracted here.

## Reproduction

From the supplemental source directory:

```bash
MPLCONFIGDIR=/tmp/fk-mpl-cache \
  /tmp/fk-hessian-tools/bin/python analysis/plot_registry.py \
  --project /mnt/c/Smectic-A-Soliton/Codes/FK_Chain \
  --out runs/interpretation_visuals/static

MPLCONFIGDIR=/tmp/fk-mpl-cache PYTHONDONTWRITEBYTECODE=1 \
  /tmp/fk-hessian-tools/bin/python -m unittest discover \
  -s tests -p test_registry_visuals.py -v
```

The generator reads only the existing Stage02/Stage04 data. Its output CSVs preserve the plotted coordinates and modes; output metadata identifies the original full-precision numerical files. The five dedicated tests check the physical twisted seam, substrate extrema and integer-origin invariance, positive and negative half-level crossings, crossings across the seam, and invariance of a subspace projection to a unitary basis rotation. Two data checks compare recomputed low-band overlaps with the archived values.
