#!/usr/bin/env python3
"""Build a matching Markdown/LaTeX Stage 3 research plan; performs no simulations."""
from pathlib import Path
import hashlib
import json
import re
import subprocess

OUT = Path(__file__).resolve().parent
PROJECT = next((parent for parent in OUT.parents if (parent/'include'/'fk.h').is_file()),
               Path('/mnt/c/Smectic-A-Soliton/Codes/FK_Chain'))

DOCUMENT = r'''# Stage 03: equilibrium transition and spatial scales

Date: 20 October 2026. Status: implementation plan, following the pre-Stage-3 scientific discussion. This document contains proposed procedures, not new numerical results.

## 1. Scientific objective and scope

Determine how the equilibrium winding density enters as spring mismatch increases, locate the commensurate onset, establish its size dependence within demonstrated numerical resolution, and explain the associated spatial structures. Temporal correlations are deferred. Full physical-density structure-factor maps remain Stage 04, harmonic phason identification remains Stage 05, and dynamical spectroscopy remains a subsequent stage.

For the present nearest-neighbor harmonic FK model with a smooth periodic substrate, strict convexity of the thermodynamic minimum average energy as a function of rotation number constrains the equilibrium winding response to be continuous. This is a theoretical constraint, not a Stage 02 numerical discovery [1]. Stage 03 will test numerical consistency with this result and characterize the onset law. A persistent apparent density jump is a reason to investigate minimization, precision, coverage, or the model/ensemble assumptions. The inverse-logarithmic classical dilute-soliton benchmark is a more specific approximation; it need not describe every density or substrate strength [2].

The intended scientific output is a numerically supported statement for this classical zero-temperature chain. Relating it to the original smectic material requires a separate model comparison. A continuous onset does not, by itself, establish a gapless incommensurate phason.

## 2. Ensemble, variables, and exact identities

Keep particle number \(N\) and substrate strength \(g\) fixed when comparing sectors. The mismatch is \(\delta=a_0/b-1\). Each winding \(j\) has \(M=N+j>0\) substrate periods and physical cell length \(L=Mb\). Thus cell length is allowed to change between sectors; the calculation is not a fixed-length ring driven dynamically through a nucleation event.

Use the established displacement and twisted boundary convention, \(u_n=x_n/b-n\) and \(u_{n+N}=u_n+j\). Preserve the existing C Fields/Lattice1d storage convention and the full-coordinate L-BFGS minimizer.

For a sector minimum at zero mismatch, write

\[
C_{N,j}(g)=\min_{\{u\}:j}\mathcal U(u;0,g),\qquad
E_{N,j}(\delta)=C_{N,j}-\delta j+\frac{N\delta^2}{2}.
\]

The reweighting identity holds for every configuration in the sector, not only an exact minimum. Forces and the fixed-sector Hessian are independent of mismatch. Consequently, repeated relaxation at every mismatch is unnecessary; compute reliable sector energies once, then perform exact branch comparisons.

\[
B_j(\delta)=C_{N,j}-\delta j,\qquad
e_N(\delta)=\frac{\delta^2}{2}+\frac{1}{N}\min_j B_j(\delta).
\]

Record \(s=j/N\), mean spacing ratio \(w=1+s\), filling \(\nu_{\rm fill}=1/(1+s)\), and physical net-defect density \(\rho_s=|j|/[b(N+j)]\). Away from sector crossings, the exact energy slope is \(e_N'=\delta-s_N\). Energy is in units of \(Kb^2\); coordinates are in units of \(b\).

## 3. Step A: audit and import the existing equilibrium library

Begin from runs/stage02_review/tables/best_found.csv and its linked original coordinate files. The review has 206 sectors, including only two N=1024 weak-pinning extension sectors; it is not a complete N=1024 transition scan. The main coverage is N=128, 256, 512, g=0.0001, 0.001, 0.01, with nonnegative j through N/16 and selected negative-winding audits.

Verify source and coordinate hashes, sector identities, boundary conventions, positive bond lengths, convergence records, and stability labels. Independently recompute spring energy, cancellation-resistant substrate energy, forces, and winding from saved coordinates. Import alternative starts and refinement descendants as well as the originally selected candidate.

The current best-found table can retain a force-tolerance-1e-10 parent even where tighter descendants exist. Therefore Stage 03 will make a new documented candidate selection from independently evaluated coordinates. It will not assume that the old selected row is the most suitable precision reference. Existing 1e-10 eligibility and energy-clustering thresholds are not measured energy uncertainties.

Numerical validation: reproduce selected energy/force diagnostics; check free-chain energy, commensurate zero energy, signed-winding symmetry, and exact mismatch reweighting. Visual validation: an input-coverage map and energy/force/refinement panels showing which branches are adequate for competition and which require work.

## 4. Step B: construct exact finite-chain branch competition

For each N,g, sort the accepted points (j,C). Construct their lower convex hull with a monotone-stack algorithm. Supporting slopes give crossings between competing sectors:

\[
\delta_{jk}=\frac{C_{N,k}-C_{N,j}}{k-j},\qquad k\ne j.
\]

Save each selected sector interval, the two parent sector IDs, crossing mismatch, and all unresolved alternatives. The result is a finite-chain staircase in equilibrium winding. A fine mismatch grid is useful for drawing but does not determine crossing accuracy. Compare B directly to avoid cancellation from the common N delta-squared term.

Do not alter raw energies to enforce convexity or conceal a skipped sector. Distinguish the mathematical hull of the supplied numbers from the physical selection allowed by their numerical resolution. Near-collinear points below resolution remain ambiguous competitors; they trigger refinement or an explicit unresolved interval.

Numerical validation: compare hull selection with independent exhaustive minimization over all imported branches at interval interiors, crossings, and reproducibly selected mismatch values. Check nondecreasing selected j, continuity of energy at crossings, and the exact slope relation. The independent free-chain control has \(C_{N,j}=j^2/(2N)\), crossings \((2j+1)/(2N)\), and selected j equal to a nearest integer to \(N\delta\) within the admissible sector range. Its known staircase detects crossing, normalization, and tie-handling errors.

Visual validation: constrained energy per particle against s with supporting lines; selected branch energies near onset; and the winding staircase together with the exact energy slope.

## 5. Step C: resolve energy precision and missing sectors

Refine branches that affect the envelope and plausible nearby competitors using the existing C minimizer, additional initial-state families, and attainable force targets 1e-10, 1e-11, and 1e-12. Preserve clustered, uneven, uniform, random, and continuation starts. A target tolerance is not an achieved error bound. Retain unsuccessful attempts and negative-curvature escape records.

Accumulate energies using cancellation-resistant expressions and independently verified extended accumulation. Record the actual arithmetic precision. Extended accumulation does not turn double-precision coordinates and transcendental functions into arbitrary-precision minimization. If a scientific conclusion depends on smaller differences, introduce and independently validate higher-precision calculations, or report the affected interval as unresolved.

Construct a per-branch empirical resolution budget from refinement changes, independent evaluations, coordinate sensitivity, and solver behavior. Keep search completeness separate from arithmetic/relaxation resolution. If branch energy resolutions are \(\epsilon_j\) and \(\epsilon_k\), then \((\epsilon_j+\epsilon_k)/|k-j|\) estimates crossing resolution. These are qualified numerical estimates, not rigorous certificates excluding unseen minima. Overlapping resolution intervals permit multiple sector selections.

Sector coverage also needs an explicit check. The exact model bound is

\[
C_{N,j}\geq\frac{j^2}{2N},\qquad
B_j(\delta)\geq\frac{j^2}{2N}-\delta j.
\]

Since j=0 has B=0, positive sectors \(j>2N\delta_{\max}\) cannot win anywhere in \(0\leq\delta\leq\delta_{\max}\). Negative j cannot beat j=0 for positive mismatch. Use the quadratic bound, or stronger documented bounds, to exclude remote sectors; calculate remaining potentially competitive missing sectors. Having an unselected outermost sampled branch is not, by itself, a completeness proof.

Define the studied mismatch window after reconnaissance, then freeze and record it before production fitting. A restricted-library envelope can be shown provisionally but cannot receive an unrestricted equilibrium claim. Expand or narrow the window until coverage is adequate, and state any remaining limitation explicitly.

Numerical validation: repeat selection after refinement, added starts, changed coverage, and alternative qualified precision budgets. Visual validation: show crossing-resolution bands, competing energy differences, and an explicit map of calculated, excluded, and unresolved sectors.

## 6. Step D: extend system sizes adaptively

Use all existing N=128, 256, 512 data first. Prioritize g=0.0001 for a complete near-onset N=1024 comparison; add N=2048 when the current sequence does not resolve size trends. Use g=0.001 as an intermediate-discreteness comparison and g=0.01 as a stronger-pinning control. The final N,g,j list is determined by the coverage and precision audit, not an unconditional giant scan. N=4096 or beyond is conditional on unresolved finite-size effects and a validated scalable solver.

At large N, avoid a full dense Hessian diagonalization for every start. Use the existing O(N) cyclic Hessian action with a lowest-algebraic-eigenpair method if needed. Validate its signed eigenvalues, residuals, and negative-mode detection against dense eigenanalysis on overlapping smaller systems and exact free/commensurate controls. This is a stability screen, not the full phason-dispersion experiment. Do not call a soft-unresolved direction a demonstrated zero mode.

Keep three comparisons separate:

- Fixed j with increasing N: isolate a defect and test periodic-image corrections.
- Fixed nonzero s=j/N with increasing N,j: test bulk energy and structure at that density; separately record exact repetition of a smaller rational cell.
- Fixed mismatch delta with increasing N and independent sector selection: measure the actual equilibrium response and its finite-size changes.

Record both N and physical L=b(N+j). Near onset L is approximately Nb, but it varies with the selected sector. Increasing N at fixed j alone approaches zero density and does not establish the bulk incommensurate limit.

## 7. Step E: measure onset, transition continuity, and the equation of state

The first-entry field within a complete accepted sector set is

\[
\delta_{c,N}=\min_{j>0}\frac{C_{N,j}-C_{N,0}}{j}.
\]

Compare this with the isolated-soliton insertion energy as N increases. Estimate delta_c from converged discrete data; use the continuum value 4 sqrt(g)/pi as an external weak-pinning benchmark, not a fixed answer imposed on the fit.

The principal order observables are equilibrium \(s_N(\delta)\), the first-entry density jump, jumps within a documented near-onset window, and the corresponding jump of the energy slope. A transition j to k gives \(\Delta s=(k-j)/N\) and \(\Delta e_N'=-\Delta s\). Plot these against N or 1/N with the actual selection-resolution intervals. Ordinary steps of 1/N are winding quantization and do not determine a critical exponent. Rational locking plateaux, when resolved, should remain visible.

Both continuous and first-order transitions have continuous equilibrium energy; energy discontinuity is not the test. A first-order density jump would require a nonzero limiting slope discontinuity. For this model, such a numerical result would conflict with the stated thermodynamic convexity constraint and require a diagnosis, rather than an immediate claim of first-order physics.

To characterize a resolved classical dilute regime, test

\[
c(s)\simeq E_s s+A s\exp[-1/(\xi_{\rm tail}s)],\qquad c=C/N,
\]

against competing descriptions on the same data window. This exponential-interaction benchmark predicts inverse-logarithmic density onset with logarithmic corrections [2]. Use independently converged isolated energy and tail width where possible to avoid an unconstrained many-parameter fit. Compare finite-chain crossings with model finite differences; a continuum derivative is not the exact first sector crossing.

Vary the fitted density/mismatch window, delta_c within its resolution interval, and included system sizes. Exclude interaction energies below their resolution and points whose distance from threshold is unresolved. Compare fit residuals and stability, not only a visually straight transformed plot. If no asymptotic window is resolved, report that limitation rather than assign an exponent. Do not impose a conventional power-law finite-size collapse without an independently justified critical observable and regime.

Visual validation: size-overlaid onset curves and energy slopes; threshold and jump convergence; energy per defect and interaction excess; and fit comparisons with residual/convergence panels. The measured threshold may converge before the onset asymptotics become numerically accessible.

## 8. Step F: explain the spatial scales of the selected states

Reuse the existing diagnostics for cyclic half-integer crossings of unwrapped displacement. Save signed and absolute counts, crossing ambiguities, physical and index positions, and every cyclic nearest-defect gap. Check net winding and inspect substrate phase, bond strain, and local energy together; a half-integer crossing alone does not always identify a separate physical soliton.

For configurations with exactly |j| like-sign solitons, mean physical spacing is L/|j| by construction. Its growth follows equilibrium density selection; agreement with this identity is not an independent critical-correlation measurement. The distribution of gaps, its coefficient of variation, and inspected profiles provide additional evidence about equal spacing, clustering, and extra kink-antikink pairs. A single soliton in a ring automatically has spacing L.

Measure isolated-core and tail widths only where solitons and periodic images are sufficiently separated. Vary the fitting interval, exclude the nonlinear core for exponential tail fits, and stop before the numerical floor. The exact commensurate discrete tail reference in particle-index units is

\[
\xi_{\rm tail}=[\operatorname{arcosh}(1+2\pi^2g)]^{-1}.
\]

It tends to 1/(2 pi sqrt(g)) in the continuum regime. A finite core/tail width and diverging separation are compatible. If a commensurate static local-force response is included as a control, solve H eta=f without forming an inverse, verify the residual, and compare with the same finite decay length and periodic images. Do not assume that the incommensurate phase has an invertible Hessian when its soft directions are unresolved.

A compact optional structural illustration uses periodic bond strain d_n=u_(n+1)-u_n, including the boundary twist:

\[
C_d(r)=\frac{1}{N}\sum_n(d_n-s)(d_{n+r}-s).
\]

Check direct cyclic sums against the correctly normalized inverse FFT of the power spectrum. This is the spatial autocorrelation of a deterministic equilibrium profile. A periodic soliton array can give nondecaying oscillations; do not force an exponential decay length or relabel its repeat distance as a thermal connected-correlation length. Full physical-density S(k) must later use actual x_n, not a displacement FFT interpreted as uniformly sampled density.

Visual validation: selected configurations below and above onset, marked defect centers, full cyclic gap distributions, and overlays showing finite core width versus increasing spacing. If shown, autocorrelation and its Fourier counterpart receive their exact field, normalization, and averaging definition.

## 9. Validation and evidence gates

- Gate 1: imported records pass provenance, model, and independently recomputed diagnostics; inadequate states are flagged.
- Gate 2: hull selection agrees with independent branch minimization and the exact free-chain control; ties and energy continuity are handled explicitly.
- Gate 3: the declared mismatch interval has documented sector coverage and selection resolution. Otherwise results retain a restricted-library label.
- Gate 4: the continuity statement survives tighter relaxation, more starts, admissible ambiguity choices, and increasing sizes. Approximate onset fits use only a resolved window.
- Gate 5: spatial length claims identify the field and measurement. Winding-imposed spacing and deterministic positional order are not presented as measured critical fluctuation lengths.

Each principal scientific figure has an adjacent numerical or convergence check. Optimizer iteration is not physical time. A sequence of independently selected equilibria can be animated for explanation, but must be labeled an equilibrium sequence rather than a physical movie of soliton nucleation. No temporal-correlation calculation is part of this plan.

## 10. Data, documentation, and preservation

Create a new runs/stage03_transition campaign in the working FK_Chain tree. Preserve Stage 01, Stage 02, and the Oct17 review snapshot. Link imported states by source path and hash; keep their exact source snapshots and a portable dependency manifest. New runs and analyses use unique identities and refuse silent overwrites. Resumption must verify source, configuration, executable, and input hashes.

Proposed layout:

```text
runs/stage03_transition/
  config_resolved.json, provenance.json, source/
  imported_library/           input manifest and independent diagnostics
  equilibrium_extensions/     all new attempts, alternatives, and histories
  tables/                    energies, crossings, selections, spatial measures
  validation/                checks and convergence records
  figures/                   PNG, vector PDF, SVG
  report/                    report PDF, methods, figure guide, offline index
```

Principal tables: sector_energies.csv, candidate_resolution.csv, coverage_audit.csv, hull_crossings.csv, selected_intervals.csv, threshold_size.csv, jump_size.csv, fit_windows.csv, fit_residuals.csv, defect_positions.csv, cyclic_spacings.csv, and spatial_summary.csv. Each row retains sector/attempt identifiers and source-coordinate hashes; fitted results also retain the exact input rows and analysis version.

Retain source/configuration snapshots, seeds, alternative minima, failed attempts, signed stability diagnostics, actual solver termination, and independent audit records. Exact reweighting permits compact interval tables instead of enormous mismatch-by-particle arrays. Repeated optimizer starts are robustness checks, not thermal samples; do not assign statistical standard errors from their energy spread.

Deliver a detailed STAGE03_REPORT.pdf, a reproducible methods document, and a figure-by-figure guide explaining physics, algorithm, axes, data files, validation, and limitations. Supply an offline gallery and selected presentation-ready figures. Curate a new review package after results are audited rather than alter the frozen Oct17 collection.

## 11. Execution order and first reviewable milestone

Begin with the imported-library audit, precision-aware envelope implementation, and exact analytic controls. Produce a preliminary coverage/precision dashboard and provisional onset curves from existing data. This establishes which new equilibria are actually necessary.

Next, calculate targeted missing/refined branches and justified larger sizes; repeat the envelope and uncertainty analysis. Only then fit onset asymptotics, interpret spatial scales, and prepare the final scientific report. Main conclusions must be supported by measured results rather than by the expectations recorded in this plan.

## 12. Sources and provenance of this plan

[1] C. Carminati, S. Marmi, D. Sauzin, A. Sorrentino, On the regularity of Mather's beta-function for standard-like twist maps, Advances in Mathematics 377, 107460 (2021). The strict-convexity and conjugacy statements are in the Aubry-Mather synopsis. Applying them to this model uses the harmonic-neighbor FK generating function, up to additive/linear terms. https://doi.org/10.1016/j.aim.2020.107460

[2] M. Gulacsi and K. S. Bedell, Theory of metal insulator transition in strongly correlated electron systems, Los Alamos report (1994), discussion of classical exponential soliton repulsion and inverse-logarithmic onset, PDF page 4. This benchmark is kept distinct from the quantum/thermal square-root law discussed alongside it. https://www.osti.gov/servlets/purl/10157032

Local inputs reviewed: docs/THEORY.md, docs/RESEARCH_PROTOCOL.md, docs/STAGE02_METHODS.md, configs/stage02_equilibrium.json, analysis/stage02_physics.py, analysis/run_stage02.py, the combined best-found table, and the Oct17 snapshot status. This plan supersedes the older generic transition-order wording for Stage 03 without rewriting archived reports.
'''

def latex_text(text):
    pattern = r'(\\\(.*?\\\)|`[^`]+`|https?://[^\s]+|\*\*[^*]+\*\*|(?:docs|configs|analysis|runs)/[A-Za-z0-9_./-]+|[A-Za-z0-9_]+\.(?:csv|json))'
    parts = re.split(pattern, text)
    def escape(value):
        mapping = {'\\':r'\textbackslash{}','&':r'\&','%':r'\%','$':r'\$',
                   '#':r'\#','_':r'\_','{':r'\{','}':r'\}',
                   '~':r'\textasciitilde{}','^':r'\textasciicircum{}'}
        return ''.join(mapping.get(c, c) for c in value)
    answer = []
    for part in parts:
        if part.startswith(r'\('): answer.append(part)
        elif part.startswith('`'): answer.append(r'\texttt{'+escape(part[1:-1])+'}')
        elif part.startswith('http'): answer.append(r'\url{'+part+'}')
        elif part.startswith('**'): answer.append(r'\textbf{'+escape(part[2:-2])+'}')
        elif re.fullmatch(r'(?:docs|configs|analysis|runs)/[A-Za-z0-9_./-]+|[A-Za-z0-9_]+\.(?:csv|json)', part): answer.append(r'\path{'+part+'}')
        else: answer.append(escape(part))
    return ''.join(answer)

def make_tex(document):
    result = [r'''\documentclass[11pt,a4paper]{article}
\usepackage[margin=23mm]{geometry}
\usepackage{amsmath,amssymb}
\usepackage{url}
\setlength{\parindent}{0pt}
\setlength{\parskip}{6pt}
\setlength{\emergencystretch}{4em}
\begin{document}
''']
    bullet = False
    math = False
    verbatim = False
    for line in document.splitlines():
        if line.startswith('```'):
            result.append(r'\end{verbatim}' if verbatim else r'\begin{verbatim}')
            verbatim = not verbatim
            continue
        if verbatim:
            result.append(line)
            continue
        if line == r'\[':
            result.append(line); math = True; continue
        if math:
            result.append(line)
            if line == r'\]': math = False
            continue
        if line.startswith('- '):
            if not bullet:
                result.append(r'\begin{itemize}'); bullet = True
            result.append(r'\item '+latex_text(line[2:]))
            continue
        if bullet and line.strip():
            result.append(r'\end{itemize}'); bullet = False
        if line.startswith('# '):
            result.append(r'\begin{center}\LARGE\bfseries '+latex_text(line[2:])+r'\end{center}')
        elif line.startswith('## '):
            result.append(r'\section*{'+latex_text(line[3:])+'}')
        else: result.append(latex_text(line))
    if bullet: result.append(r'\end{itemize}')
    result.append(r'\end{document}')
    return '\n'.join(result)

OUT.mkdir(parents=True, exist_ok=True)
(OUT/'STAGE03_PLAN.md').write_text(DOCUMENT, encoding='utf-8')
(OUT/'STAGE03_PLAN.tex').write_text(make_tex(DOCUMENT), encoding='utf-8')
build = subprocess.run(['pdflatex','-interaction=nonstopmode','-halt-on-error',
                        'STAGE03_PLAN.tex'], cwd=OUT, capture_output=True, text=True)
(OUT/'STAGE03_PLAN_BUILD.log').write_text(build.stdout+build.stderr, encoding='utf-8')
if build.returncode:
    raise SystemExit('PDF build failed; see STAGE03_PLAN_BUILD.log')
files = ['docs/THEORY.md','docs/RESEARCH_PROTOCOL.md','docs/STAGE02_METHODS.md',
         'configs/stage02_equilibrium.json','analysis/stage02_physics.py',
         'analysis/run_stage02.py','runs/stage02_review/tables/best_found.csv']
manifest = {'document_type':'research execution plan, no new numerical results',
            'date':'2026-10-20','project':str(PROJECT),'inputs':{}}
for name in files:
    p = PROJECT/name
    manifest['inputs'][name] = hashlib.sha256(p.read_bytes()).hexdigest()
for name in ['STAGE03_PLAN.md','STAGE03_PLAN.tex','STAGE03_PLAN.pdf',
             'build_stage03_plan.py','STAGE03_PLAN_BUILD.log']:
    manifest.setdefault('outputs',{})[name] = hashlib.sha256((OUT/name).read_bytes()).hexdigest()
(OUT/'STAGE03_PLAN_PROVENANCE.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'output':str(OUT),'word_count':len(DOCUMENT.split()),'input_files':len(files)}))
