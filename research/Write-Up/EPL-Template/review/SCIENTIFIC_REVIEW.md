# Independent scientific review of the EPL revision

Reviewed 11 November 2026 using the physics-evidence-review and physics-paper-review workflows. This review concerns the authorised presentation and supplement-consolidation task, not a new physical-model or simulation campaign.

**Disposition: suitable to proceed to HUMAN AUTHOR REVIEW.** One confirmed frequency/curvature wording error was reported and corrected during this review. No remaining scientific contradiction was identified in the checked numerical claims, equations, figures, or their qualifications. This assessment does not certify novelty, material realisability, publishability, or submission readiness.

## Scope and evidence order

The principal question was whether the shortened Letter and consolidated supplement preserve what the existing conservative, classical, zero-temperature, equal-mass FK calculations establish. Acceptance requires traceable numerical values and unchanged model assumptions, with exact identities, numerical agreement, empirical sensitivity, and unresolved physical questions kept distinct.

I first inspected the original production-record schemas and inventories, then read the current `working/main.tex` and `working/supplementary.tex`, and checked their claims against original arrays and source formulas. I also read the project continuation record, the original full-manuscript review and response, the original claim–evidence map, the report/supplement protocol, and the relevant production-analysis source excerpts. The prior review was supporting context, not the independent check.

Original evidence roots:

- `/mnt/c/Smectic-A-Soliton/Codes/FK_Chain/runs/stage04_phason_pinning/`: `results.json`, `equilibria.json`, `phases.json`, representative `spectra/` and `modes/` arrays.
- `/mnt/c/Smectic-A-Soliton/Codes/FK_Chain/runs/stage04_motion_pilot/`: `motion_results.json`, both reproduction assessments, and all 14 saved trajectory arrays.
- `/mnt/c/Smectic-A-Soliton/Write-Up/Phase1_Full_Manuscript_2026-10-27/`: original numerical fragments, claim map, review records, figure tables and vector figures.

No equilibrium, eigenpair production calculation, trajectory integration, physical experiment, or movie audit was rerun. Small independent formulas were evaluated on saved arrays without importing the production analysis routines. The main figure images were visually inspected for their scientific axes, displayed quantities, and qualifications. Final page count, typography, font embedding, bibliography rendering, and package build checks belong to the separate production verification.

## Confirmed issue and resolution

**R1 — resolved, minor scientific wording error.** The initially reviewed main-text paragraph following the band-overlap equation said that `Delta` measures locking curvature divided by inertia. In the displayed dispersion `Omega^2 = Delta^2 + c^2 q^2`, it is `Delta^2` that has that meaning. This follows directly from the supplement's effective Lagrangian, where `Delta^2 = kappa_a/mu_a`. I reported the issue to the main worker, who changed the prose to `Delta^2`. The corrected text was reread. No numerical value, formula, model, or archived evidence changed.

**Remaining confirmed errors: none identified within the checked scope.** The author-level questions below are not classified as demonstrated errors.

## Inventory, unsuccessful work, and numerical evidence

The actual state inventory, rather than the historical three-coupling `config.g_values` field, contains four coprime cells at seven couplings: 28 states. This matches main Numerical experiment and supplement S4. All four supplied `(N,j)` values and physical lengths `L=N+j` are consistent. The seven couplings in S4 reproduce the actual state list.

The newly consolidated attempt accounting is correct. Independent counts from `equilibria.json` give:

| Attempt property | Count |
| --- | ---: |
| Requested force tolerance 1e-12 | 268 |
| Requested force tolerance 2e-13 | 28 |
| Requested force tolerance 1e-13 | 28 |
| Total retained attempt records | 324 |
| `converged=true`, termination `converged` | 296 |
| `converged=false`, termination `iteration_limit` | 28 |

Each selected production state maps to exactly one retained attempt, and each selected attempt records convergence. The text correctly calls these best-found candidates and does not turn multistart trials into thermal samples or claim globally certified minima. Production-source inspection confirms the selection and refinement logic underlying that qualification.

The main material numerical statements agree with the original data:

| Claim and location | Source-grounded result |
| --- | --- |
| Weak zero-phase gaps, main Ordered patterns; S6 | All four cells at each of the first four couplings are unresolved under the stated empirical criterion. Signed negative values at some weak states remain in the source data. |
| Last three couplings, same locations | All four cells classify as resolved positive at each coupling. Near 0.00237137 the gaps range from 7.03306e-6 to 7.03780e-6; near 0.00316228 they are approximately 5.6332e-5. |
| Strong gap, S6 | Four gaps span 0.018002294705532246 to 0.01800229470690423. |
| Weak physical dispersion, main Fig. 2; S6 | Saved fitted speeds are 0.28262024165, 0.28274304555, 0.28291949246, and 0.28293838699. The free fitted intercepts are explicitly distinct from direct zero-phase curvature. |
| Particle carrier, main Fig. 1; S7 | Independent direct sums at N=643 give 0.2594383925689055 and 0.905079600178811 for the normalised carrier intensity. |
| Core ordering, S7 | Independent N=643 centre sums give 0.9999999999950049 and 0.9998119784034466 for the normalised fundamental centre peak. |
| Motion, main Fig. 3; S9 | Saved arrays give weak mean final travel 12.000119308174998 b; strong maximum individual excursion 0.17724296964985342 b; intermediate mean final travel 12.096725633247377 b. |
| Harmonic limit, main Motion; S10 | Independent least squares on the three saved smallest-kick frequencies gives intercept 0.018003381967101984 and relative difference 0.00603956626796 percent from the saved finite-cell Hessian frequency. |

Independent checks on the weak and strong saved states at N=643 and N=2701 applied the original cyclic Hessian stencil to saved eigenvectors. Maximum residual norms ranged from 6.45e-15 to 1.28e-14. Winding-aware centred differences reproduced whole-low-band proxy weights to at most 1.11e-15 absolute difference. At N=643, the independently calculated band-separation ratios are 228.6504421 and 1218.1936827. The Letter and S6 correctly identify these as representative zero-phase ratios rather than claims about every state and phase.

Direct particle sums at five diagnostic reciprocal indices for those four representative states reproduce saved structure factors to at most 1.28e-10 absolute difference in the N-normalised intensity. The strongest final FFT-amplitude error in the 28-state source inventory is 8.589929095322122e-5, consistent with S7.

All 14 saved trajectory files contain the stated 801 frames from reduced time 0 to 4000. Fresh half-integer root extraction at frames 0, 100 and 800 for every trajectory reproduces stored core labels to at most 2.85e-14. Direct array checks give maximum nonzero-kick relative excitation-energy drift 8.089411641976795e-7, maximum primary/half-step core difference 6.137137802397774e-7 b, and maximum zero-kick core drift 2.8762769943568856e-11 b. These checks support the rounded bounds in the Letter and S9. They are saved-array checks, not new integration convergence experiments.

The reproduction qualification in S10 is accurate: the strict comparison records 292/300 passing checks, while the subsequent documented numerical-agreement assessment records 300/300. Of 154 arrays, 146 are bit-identical and eight auxiliary arrays differ by at most 8.881784197001252e-15. The manuscript does not equate those two comparison rules. The corrected projection metadata and the finite-kick preparations are not represented as new physical evidence.

## Figure and archive traceability

All 16 source-bearing figure-manifest entries (13 tables and three unchanged supplemental vector figures) match their recorded source SHA-256 values and are byte-identical to the local copies. The 28 gap plotting rows, 20 weak-dispersion rows, four amplitude-frequency rows, and all 1602 individual-core plotting rows were additionally compared to original production metadata or trajectory arrays; the selected numerical fields agree exactly as stored.

The main figure images use physical wavevectors for particle/centre intensities and a label coordinate for bond density. The weak unresolved gaps are visibly represented by resolution markers and explained as such. The moving-core image and tracks are consistent with the stated nonlinear trajectories. The different weak/strong displacement scales are explicitly acknowledged. Presentation does not imply a measured linewidth, thermal susceptibility, or exact zero gap.

The 588 constrained-mean points are present in `phases.json`. The claim of 36 local-curvature endpoints and the movie-audit count are retained archival claims; I did not independently rederive those full subsidiary inventories or rerun the movie audit. Neither supplies the central pinning conclusion, and the supplement labels the movie audit as historical. The separate final package audit should preserve their original records.

## Equations, units, and interpretation

The following pass independent analytical checks:

- Multiplying the smectic density modulation by the coherent potential and retaining the difference-frequency term gives the stated sign, phase, and factor 1/2. The slow-term approximation requires near resonance and spatial averaging of the rapidly oscillating sum term; it is a motivation, not a derivation of every discrete parameter.
- Scaling lengths by b, energies by K b^2, and time by sqrt(m/K) gives the dimensionless FK energy and equal-mass equation of motion. The exact fixed-winding identity follows by telescoping. It does not determine the equilibrium winding in a mismatch-varying ensemble.
- Differentiating the energy gives the stated force, Hessian, cyclic corner phases and quadratic form. Physical cell length is L=N+j, so q=theta/L without an extra 2 pi. The free and fully registered commensurate spectra have the quoted normalisations.
- The continuum sine-Gordon kink, width and energy are mutually consistent. Its continuous spatial-translation zero mode does not imply a discrete exact zero eigenvalue.
- The overlap is t-dagger times the orthogonal band projector times t. This is invariant under unitary rotations within the selected band. The tangent remains an explicitly approximate label-profile translation proxy. High overlap and representative band separation support, rather than assume solely from low frequency, the collective interpretation.
- The empirical eigenvalue sensitivity formula matches production analysis. Its refinement term is an observed change, and neither it nor the residual contribution certifies a rigorous unknown-ground-state error bound. The document preserves this limitation.
- Physical and label-space structure factors, normalisations, half-level centre positions and the Bloch density-visibility selection rule are consistent. The visibility contains no thermal occupation or linewidth.
- Static compliance has the stated per-marker curvature normalisation. The coprime mean-phase period follows from cyclic relabelling plus integer shifts. A lower observed constrained branch is not a certified migration path.
- The implicit root-speed derivative, velocity-Verlet scheme and exact nonlinear energy differences have the correct signs and factors. Fixed winding cancels the mismatch contribution. Equal initial mean core speed does not imply equal energy.

Most importantly, finite-kick motion in the intermediate positive-gap state is explicitly separated from zero-force depinning. Its harmonic period, about 8.9e5 in reduced time, is much longer than the 4000 trajectory window. Strong bounded motion is described as the observed local response, and its amplitude-to-zero consistency check is correctly limited to one finite cell.

## Literature roles and author-level questions

This was a targeted source-role check, not a second complete bibliography-metadata audit. The checked roles are appropriate:

- Olmsted–Terentjev explicitly treats random crosslinks as local freezing of smectic order relative to the network; it supports local registration, not a derivation of uniform coherent confinement. [Original paper and abstract](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.53.2444).
- Adams–Warner derives a smectic-elastomer model including crosslink points in a corrugated potential. It supports the motivation for constraints while remaining a different physical model. [Original paper](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.71.021708).
- The experimental Stannarius paper supports reversibly changing molecular layer dimensions through strain. [Original full text](https://pubs.rsc.org/en/content/articlehtml/2006/cp/b600839a).
- Beyer–Zentel supports light-responsive smectic polymers/elastomers, including reversible photoinduced shifts of transition temperatures. It does not establish tuning this chain's g. [Original paper](https://onlinelibrary.wiley.com/doi/10.1002/marc.200500093).
- Cépas–Quémerais explicitly discusses established Aubry/phason-gap physics using a modified substrate potential. The current draft cites it as context, without importing its modified-potential results into the cosine model. [Original preprint, Introduction and model](https://arxiv.org/html/2405.01878v2).
- The Bharti–Deb original-article excerpt describes a 2D Gay–Berne system with sinusoidal confinement, varying substrate periodicity at fixed strength. The broad “related, distinct precedent” language is compatible with that distinction. Direct RSC retrieval was unavailable in this pass; the original article excerpt was accessible through its indexed PDF. [Original article identifier](https://doi.org/10.1039/D1CP04366H).

**A1 — unresolved material realisation, author decision.** The SmA density-locking expression does not by itself derive the discrete layer-marker chain, its patch inertia, or a coherent constraint at the near-layering scale. Random aerogel and macroscopic patterned anchoring cannot simply be equated with that potential. The main Model and Motion sections and S1–S3 state these assumptions and limitations. Authors should judge whether this physical dictionary is the intended interpretation and whether it is sufficiently useful for the proposed journal positioning. No contradictory claim of an implemented material was found.

**A2 — unresolved contribution/novelty, author decision.** The numerical model and pinning mechanism remain classic FK/Aubry physics. The defensible contribution presented here is the joint structural, band-character, sensitivity-controlled spectral, and nonlinear examination of a SmA-motivated reference model. Whether that combination supplies enough new physical insight for EPL is an editorial and researcher judgement. The current title, abstract and conclusion do not claim a new universality class, a newly discovered Aubry mechanism, or demonstrated device performance. Do not resolve this question by strengthening claims beyond the evidence.

**A3 — prospective applications, adequately qualified.** Mechanical or optical adjustment may affect several physical parameters, order amplitude and damping simultaneously. The draft correctly does not claim those controls are a calibrated scan of g. Measured liquid-crystal response would require director/transverse/flow/dissipation modelling and appropriate scattering form factors. The proposed materials implications are hypotheses for future investigation, not results of the saved campaign.

No new experiment or production calculation is required to complete the authorised presentation work. The smallest useful next step is human author review of A1–A3, the final title and scientific contribution, alongside the already identified declarations and public-deposit details. Finite-size scaling, lifetimes and finite temperature remain outside this revision.

## Reviewed snapshot fingerprints

At the final scientific check, after the R1 wording correction:

| File | SHA-256 |
| --- | --- |
| `working/main.tex` | `f66216f47535726b65f13e8caddfb25d55cd5bba5313bf19064093b9747f5b65` |
| `working/supplementary.tex` | `1c3675677bd26b595e250a82dd3aa39f77f5442abb23aa874bec0c414e8763ed` |
| original static `results.json` | `4d2b120a52ad86a8d3a73ac559f100ba4e5234b95a4d99370d0937c055522621` |
| original `equilibria.json` | `12f494374c3beebac132f12ca0d86c577119f909c6f5d203a19ac5d7ce1a6753` |
| original `motion_results.json` | `fea9b741b5ab3ed0e46526cddf436f157f3aa3338f2189b12f101ba1cb4e21c1` |

Layout or citation-warning cleanup may subsequently change manuscript hashes; scientific changes require checking the affected claims. This review changed only this review report, and did not edit manuscript or archive files.
