# Stage 02: physics, numerical and algorithmic figure guide

This report reads the saved Stage 02 tables and actual C-generated configurations. It does not modify or rerun equilibrium searches. Every figure is available as PNG, vector PDF and SVG. Blank comparisons and unresolved curvature retain explicit qualifications.

Inventory: 3867 attempts; 3805 force-converged attempt records; 206 best-found sector rows; 471/471 recorded checks passed. Best-found stability classifications: {'soft_unresolved': 132, 'positive_curvature': 74}.

Model and units: x[n]/b=n+u[n], g=V0/(K*b^2), M=N+j, u[n+N]=u[n]+j. Energies are in K*b^2, forces in K*b, and squared frequencies in K/m. All branch-library energies are at delta=0 unless explicitly identified. At fixed winding, U(delta)=U(0)-delta*j+N*delta^2/2 exactly. Equal masses are used.

Scope: the archived values are best found in a finite deterministic search, not mathematically certified global minima. Fixed-j and fixed-density size studies answer different questions. These figures prepare equilibrium branches and stable configurations; they do not establish the order of the commensurate-incommensurate transition or measure an incommensurate phason.

## 01_controls_and_initial_states.png — Exact controls and freely relaxed initial states

![Exact controls and freely relaxed initial states](figures/01_controls_and_initial_states.png)

Recorded result: 471 of 471 saved checks pass. The upper-left panel shows up to twenty largest absolute metric/positive-limit ratios. A zero is displayed at 1e-18 on the logarithmic axis. The passed field in checks.csv remains the authoritative result; a generic ratio does not replace each check's mathematical acceptance rule.

Physics: with substrate strength g=0, a uniformly strained chain has sector minimum C=j^2/(2N). For any g>=0, positivity of substrate energy and the quadratic bond inequality give C>=j^2/(2N). Integer displacements preserve substrate registry. At fixed winding, changing mismatch changes energy by -delta*j+N*delta^2/2 and leaves forces and the Hessian unchanged. The checks exercise these relations where listed in the saved check table.

Numerics and algorithm: the lower panels read the actual initial.csv files for several seed families in one common positive-winding sector. For visual comparison only, u[0] is subtracted from the displacement curves; the solver did not impose that origin or constrain the center of mass. The appended endpoint encodes u[N]=u[0]+j and is not another particle. The physical bond includes the reference spacing: 1+u[n+1]-u[n]. Unequal, clustered, and nearly uniform seeds test different basins while retaining the same net winding. Every coordinate is free during optimization.

Interpretation limits: seed diversity is evidence of search coverage, not a proof of a global minimum. Failed checks remain visible and must be resolved or explicitly qualified before a physical claim is made.

Source files: tables/checks.csv; attempts/*/initial.csv

## 02_candidate_competition.png — Competing starts and distinct stationary configurations

![Competing starts and distinct stationary configurations](figures/02_candidate_competition.png)

Recorded result: 3867 attempts across 212 sectors; 2098 entries in the distinct-configuration table. The left panel includes only zero-mismatch, force-converged attempts with finite energy. Nonzero-mismatch controls are excluded because their total energies contain a different exact branch offset. Every point is compared with the lowest force-converged energy in its own (N,j,g) sector, including unresolved and unstable stationary states. Thus its zero is a comparison reference, not a certificate of stability or global optimality.

Physics: different seed families can relax to the same minimum, different local minima, or a symmetry-trapped saddle. Energy barriers may preserve metastable arrangements. A family that reaches higher energy in one sector has not failed as a numerical procedure; it has found a competing stationary state that may illuminate the landscape.

Numerics and algorithm: small deterministic horizontal offsets distinguish overlapping attempts. The signed logarithmic energy axis retains exact zeros and resolves tiny positive excesses; its linear interval is 1e-13 in reduced energy. The right panel reads the campaign's structural clustering counts; equal energies alone do not imply identical configurations. Exact integer substrate translations and twisted cyclic relabeling can identify physically equivalent states, whereas arbitrary continuous phase alignment can erase a real pinning distinction and is not justified.

Interpretation limits: this figure mixes sectors only after subtracting each sector's own energy reference. It therefore cannot rank winding sectors, determine transition order, or provide a statistical confidence interval for the true ground-state energy.

Source files: tables/attempts.csv; tables/best_found.csv; tables/distinct_minima.csv

## 03_relaxation_histories.png — Relaxation histories: stationarity is a separate test from stability

![Relaxation histories: stationarity is a separate test from stability](figures/03_relaxation_histories.png)

Recorded result: 6 representative saved histories are shown. The dashed 1e-10 force level is the initial survey target; individual refined attempts may request smaller targets, and their true stopping settings are recorded with the attempt. Values equal to zero receive a 1e-18 plotting floor on the logarithmic force axis.

Physics: these are paths through configuration space chosen by an optimizer. Their horizontal axis is iteration count, not physical time, so the curves do not describe damping, relaxation rates, heat release, or a dynamical mode. A small force establishes a stationary point and must be followed by a Hessian stability assessment.

Numerics and algorithm: the common analytic-gradient L-BFGS solver uses twelve displacement/gradient history pairs to approximate inverse-curvature action. Backtracking accepts an energy-decreasing Armijo step; near rounding limits a documented gradient-reduction fallback can be used. The maximum component of the force need not fall monotonically even while the objective decreases. Energy curves are shifted by each attempt's own final value solely for plotting. Their symlog linear interval is 1e-13; very small changes can be dominated by numerical precision.

Interpretation limits: a smooth convergence curve does not prove the global minimum. Resolved negative curvature can survive a perfectly small force, particularly for a seed trapped by an exact symmetry. Failed and unconverged attempts are retained in the source table even when not among the representative curves.

Source files: attempts/*/relaxation.csv; tables/attempts.csv

## 04_stability_and_saddle_escape.png — Stationary points, signed curvature, and saddle escape

![Stationary points, signed curvature, and saddle escape](figures/04_stability_and_saddle_escape.png)

Recorded result: smallest-curvature values span -0.394784 to 0.394784; 329 saved attempts have lambda_min below -1e-9, and 300 attempt records are marked as escape descendants. The left panel plots every finite saved curvature against its force residual. Classification text comes from the actual campaign table; the 1e-9 symlog interval is a visual reference, not a replacement for residual-aware classification.

Physics: for equal reduced masses, a Hessian eigenvalue is a squared small-oscillation frequency. Positive values give restoring curvature, negative values produce exponential linear instability, and an unresolved value near zero cannot distinguish a very soft gap from a zero mode. Small force and positive curvature are different conditions. An eigenvector describes the spatial displacement pattern associated with the curvature.

Numerics and algorithm: if a resolved saddle and its saved eigenvector are available, the middle panel shows the eigenvector with Euclidean norm one. The right panel independently evaluates the FK energy on the straight path u+a*e using the saved coordinates, winding and g; it compares that energy with one-half*lambda*a^2. This is a local direction test, not a minimized barrier path. Escape attempts perturb both signs of an unstable eigenvector and then free all coordinates again; their final configurations and parent IDs remain in the archive.

Interpretation limits: eigen-equation residuals, eigensolver repeatability and equilibrium precision must accompany near-zero eigenvalues. This plot does not identify a phason merely from a small eigenvalue. A complete pinning barrier would require a separate path calculation, and local positive curvature does not certify a global minimum.

Source files: tables/attempts.csv; attempts/*/lowest_modes.npz; attempts/*/stability.json; attempts/*/final.csv

## 05_equilibrium_atlas.png — Equilibrium atlas: displacement, physical bonds, registry, and energy

![Equilibrium atlas: displacement, physical bonds, registry, and energy](figures/05_equilibrium_atlas.png)

Recorded result: 6 representative best-found configurations are plotted, selected to cover zero, single, double and larger net winding where available, while spanning available sizes and couplings. The legend gives every parameter triple. Displayed selections are not a complete sector inventory; the coverage figure and tables give the full library.

Physics: an approximately unit step in unwrapped u is a positive phase slip, while a downward step is a negative phase slip. Localized strain stretches or compresses physical bonds. cos(2*pi*u) distinguishes particles near substrate minima (+1) and maxima (-1). The site energy combines that site's substrate cost with the outgoing spring's elastic cost at zero mismatch, so its sum equals the saved total energy. Such a local assignment is a bookkeeping convention.

Numerics and algorithm: every curve reads a saved final configuration. Only an integer global substrate translation is removed from the displacement display; it preserves energy and registry. The boundary endpoint encodes the winding and is not another particle. The coordinate is particle index, not physical distance; physical position is x/b=n+u. Positive bond length is checked separately, and crossing or overlapping particles would require explicit examination because harmonic springs alone do not impose a hard core.

Interpretation limits: regularly spaced structures may emerge after relaxation but were not imposed on the final state. A smooth-looking displacement profile does not prove stability, convergence, or global optimality. Net winding is the difference between positive and negative defect counts and need not equal the total number of local defects.

Source files: tables/best_found.csv; attempts/*/final.csv

## 06_search_and_precision.png — Search robustness and numerical refinement

![Search robustness and numerical refinement](figures/06_search_and_precision.png)

Recorded result: 206 sectors contain a finite energy_refinement_change and 206 contain a finite search_improvement. Blank entries mean unavailable comparisons, not zero changes. The running-best curves use force-converged finite-energy attempts in the recorded table order and subtract the lowest energy observed in that same sector; they include stationary points of every stability classification.

Physics: different basins can remain separated by energy barriers. Additional initial states may lower the best energy by discovering a previously missed arrangement. Tighter optimization, in contrast, tests numerical stationarity and ordering of already found competitors. These sources of uncertainty must be distinguished before interpreting an interaction energy or branch crossing.

Numerics and algorithm: the left panel is a cumulative minimum, so it is nonincreasing by construction. The other panels read the campaign's saved refinement and additional-search comparisons directly and plot their absolute magnitudes. The linear interval of every symlog energy axis is 1e-13. Exact zeros remain zero; values below the demonstrated repeatability floor must be qualified. A monotone record cannot prove that all basins have been searched.

Interpretation limits: initialization outcomes are deterministic search attempts rather than independent thermodynamic samples. Their spread is not a statistical error bar on the ground-state energy. An apparent plateau is useful evidence of robustness only alongside genuinely different initialization families, force checks, curvature checks and explicit missing-comparison counts.

Source files: tables/attempts.csv; tables/best_found.csv

## 07_fixed_winding_size.png — Fixed winding: dilute-defect and periodic-image convergence

![Fixed winding: dilute-defect and periodic-image convergence](figures/07_fixed_winding_size.png)

Recorded result: 6 (j,g) series with j=1 or j=2 are shown. A single available size appears as one point and cannot establish convergence. The largest available N in each series is used as a finite numerical comparison, not as an exact infinite-chain value; its own difference is exactly zero by construction.

Physics: increasing N at fixed j reduces the net defect concentration j/N and separates periodic images. This probes the isolated-defect or dilute-defect limit. The continuum scale xi=1/(2*pi*sqrt(g)) estimates the core width in particle-index units. N/xi indicates whether the cell is large relative to a core, though g=0 has no finite kink width and is excluded from this scaling.

Numerics and algorithm: energy per net defect is the saved best-found sector energy divided by |j|. The right panel compares each value with the largest computed system of that same j and g. Lines connect discrete computed sizes only; they are not fits. No exponential extrapolation or error estimate is inferred from two or three points, and the smallest visible changes must be compared with solver and search repeatability.

Interpretation limits: this is not a thermodynamic extrapolation at fixed nonzero density. A broad weakly pinned kink can have strong image overlap even in a large-looking chain. A low-energy configuration with unresolved stability retains that qualification in the source table.

Source files: tables/best_found.csv; tables/convergence.csv

## 08_fixed_density_size.png — Fixed winding density: a distinct bulk-size comparison

![Fixed winding density: a distinct bulk-size comparison](figures/08_fixed_density_size.png)

Recorded result: 9 of 49 matched exact rational (s,g) combinations are shown, prioritizing s=1/64,1/32,1/16 for legibility. Each occurs at two or more distinct sizes. Other matched groups remain in the numerical table. Missing curves represent missing size coverage. The j=0 sector is excluded to avoid a trivial zero-energy line.

Physics: the signed winding density is s=j/N, the mean spacing in substrate periods is w=1+s, the filling is nu=1/(1+s), and the positive net defect density per reduced physical length is j/(N+j). Holding s fixed holds these ratios fixed while increasing both the number of particles and defects. This is the appropriate size comparison for a bulk state at nonzero density; it answers a different question from fixed-j dilution.

Numerics and algorithm: densities are grouped by exact reduced integer fractions j/N, not approximate floating-point matches. Each point uses the saved best-found energy divided by N. The right panel subtracts the largest available N in that exact group, making the final reference zero by definition. Lines only connect available computed sizes and do not imply linear 1/N scaling or a fitted thermodynamic intercept.

Interpretation limits: periodic repetition of a small primitive configuration can make several supercell energies agree exactly while hiding symmetry-breaking alternatives. Diverse unconstrained starts and curvature checks remain necessary. These finite rational cells alone do not establish an irrational phase, a transition order, or a phason.

Source files: tables/best_found.csv; tables/convergence.csv

## 09_defect_energy_cost.png — Per-defect energies and qualified finite-cell excess

![Per-defect energies and qualified finite-cell excess](figures/09_defect_energy_cost.png)

Recorded result: 10 (N,g) series contribute positive-winding costs and 10 cells contain both j=1 and j=2 for a finite-cell excess comparison. The signed excess is retained; the symlog linear interval of 1e-11 is a plotting choice and is not an uncertainty estimate.

Physics: C/j measures the energy cost per net winding unit at zero mismatch. A density dependence can reflect core overlap, elastic interactions, and structural rearrangement. The quantity C[N,2]-2*C[N,1] compares two separate periodic calculations at the same N and g; the one-kink reference already interacts with its own images. It is therefore not automatically the isolated two-kink pair potential.

Numerics and algorithm: all energies come directly from best_found.csv; no continuum energy is substituted. Curves connect available integer sectors. A scientifically useful interaction claim requires independent single-kink size convergence, multiple system sizes, search robustness and tighter-relaxation sensitivity. If the excess is comparable with those numerical changes, its sign remains unresolved even when plotted above or below zero.

Interpretation limits: this figure supplies equilibrium-branch ingredients. Attractive or repulsive interaction, equilibrium soliton entry, and transition order cannot be concluded from one raw finite-cell difference. At fixed delta the exact -delta*j term changes sector rankings, but the full lower-envelope/transition analysis belongs to the subsequent stage.

Source files: tables/best_found.csv; tables/convergence.csv

## 10_sector_coverage.png — Coverage and unresolved sectors; cell labels count search starts

![Coverage and unresolved sectors; cell labels count search starts](figures/10_sector_coverage.png)

Recorded result: 206 sector rows are present. Their visual categories are {'soft': 132, 'stable': 74}. Each colored cell corresponds to one (N,j,g) row in best_found.csv, and its number is the recorded starts count. The actual status strings remain authoritative. Gray combinations have no row in the saved table; they are not evidence of a failed requested calculation.

Physics: N, winding and substrate strength jointly determine the finite-cell equilibrium problem. A library that is dense in one direction can remain insufficient in another: high winding at a single N cannot establish finite-size convergence, and many sizes at j=1 cannot replace nonzero-density states. Soft curvatures are physically interesting but require a numerical resolution statement.

Numerics and algorithm: status text and stability are mapped to five transparent display classes. Failed/unconverged records receive the failed category, resolved negative curvature is unstable, explicit soft or unresolved text remains soft, and positive-curvature/stable candidates receive stable. Unknown classifications are conservatively shown as soft. No missing cell is silently filled by symmetry or interpolation.

Interpretation limits: the map is an accounting tool. Counts of repeated starts cannot prove basin completeness. Positive curvature is local information, and unresolved cells remain visible rather than being discarded in favor of a cleaner-looking library. Full campaign completion is judged from the requested configuration, check table and report together.

Source files: tables/best_found.csv; config_resolved.json

## 11_curvature_refinement.png — Energy and curvature sensitivity under tighter relaxation

![Energy and curvature sensitivity under tighter relaxation](figures/11_curvature_refinement.png)

Recorded result: 412 linked refinement comparisons have saved eigenpairs. The largest absolute energy change is 4.44089e-16; the largest lowest-curvature change is 2.74743e-10. Each comparison uses its actual parent attempt, not a different initialization selected by proximity.

Physics: a small residual force can coexist with substantial displacement sensitivity along a soft mode. Tightening the equilibrium solution tests that sensitivity directly. Energy can appear converged while the smallest curvature still changes, so these diagnostics answer different questions.

Numerics and algorithm: the saved parent and child coordinates independently reconstruct the substrate Hessian diagonal. Their spring off-diagonals are identical, so the largest diagonal difference is the operator-norm change between those two computed Hessians. The dashed identity line compares that scale with the lowest-eigenvalue shift; floating-point eigensolver residuals must also be considered. Zero and sub-floor differences remain in the CSV. The symlog intervals and a minimum 1e-13 energy display range avoid visually magnifying machine-level fluctuations.

Interpretation limits: this measures sensitivity between computed refinements, not a rigorous bound to the exact equilibrium and not a phason-gap measurement. Unconverged stricter attempts are identified in precision_refinement.csv. Search incompleteness and finite-size effects remain separate.

Source files: tables/attempts.csv; attempts/*/final.csv; attempts/*/stability.json
