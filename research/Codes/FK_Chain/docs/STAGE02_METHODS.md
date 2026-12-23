# Stage 02: implemented equilibrium library and evidence

Implemented and measured 17 October 2026. Start with [the combined illustrated review](../runs/stage02_review/analyses/final_02/STAGE02_REPORT.pdf), [the complete figure guide](../runs/stage02_review/analyses/final_02/STAGE02_FIGURE_GUIDE.md), or [the local gallery](../runs/stage02_review/analyses/final_02/index.html).

## Measured campaigns

| Campaign | Scope | Attempts | Requested sectors | Campaign checks |
|---|---|---:|---:|---:|
| stage02_pilot | N=128,256; g=0.001; j=-2,-1,0,...,4 | 191 | 14 | 53/53 |
| stage02_equilibrium | N=128,256,512; g=0.0001,0.001,0.01; j=0,...,N/16 and -1,-2,-4 | 3847 | 204 | 463/463 |
| stage02_isolated_extension | N=1024; g=0.0001; j=1,2 | 20 | 2 | 8/8 |

Controls are additional attempts within these counts; they are not additional requested library sectors. The combined review joins the main and extension tables without rerunning C or altering either original campaign. It therefore contains 3867 attempts, 206 sector rows, and 471 checks. The pilot remains a separate commissioning record.

The main library includes 177 contiguous nonnegative sectors and 27 independent negative-winding audits. Its selected states have 74 positive-curvature classifications and 130 soft/unresolved classifications. The two extension states are also soft/unresolved. These are local curvature screens, not claims about a phason.

All 204 main sectors have a usable best-found candidate. Of the main attempts, 3787 reached their force target, three are evaluate-only controls, and 57 reached the iteration limit. The unsuccessful attempts remain saved. A campaign passing its checks does not mean every initialization converged.

## Model and ensemble

The Hamiltonian, units, twist, and Fields/Lattice1d layout are unchanged. All particle masses are identical. At fixed N, comparing winding j changes M=N+j and cell length Mb. Every equilibrium coordinate is free; no center-of-mass or fixed-site condition is imposed.

For every configuration the exact identity is

\[
\mathcal U(\delta)=\mathcal U(0)-\delta j+\tfrac12N\delta^2.
\]

Thus each library sector is minimized at zero mismatch. Saved constants are best-found estimates, not mathematically certified constrained global minima. Mismatch-dependent branch comparison and transition-order inference remain Stage 03.

Controls recover the free-chain energy j^2/(2N), commensurate zero energy, the lower bound C>=j^2/(2N), mismatch reweighting, and opposite-winding symmetry. Small nonzero-mismatch relaxations also test the complete input-to-output workflow.

## Executable and runtime input

The C equilibrium program is separate from the fixed validation driver:

    make all
    make check
    make check-equilibrium

One explicit attempt can be run using:

    build/fk_equilibrium --n 256 --j 1 --g 0.001 --delta 0 \
        --input initial.csv --output existing_empty_directory \
        --tolerance 1e-10 --max-iterations 20000 --history 12

The input CSV has exactly N ordered rows with columns index,u. Its stored values are round-trip double-precision decimal representations. Velocities are initialized to zero. The output directory must exist and be empty; output files use exclusive creation.

The program saves initial.csv, final.csv, relaxation.csv, and result.json. State columns are index,u,x,bond,force,spring_energy,substrate_energy. Here x=n+u and bond=1+u_next-u, with the twist in the last bond. Local spring energy belongs to the outgoing bond; its sum plus all substrate energies is the total.

Result metadata includes actual N,M,j,g,delta, solver settings, energy components, force diagnostics, bond extrema, winding sum, counts, convergence, and termination reason. Successful finite evaluation or convergence exits zero; a finite nonconverged optimization exits two. Invalid input, nonfinite states, allocation/I/O failures, and malformed states return errors. Evaluate-only computes the original state without minimizing it and labels its termination evaluated.

The shared L-BFGS result now includes an explicit termination enumeration. The numerical operations remain unchanged: 45 CSV files overlapping the archived Stage 01 baseline were reproduced byte-for-byte.

## Campaign orchestration and initial states

Python reads and validates real JSON inputs; these settings control the calculation:

    python analysis/run_stage02.py --config configs/stage02_pilot.json \
        --output runs/my_new_pilot

The main and extension configurations are stage02_equilibrium.json and stage02_isolated_extension.json. Existing output directories are rejected unless explicit resume is requested. Campaign executables are compiled from their own archived source, preventing shared-build races.

The main run uses twelve named cold starts: four uniform ramps at different phases/perturbations, even site/bond-offset trains, uneven and clustered trains, reproducible random variants, and an extra kink-antikink-pair arrangement. Two additional random starts follow. The pilot uses its configured first eight cold recipes; the extension uses six.

Generalized trains use periodic sech-shaped bond-strain bumps. Each signed bump is normalized to its unit winding, then integrated to displacement. Extremely broad seeds reduce to a winding ramp when their width exceeds the cell. Initial arrays, recipe parameters, PCG64 identity, and deterministic hashed seeds are archived. All coordinates become unconstrained optimization variables.

Forward continuation reuses the same N,j solution from smaller g; a reverse pass uses the next larger g. Both retain parent IDs and independent cold starts. Resolved saddles receive perturbations in both signs of their negative eigenvector, with maximum coordinate amplitudes 0.001 and 0.01, followed by free relaxation.

## Relaxation, independent checks, and stability

Initial L-BFGS settings are memory 12, maximum 20000 accepted iterations, and maximum-force tolerance 1e-10. Linked refinements request 1e-11 and 1e-12. An unattained stricter target remains a nonconverged attempt; it does not erase earlier usable candidates.

The line search retains the documented Armijo condition and separately logged near-roundoff gradient-decrease route. Optimizer iteration is not physical time.

Python independently reconstructs energy and forces from final coordinates. It uses long-double energy accumulation and the cancellation-resistant substrate form 2g sin^2(pi*u). Every selected candidate must have finite values, positive physical bonds, the requested force residual, and consistent independent diagnostics.

The initial implementation uses dense NumPy symmetric eigenanalysis, including the selected N=1024 extension. The complete spectrum is computed, and the eight lowest signed algebraic eigenpairs are saved (all pairs for N<8). Sparse large-system eigenanalysis remains a future scaling extension. The campaign currently rejects N>2048 to keep this dense implementation bounded.

For normalized eigenvectors save residuals ||H e-lambda e||, orthogonality, method, force target, operator scale, and a conservative engineering screen:

\[
\epsilon_{\rm screen}=\max\left(10^{-9},\,10r_{\max},\,
32\epsilon_{\rm machine}N\max(1,\|H\|_\infty)\right).
\]

Negative curvature below minus this screen is unstable; positive curvature above it is positive_curvature; the remaining interval is soft_unresolved. This is not a rigorous eigenvalue uncertainty. Signed values are never clipped to zero or square-rooted before classification.

Selection chooses the lowest-energy eligible non-unstable candidate. If it is soft/unresolved, that status is retained. Resolved saddles cannot be selected as minima. The review's selection_audit.csv separately identifies the lowest force-converged, positive-curvature, and soft candidates.

Structural clustering checks both energy proximity and coordinates under exact integer substrate translations and twisted cyclic relabeling. The coordinate comparison tolerance is 2e-5 and the energy prefilter is 1e-8*max(1,|E|). These are numerical clustering conventions; every original state remains available. No fractional phase translation is removed. Energy-close distinct clusters are counted using a separate 1e-10 energy window, without claiming exact degeneracy.

## Precision and size evidence

Independent re-evaluation of the main archive finds maximum C/Python energy disagreement 4.4408920985e-16, force disagreement 3.5128150389e-15, and saved low-mode residual 4.8051452571e-14. These quantify implementation consistency, not the error to an unseen global minimum.

The largest saved main-sector linked energy-refinement change is 4.4408920985e-16. The combined review adds per-refinement curvature, coordinate, and Hessian-diagonal sensitivity in precision_refinement.csv and Figure 11. Because the off-diagonals are unchanged, the largest diagonal change bounds the operator-norm difference between the two computed Hessians. It does not bound either state's difference from an exact equilibrium.

Fixed-j dilution and fixed-j/N bulk comparisons have separate figures. The broadest one-kink data illustrate the need:

| N | g=0.0001, j=1 energy |
|---:|---:|
|128|0.012748016842162025|
|256|0.012731702409963897|
|512|0.012731697134068545|
|1024|0.012731697134067996|

The N=512 to 1024 change is about 5.5e-16, while the smaller cells have detectable image effects. For two kinks, energies at N=512 and1024 differ by about 1.06e-8; the latter approaches twice the independently computed one-kink reference. These checks concern the observed energies over these sizes, not an analytic bound on every remaining correction.

C_N,2-2 C_N,1 compares different periodic arrays. Its tiny sign cannot alone establish attraction or repulsion. Random-start spread is not a thermodynamic statistical error bar. Initialization completeness, relaxation sensitivity, numerical eigenanalysis, periodic images, and limited sector coverage remain separate qualifications.

## Data schema, interruption, and analysis versions

Each campaign saves original/resolved configuration, source snapshot, campaign binary, build log, provenance, inputs, attempts, scalar histories, initial/final states, signed low modes, tables, reports, and graphics. Every attempt has immutable identity, full initialization metadata, seed, parent, and file hashes.

Resume checks source, resolved inputs, executable, and saved artifact hashes. Completed tasks are reused only after validation. Interrupted tasks remain present and receive a new retry ID plus predecessor metadata when rerun. This is a cold task restart: optimizer-memory serialization and exact mid-iteration continuation are not implemented.

Completed reports are protected from accidental re-rendering. Create a new analysis directory:

    python analysis/plot_stage02.py runs/stage02_equilibrium \
        --output-directory runs/stage02_equilibrium/analyses/review_001

New analysis provenance records its parent data and plotting source. The combined review is derived from two immutable campaigns; its state paths refer to the original sibling folders.

Every PNG has PDF/SVG counterparts and an explanation in the illustrated report and figure guide. The combined review includes eleven figure families, adding direct energy/curvature-refinement sensitivity to the original ten campaign figures. Its figure manifest maps graphics to input-file hashes and archived analysis code.

Audit an original numerical campaign with:

    python analysis/audit_stage02.py runs/stage02_equilibrium --states \
        --output /tmp/stage02_audit.json

This verifies recorded source/artifact hashes, exact sector accounting, eligibility, independent energy/force evaluation, and saved eigenpair residuals without altering the archive. The combined derived review has its own parent/hash audit record.

## Validation and remaining scientific questions

The existing 31 C checks pass. Six persistent relaxation-termination checks and 26 Python tests pass, including runtime input, no-overwrite behavior, invalid/nonfinite inputs, exact controls, low modes, symmetry clustering, defect diagnostics, hash-checked resume, corrupted-artifact rejection, and retained interrupted-task retry. AddressSanitizer and UndefinedBehaviorSanitizer checks pass; LeakSanitizer remains excluded for the previously documented environment restriction.

Stage 02 supplies a reproducible finite-sector equilibrium library with competing states and explicit soft directions. Its finite search does not certify all global minima. The existing winding interval is a starting domain; future lower-envelope scans must expand it if a selected branch reaches the boundary. Thermodynamic transition order, irrational-limit sliding/pinning, and bulk phason identification require their separately planned experiments.
