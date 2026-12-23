# Numerical methods and validation

This document describes the Stage 01 implementation and the numerical procedures reserved for later stages. Equations and conventions refer to [THEORY.md](THEORY.md). A procedure described as planned has not supplied scientific evidence merely by being included here.

The C implementation is the simulation engine. Python orchestrates runs, records provenance, and generates figures from C output. Future eigenvalue and FFT analysis may use established numerical libraries; each dependency and version must be recorded when introduced.

## 1. State representation and ownership

The code follows the user's site-based C convention:

    typedef struct { double u, v, force; } Fields;
    typedef struct {
        size_t n;
        long periods;
        double length;
        Fields *fields;
    } Lattice1d;

One contiguous allocation holds the particle fields. The index is a particle label. The physical reduced coordinate is \(X_i=i+u_i\). The model parameters \(g,\delta\) belong to a separate parameter structure, rather than being duplicated at every particle.

The number of particles is \(N={\rm n}\), the substrate-period count is \(M={\rm periods}\), and the reduced cell length is \(M\). The signed winding is calculated as \(j=M-N\). Construction currently requires \(N\geq2\) and \(M>0\); destruction supports a zero-initialized object and releases owned storage.

Read-only functions accept a const lattice pointer. Force routines update the force fields; a stored force is a cache for a particular configuration and parameter set. It must be recomputed after a configuration changes before being used as an observable.

Energy, analytic gradient, analytic Hessian, and dynamics share the same model definitions. This prevents equilibrium and dynamics from silently using different substrate amplitudes or edge bonds.

The Hessian has both a dense construction routine for inspection and a matrix-vector routine for scalable calculations. Input and output vectors in the latter must not alias.

## 2. Boundary treatment

For each force or energy evaluation, neighbors are obtained from

\[
u_{qN+r}=u_r+qj,\qquad 0\leq r<N.
\]

The last spring therefore joins \(u_{N-1}\) to \(u_0+j\). Its contribution cannot be computed by wrapping the array index alone.

Integration-stage displacements use the same twist. Velocities and linear perturbations use ordinary periodic wrapping. The fixed winding offset is never evolved by an integrator.

The boundary validation includes a two-particle twisted chain. In that case both neighbor entries in the Hessian connect the same pair and must be accumulated. Integer shifts of every displacement are tested as an exact discrete substrate symmetry.

No particle is held fixed during relaxation. The code does not remove mean displacement as a gauge condition. For \(g>0\), that operation would generally remove a physical degree of freedom.

## 3. Energy and derivative verification

For a nonuniform deterministic test state, the analytic gradient is compared with central energy differences:

\[
g_i^{\rm FD}(h)=
\frac{\mathcal U(\mathbf u+h\mathbf e_i)-
      \mathcal U(\mathbf u-h\mathbf e_i)}{2h}.
\]

The diagnostic records both maximum error and root-mean-square error over particles. The test scans \(h\), rather than relying on a single difference step. Central differences initially have an \(O(h^2)\) truncation error. At very small \(h\), subtractive cancellation and floating-point roundoff can increase the error.

The Hessian-vector product is checked independently:

\[
\mathsf H\mathbf z \simeq
\frac{\nabla\mathcal U(\mathbf u+h\mathbf z)-
      \nabla\mathcal U(\mathbf u-h\mathbf z)}{2h}.
\]

Additional checks compare the dense matrix with the matrix-vector routine, verify symmetry, and verify that force is the negative gradient.

Mismatch reweighting is tested directly at several \(\delta\) values:

\[
\mathcal U(\delta)-\mathcal U(0)
=-\delta j+\frac N2\delta^2.
\]

The corresponding gradients must agree. This catches an incorrect boundary twist or a spurious bulk mismatch force.

The energy routine evaluates the substrate as \(2g\sin^2(\pi u)\), equivalent to \(g(1-\cos2\pi u)\) but less susceptible to cancellation near a minimum. Periodic trigonometric phases are reduced before evaluation. Energy sums use long double accumulation before conversion to the double output; the precision of long double is platform dependent.

The reference-relative energy is accumulated from its direct expression rather than by subtracting two large total energies. These choices reduce avoidable loss of precision; they do not make arbitrarily small branch differences or gaps resolvable.

The run's checks file records actual errors and acceptance limits. Passing a finite-difference check does not establish the uniqueness or stability of any relaxed state.

## 4. Synchronous full-chain RK4

Define the complete state as \(\mathbf y=(\mathbf u,\mathbf v)\) and its derivative as

\[
\mathbf f(\mathbf y)=(\mathbf v,\mathbf F(\mathbf u)).
\]

For step size \(h\), classical RK4 uses

\[
\begin{aligned}
\mathbf k_1&=\mathbf f(\mathbf y_n),\\
\mathbf k_2&=\mathbf f(\mathbf y_n+h\mathbf k_1/2),\\
\mathbf k_3&=\mathbf f(\mathbf y_n+h\mathbf k_2/2),\\
\mathbf k_4&=\mathbf f(\mathbf y_n+h\mathbf k_3),\\
\mathbf y_{n+1}&=\mathbf y_n+
 \frac h6(\mathbf k_1+2\mathbf k_2+2\mathbf k_3+\mathbf k_4).
\end{aligned}
\]

Each stage is built for all particles before the next stage's forces are evaluated. The integrator never updates one particle through a whole RK4 step while neighbors remain at another time or stage.

The workspace owns a complete temporary lattice and four derivative buffers. Persistent coordinates are advanced only after all four stages are available. This preserves the user's Fields/Lattice convention while making the coupled update synchronous.

The current Hamiltonian is autonomous. If a time-dependent drive is added later, its coefficient must be evaluated at \(t,t+h/2,t+h/2,t+h\) in the four stages.

### RK4 convergence experiment

The substrate-free chain is exactly linear. A single Fourier mode can therefore be compared against its exact displacement and velocity at a fixed final time:

\[
u_i(\tau)=A\cos(p\,i)\cos(\Omega\tau),\quad
v_i(\tau)=-A\Omega\cos(p\,i)\sin(\Omega\tau).
\]

Here \(p\) denotes the fixed phase advance per particle label.

The test error is the root-mean-square error over the combined displacement/velocity state, divided by \(A\). Halving \(h\) at the same final time should reduce that error by approximately \(16\) before roundoff dominates:

\[
p_{\rm obs}=\frac{\log[\epsilon(h)/\epsilon(h/2)]}{\log2}
\longrightarrow4.
\]

The Stage 01 timesteps, final time, and tolerances are archived with the run. The exact linear mode avoids confusing temporal discretization with nonlinear frequency shifts or approximate equilibrium error.

## 5. Velocity-Verlet cross-check

The independent conservative integrator uses

\[
\begin{aligned}
\mathbf v_{n+1/2}&=\mathbf v_n+\frac h2\mathbf F(\mathbf u_n),\\
\mathbf u_{n+1}&=\mathbf u_n+h\mathbf v_{n+1/2},\\
\mathbf v_{n+1}&=\mathbf v_{n+1/2}+
                   \frac h2\mathbf F(\mathbf u_{n+1}).
\end{aligned}
\]

It is second-order accurate and symplectic for the separable Hamiltonian. It generally gives bounded oscillatory energy error at a suitable fixed timestep; it does not conserve the exact Hamiltonian at each step.

Stage 01 evolves the same weakly excited commensurate chain with RK4 and Verlet. It records both total-energy errors and their final state difference. The RK4 mode test establishes the requested fourth-order behavior. The Verlet experiment is an independent dynamics check, rather than a claim that the two methods have equal error at equal timestep.

Energy errors should be divided by the excitation energy above the relaxed state:

\[
\epsilon_E(\tau)=
\frac{\mathcal H(\tau)-\mathcal H(0)}
     {\mathcal H(0)-\mathcal U_{\rm equilibrium}}.
\]

The Stage 01 commensurate equilibrium has zero potential energy, so this denominator equals the initial total energy. Future dynamics about a defect state must subtract its nonzero equilibrium energy.

## 6. L-BFGS equilibrium relaxation

The solver minimizes the potential over all \(N\) displacement coordinates in one winding sector. It uses analytic gradients and a limited-memory inverse-Hessian approximation. The relaxation changes coordinates; it does not represent physical time.

Write \(\mathbf g_k=\nabla\mathcal U(\mathbf u_k)\), and store recent correction pairs

\[
\mathbf s_k=\mathbf u_{k+1}-\mathbf u_k,\qquad
\mathbf y_k=\mathbf g_{k+1}-\mathbf g_k,\qquad
\rho_k=(\mathbf y_k^T\mathbf s_k)^{-1}.
\]

The two-loop recursion applies the inverse-Hessian approximation to the current gradient. The initial scalar inverse-Hessian estimate uses
\(\gamma=(\mathbf s^T\mathbf y)/(\mathbf y^T\mathbf y)\) when positive and finite, otherwise one.

The candidate direction is \(\mathbf p_k=-\mathsf B_k\mathbf g_k\). If its directional derivative \(\mathbf g_k^T\mathbf p_k\) is nonnegative or nonfinite, the solver discards the history and falls back to steepest descent.

### Line search and roundoff treatment

Each search starts with \(\alpha=1\) and halves the step on rejection. Normal acceptance requires the Armijo condition

\[
\mathcal U(\mathbf u_k+\alpha\mathbf p_k)
\leq\mathcal U(\mathbf u_k)
+10^{-4}\alpha\mathbf g_k^T\mathbf p_k.
\]

The implementation permits at most 60 trial reductions for one accepted iteration.

Very near stationarity, the predicted energy decrease can be smaller than the error in summing the energy. A second acceptance route is therefore available only when:

1. The new energy is finite and no more than
   \(8\epsilon_{\rm machine}\max(1,|\mathcal U_k|)\) above the old energy.
2. The independently evaluated squared gradient norm decreases by at least the factor \(1-10^{-4}\alpha\).

This is an explicit finite-precision modification to a strict Armijo search. Small accepted energy increases within that allowance must not be interpreted as uphill physical dynamics. The relaxation history's acceptance column identifies initial, armijo, and roundoff_gradient states.

The curvature update is accepted only if

\[
\mathbf s^T\mathbf y>0,\qquad
\mathbf s^T\mathbf y>
10^{-12}\sqrt{(\mathbf s^T\mathbf s)(\mathbf y^T\mathbf y)}.
\]

Otherwise the stored history is cleared. This prevents unsuitable curvature from constructing an indefinite inverse-Hessian approximation.

### Stopping and pilot parameters

The convergence criterion is

\[
r_\infty=\max_i|F_i|\leq {\rm force\_tolerance}.
\]

Stage 01 pilot settings are a maximum of 20,000 iterations, a history length of 12, and force tolerance \(10^{-10}\). They are numerical settings, not measured outcomes.

The returned result contains convergence status, iteration and evaluation counts, initial/final energies, and maximum force. The iteration history records energy, residual, step length, evaluation count, and acceptance route; final coordinates are saved separately.

The solver may terminate because of the iteration budget, an unsuccessful line search, invalid input, or an I/O/allocation error. Such a termination must not be silently labeled converged.

A small force residual can also occur at a saddle. For the pilot, “selected minimum” means the lowest-energy force-converged candidate among the tried starts. Rigorous certification of a global minimum is not supplied by L-BFGS.

## 7. Pilot initialization and comparisons

The deterministic Stage 01 pilot uses \(N=256\), with sectors \(j=0,+1,-1,+2\) at \(g=10^{-3}\), and additional single-kink cases at \(g=10^{-4}\) and \(10^{-2}\).

Initializations include site-centered and half-site-shifted continuum defect profiles, and perturbed uniform states. The two-kink seed places defects well apart. All reported starts and their convergence statuses are retained.

The pilot compares:

- Kink and antikink energies, exploiting the model's symmetry.
- One-kink energy against \(4\sqrt g/\pi\).
- The trend in continuum discrepancy as pinning becomes weaker.
- Two separated kink energies against twice the isolated-kink energy.
- Relaxed profiles against the continuum shape.

A two-kink additivity comparison at one large separation is a useful consistency check. It does not measure the interaction over a range of separations or establish its sign near a phase transition.

Site- and bond-centered seeds can approach distinct stationary points in a discrete lattice. Their energy difference must not be called a Peierls–Nabarro barrier without a controlled path or constrained translation analysis.

## 8. Harmonic spectra: current checks and later extensions

Stage 01 verifies the Hessian against exact free-chain and commensurate plane waves. It calculates a Rayleigh quotient

\[
\lambda_{\rm R}=\frac{\mathbf z^T\mathsf H\mathbf z}
                     {\mathbf z^T\mathbf z}
\]

and a normalized eigen-equation residual for the analytically known mode. This validates the operator. It is not an arbitrary incommensurate eigenspectrum or a phason calculation.

As a separate analysis, Python reconstructs the dense Hessian directly from each saved pilot configuration and calls NumPy's symmetric eigenvalue-only routine eigvalsh. This independent construction checks signed low eigenvalues and reveals stationary saddles. Stage 01 uses a conservative screening threshold of \(10^{-9}\) in squared-frequency units: values below \(-10^{-9}\) are unstable; magnitudes no larger than \(10^{-9}\) are soft_unresolved; values above \(10^{-9}\) have positive_curvature.

This fixed screening threshold is not a measured uncertainty on a phason gap. Stage 01 saves signed spectra but does not save eigenvectors or eigen-equation residuals for this supplemental dense calculation. The later tiny-gap study requires the error-budget and residual analysis below.

Later stages will use a symmetric dense eigensolver for small chains and an iterative symmetric method for selected low modes of larger chains. Library name/version, solver tolerances, normalization, eigenvalue residuals, and orthogonality must be archived.

For a normalized computed eigenvector \(\mathbf e\), the residual is

\[
r_\lambda=\|\mathsf H\mathbf e-\lambda\mathbf e\|_2.
\]

For an exact Hermitian matrix this bounds the distance from \(\lambda\) to some eigenvalue. It does not alone prove that the iterative solver found the lowest eigenvalue, or that the equilibrium coordinates are sufficiently accurate.

Tiny-gap analysis must keep errors in \(\lambda=\Omega^2\), rather than first taking square roots of values that may change sign. Compare the eigenvalue with:

- The eigensolver residual and floating-point operator scale.
- Changes caused by tighter equilibrium residuals.
- Changes across independent initializations.
- Size and rational-approximant changes.

A finite force tolerance is not a uniform coordinate-error bound. Along a soft direction, \(\delta\mathbf u\simeq\mathsf H^{-1}\delta\mathbf F\) can be large. If a gap is smaller than the demonstrated numerical uncertainty, report a bound or unresolved interval.

## 9. Planned Fourier and dynamics procedures

Stage 01 includes a preliminary static spectrum from direct particle-phase sums using the saved commensurate, one-kink, and two-kink positions. It is evaluated at each cell's allowed reciprocal wavevectors near the substrate reciprocal vector. These finite rational examples illustrate the observable; they do not constitute an FFT validation or a converged satellite/transition analysis.

A gridded spatial FFT will be checked against direct sums over a documented wavevector interval before replacing them for large scans.

For time-resolved spectra, selected complex density amplitudes will be sampled at spacing \(\Delta\tau_s\). The Nyquist angular frequency is \(\pi/\Delta\tau_s\), and the bin spacing is \(2\pi/T_{\rm obs}\). Window choice broadens lines and changes power normalization; both effects must be reported.

The time-domain density mean will be saved as the elastic component, then subtracted for the inelastic spectrum. The normalization will be tested with a synthetic sinusoid and Parseval's identity. FFT sign, forward/inverse scaling, and one-sided/two-sided conventions belong in the analysis metadata.

Weak deterministic mode excitations and repeated random excitations will test agreement with Hessian predictions. A smaller-amplitude repeat is required to establish the linear regime. Timestep and observation-time convergence answer different questions and must be varied separately.

No relaxation damping or thermostat will remain active during a conservative linewidth or mode-frequency measurement. A driven or damped study would be a separately defined experiment.
