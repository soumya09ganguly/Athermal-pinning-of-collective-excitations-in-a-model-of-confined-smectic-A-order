# Harmonic Bloch calculation for the fixed-winding FK chain

The reduced-unit energy is

\[
E=\sum_{n=0}^{N-1}\left\{\tfrac12(u_{n+1}-u_n-\delta)^2
+g[1-\cos(2\pi u_n)]\right\},\qquad u_{n+N}=u_n+j.
\]

The physical particle position is \(x_n=n+u_n\), the substrate period is
\(b=1\), all masses are one, and the cell length is \(L=N+j\).
Within a prescribed winding sector the equilibrium force and Hessian are
independent of the mismatch \(\delta\). Frequencies are in the model's reduced
inverse-time units; wavevectors below are in inverse substrate-period units.

## Bloch convention and exact operator

Perturbations of one cell satisfy

\[
\eta_{n+N}=e^{i\theta}\eta_n,\quad\theta=qL,\qquad
H(q)e_\alpha=\lambda_\alpha(q)e_\alpha,
\quad\lambda_\alpha=\Omega_\alpha^2.
\]

The diagonal is \(2+4\pi^2g\cos(2\pi u_n)\). Each interior spring has
off-diagonal element \(-1\). The boundary entries are
\(H_{N-1,0}=-e^{i\theta}\), \(H_{0,N-1}=-e^{-i\theta}\).
At \(N=2\), an interior and a boundary spring join the same two represented
sites, so their off-diagonal contributions must be *added*.

The matrix is complex Hermitian. The permutation
\(0,1,N-1,2,N-2,\ldots\) places every cycle edge within two diagonals of the
main diagonal. `banded_bloch` therefore stores three complex bands, and
`solve_bloch` calls SciPy's selected-index Hermitian banded eigensolver.
Matrix storage is O(N); LAPACK's eigenvector calculation may allocate O(N²)
workspace. This is a CPU reference implementation, not a claim of GPU
acceleration or O(N) total workspace.

Substrate phases are reduced by represented integers before evaluating the
cosine. Signed eigenvalues are returned without clipping, absolute values or
frequency conversion. A negative eigenvalue must trigger a stability and
accuracy investigation before a frequency is assigned.

## API

```python
result = solve_bloch(u, j, g, theta, k=j+4, guard=2)
```

`u` is a finite one-dimensional array with at least two sites. `j` is an integer,
`g` is finite and nonnegative, and `L=N+j` must be positive. `theta` is the
dimensionless boundary phase, not the wavevector itself. `k` is a positive
integer. `guard` is a nonnegative count of additional low eigenpairs. All
`min(N,k+guard)` computed eigenpairs are returned:

| Key | Meaning |
|---|---|
| `eigenvalues` | Ascending signed \(\lambda\), including guard pairs |
| `eigenvectors` | Columns in the original particle order and boundary Bloch gauge |
| `residuals` | Independent \(\|He-\lambda e\|_2\) for each normalized pair |
| `orthogonality_error` | Infinity norm of \(V^\dagger V-I\) |
| `operator_norm_bound` | \(4+\max|4\pi^2g\cos(2\pi u)|\) |
| `relative_residuals` | Residual divided by this operator-norm bound |
| `theta`, `q`, `L` | Boundary phase, physical Bloch wavevector and cell length |
| `requested_k`, `computed_k` | Requested main count and computed count including guards |
| `backend` | `complex_hermitian_cycle_banded_cpu` |
| timing keys | Assembly, eigensolver and total wall times in seconds |

The independent operator application uses the two neighboring represented
vectors with explicit \(e^{\pm i\theta}\) seam factors. Its residual checks
validate eigenpairs for the supplied coordinates. They do not bound the error
in those equilibrium coordinates, prove global minimality, or establish an
arbitrarily small physical gap. Degenerate or nearly degenerate modes require
subspace comparison, rather than interpretation of an arbitrary individual
eigenvector.

## Character diagnostics

`phase_tangent(u,j,theta)` constructs a normalized approximation to translation
of the complete modulation. It uses the centered derivative of the *unwrapped*
profile \(-du_n/dn\), including the nonzero mean slope \(j/N\), and a smooth
Bloch envelope \(e^{i\theta n/N}\). It is a character proxy. In a discrete
pinned chain it is not an exact equilibrium derivative or an assumed zero mode.

`mode_character` returns the squared normalized projection onto that tangent
and the participation fraction

\[
P_\alpha=\frac{(\sum_n|e_{n\alpha}|^2)^2}
{N\sum_n|e_{n\alpha}|^4}.
\]

A uniform displacement has \(P=1\); a mode on one site has \(P=1/N\).
Localization alone does not distinguish a phason from an internal defect mode.
`subspace_overlap` provides a projection invariant to basis rotations inside a
chosen eigenspace; QR handles small orthogonality errors.

`soliton_translation_projections` obtains approximate local center-shift
amplitudes by fitting \(-du/dn\) within wrapped Gaussian windows around supplied
soliton centers. Centers, window widths and fitted displacement amplitudes are
in *particle-index* units. Bloch seam images are given their required phase.
Window-width convergence and comparison with direct center tracking remain
necessary; overlapping cores can make this proxy ambiguous.

## Physical density visibility

For physical positions \(x_n\),

\[
\rho_p(Q)=\sum_n e^{-iQx_n},\qquad
\delta\rho_{p,\alpha}(Q)=-iQ\sum_n e^{-iQx_n}e_{n\alpha}.
\]

`density_mode_visibility(x,vectors,wavevectors)` returns
\(|\delta\rho_{p,\alpha}(Q)|^2/N\). It is a linear density-response weight for
the supplied unit-normalized mode. It is not a thermally averaged dynamical
structure factor or a mode lifetime. Finite-cell projection alone does not
enforce an arbitrary caller's scattering selection rule; the Bloch phase must
be chosen consistently with the scattering offset \(Q-G\).
At \(Q=0\) the response vanishes exactly by particle-number conservation.
Around a structural reciprocal vector \(G\), selecting \(Q=G+q\) provides a
physical-space probe of the Bloch branch. FFTs over particle labels and Fourier
transforms of the physical particle density are different observables.

## Validation controls

The automated tests compare the solver with:

1. The exact folded free-chain spectrum
   \(\lambda_m=4\sin^2[(\theta+2\pi m)/(2N)]\).
2. The exact locked-chain spectrum, shifted by \(4\pi^2g\).
3. Independent dense assembly and operator application, including the two
   springs at N=2 and odd/even cells.
4. The complete explicit repeated-cell spectrum versus the union of cell
   Bloch spectra at \(\theta=2\pi m/R\).
5. Exact free-chain plane waves to check the boundary-phase sign.
6. A substrate-maximum configuration, confirming that its negative curvature
   is returned with its sign intact.
7. Time-reversal equality of the \(+\theta\) and \(-\theta\) spectra.
8. Character projections, subspace-rotation invariance and known participation
   fractions.
9. Finite-difference physical-density response and the exact zero at Q=0.
10. A known local profile displacement to check center-shift units.

The controls establish the harmonic algorithm. Whether a measured low branch
is an incommensurate phason, and whether its gap survives rational-approximant
and accuracy limits, remains a scientific conclusion of the production study.
