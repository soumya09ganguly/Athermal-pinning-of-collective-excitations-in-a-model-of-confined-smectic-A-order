# Model, conventions, and analytic benchmarks

This document specifies the classical Frenkel–Kontorova model used by the numerical experiment. The discrete model is the object being simulated. The continuum sine-Gordon expressions are controlled benchmarks when their width and size assumptions hold; they are not imposed on the numerical ground state.

The research question is whether the relaxed chain develops solitons continuously as mismatch increases and whether an incommensurate structure has a collective sliding mode. These questions concern different limits and require different numerical evidence.

## 1. Physical Hamiltonian

There are \(N\) identical particles of mass \(m\), connected in their label order by harmonic springs of stiffness \(K\) and rest length \(a_0\). A fixed sinusoidal substrate has period \(b\) and amplitude parameter \(V_0\):

\[
H=\sum_{i=0}^{N-1}\frac{p_i^2}{2m}
 +\sum_{i=0}^{N-1}\frac K2(x_{i+1}-x_i-a_0)^2
 +\sum_{i=0}^{N-1}V_0[1-\cos(2\pi x_i/b)].
\tag{1}
\]

Here \(V_0\) is half the height of the substrate barrier: the difference between a minimum and a maximum is \(2V_0\). Stating this convention is essential when comparing parameters with papers using a different definition of substrate strength.

The springs connect labeled neighbors. This Hamiltonian has no excluded-volume term. We monitor the smallest bond length because a configuration with reversed particle ordering would need additional interpretation as a model of molecular positions.

All particles have the same mass. Commensurability refers to their positions relative to the substrate, rather than to a periodic pattern in particle masses. Classical zero-temperature equilibrium minimizes potential energy and is independent of \(m\); the frequencies depend on \(m\).

## 2. Reduced units and displacement variables

Use the following scales:

| Quantity | Unit | Reduced variable |
|---|---|---|
| Position | \(b\) | \(X_i=x_i/b\) |
| Time | \(t_0=\sqrt{m/K}\) | \(\tau=t/t_0\) |
| Energy | \(Kb^2\) | \(\mathcal H=H/(Kb^2)\) |
| Force | \(Kb\) | \(F_i=F_i^{\rm physical}/(Kb)\) |
| Angular frequency | \(\sqrt{K/m}\) | \(\Omega=\omega\sqrt{m/K}\) |
| Wavevector | \(1/b\) | \(\kappa=kb\) |

Define displacement relative to a one-particle-per-well reference:

\[
u_i=X_i-i,\qquad v_i=\frac{du_i}{d\tau},
\qquad \delta=\frac{a_0}{b}-1,\qquad
g=\frac{V_0}{Kb^2}.
\tag{2}
\]

The reduced Hamiltonian and potential are

\[
\mathcal H=\frac12\sum_i v_i^2+\mathcal U,
\]

\[
\mathcal U(\mathbf u;\delta,g)
=\sum_i\left\{\frac12(u_{i+1}-u_i-\delta)^2
+g[1-\cos(2\pi u_i)]\right\}.
\tag{3}
\]

The integer label \(i\) disappears from the cosine because the substrate has period one in \(X\). The array index remains a particle label. It is not a uniform spatial sample when the chain is distorted.

For conversion back to physical variables:

\[
x_i=b(i+u_i),\quad
\dot x_i=b\sqrt{K/m}\,v_i,\quad
E=Kb^2\mathcal H,\quad
\omega=\sqrt{K/m}\,\Omega.
\tag{4}
\]

No numerical value of \(K,b,\) or \(m\) is needed until a physical material mapping is introduced.

## 3. Twisted periodic boundary conditions

The periodic simulation cell contains \(N\) particles and spans \(M\) substrate periods:

\[
x_{i+N}=x_i+Mb,\qquad
u_{i+N}=u_i+j,\qquad j=M-N.
\tag{5}
\]

\(M\) is a positive integer; \(j\) is the signed winding charge relative to the \(1{:}1\) reference. \(N\) and \(M\) are distinct inputs.

In particular,

\[
u_N=u_0+j,\qquad u_{-1}=u_{N-1}-j.
\tag{6}
\]

For an arbitrary integer index \(r=qN+s\), with \(0\leq s<N\),

\[
u_r=u_s+qj.
\tag{7}
\]

Negative indices require floor division rather than truncation toward zero. The implementation's unwrapped accessor must reproduce Eq. (7) on both sides of the cell.

Velocities and infinitesimal displacements about a configuration obey ordinary periodic conditions:

\[
v_{i+N}=v_i,\qquad \eta_{i+N}=\eta_i.
\tag{8}
\]

The twist is a fixed coordinate offset, so its derivative with respect to a stored coordinate is zero. It is present in forces through the unwrapped neighbor coordinates but does not become an extra velocity or Hessian offset.

Useful definitions are

\[
L=Mb,\quad
w=\frac{M}{N}=1+\frac jN,\quad
\nu=\frac{N}{M}=\frac1w,\quad
\bar a=bw.
\tag{9}
\]

We use \(w\) for spacing ratio and \(\nu\) for particle filling. Reporting just “filling” without its definition would make reciprocal conventions easy to confuse.

For a dilute array containing only kinks or only antikinks, the net defect density is

\[
n_s^{\rm index}=\frac{|j|}{N},\qquad
\rho_s^{\rm physical}=\frac{|j|}{Mb}.
\tag{10}
\]

The first is per particle label; the second is per physical length. A state containing additional kink–antikink pairs can have more defects than \(|j|\), so winding alone does not count all local defects.

## 4. Energy reweighting and the equilibrium ensemble

Let \(d_i=u_{i+1}-u_i\), using the twisted neighbor at the cell edge. Telescoping gives

\[
\sum_i d_i=j.
\tag{11}
\]

Expanding the spring energy yields the exact identity

\[
\mathcal U(\mathbf u;\delta,g)
=\mathcal U(\mathbf u;0,g)-\delta j+\frac N2\delta^2.
\tag{12}
\]

Consequently, within a fixed \((N,M,g)\) sector:

1. The minimizing coordinates are independent of \(\delta\).
2. The forces and Hessian are independent of \(\delta\).
3. Changing \(\delta\) changes the sector's energy through known scalar terms.

If

\[
C_{N,j}(g)=\min_{\mathbf u\ {\rm in\ sector}\ j}
              \mathcal U(\mathbf u;0,g),
\tag{13}
\]

then

\[
\mathcal U^*_{N,j}(\delta,g)
=C_{N,j}(g)-\delta j+\frac N2\delta^2.
\tag{14}
\]

This identity is both an algorithmic shortcut and a code validation test. Relax each sector at \(\delta=0\), retain its best-found minimum, and compare the straight lines \(C_{N,j}-\delta j\). The common quadratic term can be restored after branch selection.

For \(j=0\), a chain at substrate minima has \(u_i=\ell\), where \(\ell\) is any integer. Its energy at general mismatch is \(N\delta^2/2\). The energy relative to this commensurate reference is

\[
\mathcal U_{\rm rel}
=\sum_i\left\{\frac12d_i^2+
g[1-\cos(2\pi u_i)]\right\}-\delta j.
\tag{15}
\]

Evaluating Eq. (15) directly avoids subtracting two extensive, nearly equal totals when measuring a small defect energy.

The CI study permits the mean spacing to respond: \(N\) is fixed during a sector comparison, while different integer \(M\) values give different cell lengths. Holding both \(N\) and \(M\) fixed fixes \(w\) and cannot reveal an equilibrium spacing onset by scanning \(\delta\) alone.

The thermodynamic energy per particle, where that limit exists, is

\[
e(\delta)=\frac{\delta^2}{2}
 +\min_s[c(s)-\delta s],\qquad s=j/N.
\tag{16}
\]

This is a choice of mechanical/topological ensemble. Its conclusions should not be transferred without analysis to a fixed-length chain, a chain with a fixed number of defects, or a thermally activated loading experiment.

## 5. Forces and signs

Differentiating Eq. (3) gives

\[
\frac{\partial\mathcal U}{\partial u_i}
=2u_i-u_{i-1}-u_{i+1}+2\pi g\sin(2\pi u_i).
\tag{17}
\]

The reduced mechanical force is the negative gradient:

\[
F_i=u_{i+1}-2u_i+u_{i-1}
-2\pi g\sin(2\pi u_i).
\tag{18}
\]

The terms proportional to \(\delta\) cancel. Hamilton's equations are

\[
\frac{du_i}{d\tau}=v_i,\qquad
\frac{dv_i}{d\tau}=F_i.
\tag{19}
\]

The spring force is a discrete Laplacian with a positive coefficient in the equation of motion. Near a substrate minimum, the substrate contributes \(-4\pi^2g\,u_i\), a restoring force.

For \(g=0\), internal spring forces sum to zero. For \(g>0\), the substrate generally exerts a net force, so particle momentum is not conserved. For a time-independent substrate and conservative integration target, total energy is conserved by the exact dynamics.

## 6. Hessian and normal modes

The Hessian is the derivative of the gradient:

\[
(\mathsf H\boldsymbol\eta)_i
=2\eta_i-\eta_{i-1}-\eta_{i+1}
+4\pi^2g\cos(2\pi u_i)\eta_i.
\tag{20}
\]

For \(N\geq3\), its matrix is cyclic tridiagonal, with diagonal
\(2+4\pi^2g\cos(2\pi u_i)\) and neighbor entries \(-1\). When \(N=2\), the two neighbor contributions coincide and must add to \(-2\). Formally, for \(N=1\) the spring contributions cancel entirely; the current implementation deliberately requires \(N\geq2\). The two-particle test checks accumulation rather than overwriting matrix entries.

An independent expression is the quadratic form

\[
\boldsymbol\eta^T\mathsf H\boldsymbol\eta
=\sum_i(\eta_{i+1}-\eta_i)^2
+4\pi^2g\sum_i\cos(2\pi u_i)\eta_i^2.
\tag{21}
\]

At an equilibrium \(\mathbf u^*\), infinitesimal motion satisfies

\[
\ddot{\boldsymbol\eta}=-\mathsf H\boldsymbol\eta,\qquad
\mathsf H\mathbf e_s=\lambda_s\mathbf e_s,\qquad
\lambda_s=\Omega_s^2.
\tag{22}
\]

For physical equal masses, \(\omega_s^2=(K/m)\lambda_s\). A significantly negative \(\lambda_s\) identifies an unstable stationary configuration, rather than an oscillation with a real frequency.

A small force residual establishes approximate stationarity. It does not establish a minimum. Stability requires examining the Hessian and, for the lowest-energy claim, comparing independent minima.

For \(g>0\), a uniform continuous shift of all \(u_i\) is generally not an exact symmetry. Fixing one particle or repeatedly subtracting the average displacement would constrain the collective sliding degree of freedom. Neither operation belongs in the equilibrium or phason calculation.

## 7. Exact linear benchmarks

For \(g=0\), a uniformly strained equilibrium in any winding sector has
\(u_i=ji/N+\phi\). Periodic perturbations with particle-index phase
\(p=2\pi\ell/N\) have

\[
\Omega^2(p)=4\sin^2(p/2).
\tag{23}
\]

For the \(1{:}1\) state at substrate minima,

\[
\Omega^2(p)=4\sin^2(p/2)+4\pi^2g.
\tag{24}
\]

In particular, the uniform mode has gap \(\Omega_0=2\pi\sqrt g\). These formulas check the curvature and sign of the substrate, periodic bonds, and frequency normalization.

The variable \(p\) in Eqs. (23)–(24) is phase advance per particle label. For a uniform chain with mean reduced spacing \(w\), the corresponding real-space wavevector is \(\kappa=p/w\), up to reciprocal-lattice aliases. In the distorted chain, a single \(p\) need not describe an eigenmode.

## 8. Continuum soliton benchmark

For a configuration varying slowly over many particle labels, replace \(i\) by a continuous variable \(s\). At zero mismatch,

\[
\mathcal U_{\rm cont}=\int ds\,
 \left[\frac12(\partial_su)^2+g(1-\cos2\pi u)\right].
\tag{25}
\]

Its static equation is

\[
\partial_s^2u=2\pi g\sin(2\pi u).
\tag{26}
\]

The kink connecting \(u=0\) to \(u=1\) is

\[
u_{\rm k}(s)=\frac2\pi
 \tan^{-1}\exp[(s-s_0)/\xi],
\qquad \xi=\frac{1}{2\pi\sqrt g}.
\tag{27}
\]

The width \(\xi\) is measured in particle-index spacings. Near the \(1{:}1\) reference its physical width is approximately \(b\xi\). For an antikink, reverse the sign of the topological change. Integer offsets of \(u\) leave the substrate energy invariant.

The profile satisfies

\[
\frac12(\partial_su)^2=g(1-\cos2\pi u),\qquad
\partial_su=2\sqrt g\,{\rm sech}[(s-s_0)/\xi].
\tag{28}
\]

Integrating the energy density gives

\[
E_{\rm s}^{\rm cont}=8g\xi=\frac{4\sqrt g}{\pi}.
\tag{29}
\]

For one positive kink, the mismatch changes the reference-relative energy by \(-\delta\). The isolated-kink threshold benchmark is therefore

\[
\delta_c^{\rm cont}=E_{\rm s}^{\rm cont}
=\frac{4\sqrt g}{\pi}.
\tag{30}
\]

For negative mismatch the corresponding defect is an antikink. The continuum expressions are useful only when \(\xi\gg1\) and the cell is much longer than the defect width. A short periodic cell represents an interacting array of defects, not an isolated kink. At fixed \(g\), increasing \(N\) reduces image interactions but does not remove lattice discreteness.

The first pilot compares measured discrete profiles and energies to Eqs. (27)–(29). It does not use Eq. (30) as a fitted discrete transition threshold or as proof of transition order.

In the dilute classical continuum picture, exponentially weak repulsion between like kinks gives an inverse-logarithmic density onset, with logarithmic corrections. A schematic constrained energy is

\[
c(s)\simeq E_{\rm s}s+A s\,e^{-1/(\xi s)},\qquad s>0.
\tag{31}
\]

Minimizing \(c(s)-\delta s\) produces a density vanishing approximately as
\(1/[\xi\log({\rm scale}/(\delta-\delta_c))]\), rather than an assumed power law. This is a hypothesis to test in the appropriate discrete weak-pinning regime. It is not the same asymptotic result as a quantum or thermal problem. A primary discussion distinguishing classical and quantum onsets is listed in [REFERENCES.md](REFERENCES.md).

## 9. Static and dynamic density spectra

For reduced real-space wavevector \(\kappa\),

\[
\rho(\kappa)=\sum_i e^{-i\kappa X_i},\qquad
S(\kappa)=\frac1N|\rho(\kappa)|^2.
\tag{32}
\]

This convention gives \(S(0)=N\). It includes the forward peak and the elastic density pattern. Periodic-cell reciprocal points are \(\kappa_\ell=2\pi\ell/M\). Direct sums can be evaluated at other wavevectors, but their finite-window interpretation must be recorded.

For a regular, dilute soliton array with mean physical separation \(L_s\), a satellite scale is

\[
\Delta k_{\rm sat}\simeq \frac{2\pi}{L_s}
=2\pi\rho_s^{\rm physical}.
\tag{33}
\]

Particle-index FFTs and density FFTs answer different questions. The spatial FFT must use a density field on a uniform spatial grid. Direct evaluation of Eq. (32) supplies the reference before introducing density assignment and its associated smoothing.

For a normalized harmonic eigenvector \(\mathbf e_s\), the density response to a small mode amplitude is

\[
\delta\rho_s(\kappa)
=-i\kappa Q_s\sum_i e^{-i\kappa X_i^*}e_{s,i}.
\tag{34}
\]

The squared projection supplies the mode's visibility in a density spectrum. A mode can exist while having weak weight at a selected wavevector.

Dynamic spectra use the time series
\(\delta\rho(\kappa,\tau)=\rho(\kappa,\tau)-\overline{\rho(\kappa)}\).
The mean is retained separately as the elastic signal. Around a structural peak \(G\), a resolved collective branch may be tested against

\[
\Omega^2(q)\simeq\Delta^2+c_{\rm ph}^2q^2+\cdots,\qquad q=\kappa-G.
\tag{35}
\]

The dispersion alone does not name the mode. Phason identification also requires displacement patterns that shift the modulation collectively, the correct bulk character, and convergence toward the intended incommensurate limit. Those tests are specified in [RESEARCH_PROTOCOL.md](RESEARCH_PROTOCOL.md).
