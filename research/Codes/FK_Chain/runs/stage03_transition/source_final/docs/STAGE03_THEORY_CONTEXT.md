# Stage 3: theoretical context and the meaning of the numerical evidence

Prepared 21 October 2026. This note concerns the classical, zero-temperature,
nearest-neighbor harmonic Frenkel–Kontorova model implemented in this project.
It distinguishes an established mathematical constraint on that model, our
application of that constraint, and finite-precision numerical observations.
It does not establish a transition order for an experimental smectic material
or for a model with additional interactions or thermal fluctuations.

## Exact connection to the minimizing-action formulation

Write the dimensionless physical particle coordinate as
\(z_n=x_n/b=n+u_n\). The imposed winding gives
\(z_{n+N}=z_n+N+j\), with mean spacing \(w=1+j/N=1+s\).
The simulated energy is

\[
U_\delta=\sum_n\left\{
\frac12[z_{n+1}-z_n-(1+\delta)]^2
+g[1-\cos(2\pi z_n)]\right\}.
\]

Choose the generating function

\[
h(z,z')=\frac12(z'-z)^2-g\cos(2\pi z).
\]

Its mixed second derivative is \(\partial_z\partial_{z'}h=-1\),
the strict twist condition. The stationary Euler equation is
\(z_{n+1}-2z_n+z_{n-1}=2\pi g\sin(2\pi z_n)\).
Its iteration advances the **particle index**, not physical time.

Let \(\beta(w)\) be the infinite-chain minimum average of \(h\) at
mean spacing \(w\). Expanding the spring square gives the model mapping

\[
c(s)=\beta(1+s)-(1+s)+\frac12+g,
\qquad
e(\delta)=\min_s\left[c(s)-\delta s+\frac{\delta^2}{2}\right].
\]

Here \(c(s)\) is the thermodynamic zero-mismatch energy per particle;
it is distinct from any one finite-chain estimate \(C_{N,j}/N\).
Define the convex conjugate
\(\alpha(p)=\sup_w[pw-\beta(w)]\). Then

\[
e(\delta)=\frac12(1+\delta)^2+g-\alpha(1+\delta).
\]

The symbol \(p\) labels the conjugate control variable and avoids confusing it
with the function \(c(s)\). Near the investigated commensurate state the
selected spacing is positive, as required by the physical chain.

## What established convexity implies for this model

Carminati, Marmi, Sauzin and Sorrentino summarize strict convexity of
\(\beta\), the conjugate definition of \(\alpha\), and the equality condition
\(p\in\partial\beta(w)\Leftrightarrow w\in\partial\alpha(p)\).
These are general twist-map facts in their Section 2; our use does not require
their later small-perturbation theorem about complex extensions.
[Primary source, PDF pages 1 and 6](https://arxiv.org/pdf/2003.01402).

The following deductions apply those facts to the energy above. Strict
convexity makes the maximizing spacing unique. The quadratic spring growth
prevents maximizers from escaping to infinity at finite \(p\), so the selected
spacing varies continuously with \(p\). Therefore

\[
w(p)=\alpha'(p),\qquad s(\delta)=w(1+\delta)-1,
\qquad e'(\delta)=\delta-s(\delta)
\]

are single-valued, and \(s\) and \(e'\) are continuous. Thus a finite
thermodynamic density jump is excluded for this particular equilibrium model.
A corner of \(\beta\) can still produce an interval of controls selecting one
rational spacing: a commensurate plateau is compatible with continuous
entrance and exit. Finite rings can nevertheless switch by integer winding
steps.

At the upper edge of the \(w=1\) plateau the control reaches
\(\delta_c=\beta'_+(1)-1=c'_+(0)\), where the plus sign denotes a
one-sided derivative. In the dilute-defect description this is the isolated
positive-soliton cost \(E_s\). Finite-library estimates
\(\min_{j>0}(C_{N,j}-C_{N,0})/j\) approximate that entry condition;
their nominal minimizing integer need not be uniquely resolved.

This conclusion is a theoretical application, not a numerical discovery.
The simulations test its realization, solver reliability, finite-size effects,
and the experimentally accessible shape of the response. Continuity alone
does not determine an ordinary critical exponent, differentiability of higher
energy derivatives, a thermal universality class, or a phason gap.

## Why the commensurate Hessian need not soften at soliton entry

For the locked state \(u_n=0\), the reduced harmonic spectrum is

\[
\Omega^2(q)=4\sin^2(q/2)+4\pi^2g.
\]

At fixed positive \(g\), its minimum is \(4\pi^2g\), independently of mismatch.
For every fixed winding the exact energy relation is
\(E_{N,j}(\delta)=C_{N,j}-\delta j+N\delta^2/2\).
The mismatch term does not alter the fixed-sector force or Hessian.

Soliton entry instead compares distinct nonlinear winding sectors. An existing
stationary configuration can retain positive local curvature when a different
sector becomes favorable. The commensurate harmonic gap is consequently not
the soliton insertion cost. Likewise, an oscillation localized around an
existing soliton is not by itself a bulk incommensurate phason. The later
wavevector-resolved spectral study addresses that separate question.

## Dilute classical benchmark and its inverse logarithm

Gulácsi and Bedell distinguish the dilute classical sine-Gordon limit, with
exponential soliton repulsion and inverse-logarithmic onset, from the quantum
case displaying square-root density onset. We use that distinction only as
context for a classical static benchmark; it is not a transfer of an electronic
model's parameters or universality claim to our chain.
[Primary source, section “The Pokrovsky–Talapov transition”](https://www.osti.gov/servlets/purl/10157032).

Our benchmark calculation assumes a positive interaction amplitude \(A\), an
isolated soliton energy \(E_s\), and a tail length \(\xi\) in particle-index
units:

\[
c(s)\simeq E_s s+A s\exp[-1/(\xi s)],\qquad s>0.
\]

Minimizing \(c(s)-\delta s\) gives, with \(x=1/(\xi s)\),

\[
\delta-E_s=A(1+x)e^{-x}.
\]

If \(\ell=\log[A/(\delta-E_s)]\) is large, then
\(x-\log(1+x)=\ell\), hence

\[
x=\ell+\log\ell+o(\log\ell),\qquad
s\simeq\frac{1}{\xi[\ell+\log\ell+\cdots]}.
\]

This is a continuous onset with a logarithmic correction, not an assumed
\((\delta-\delta_c)^a\) law. Fitting resolved interaction energies tests the
benchmark over an explicit finite density window. Such a fit neither proves
the asymptotic law nor supplies independent statistical samples. Exact finite
branch crossings use differences of \(C_{N,j}\); the continuum derivative above
is a separate comparison.

For the locked discrete chain the linear static tail satisfies
\(\xi^{-1}=\operatorname{acosh}(1+2\pi^2g)\). Its use in the benchmark is a
model-specific tail calculation. The mean soliton separation \(1/s\) can
diverge while this local tail length remains finite. Physical mean separation
is \(b(N+j)/j=b(1+s)/s\); neither spacing is automatically a thermal
correlation length.

## Precision limits and the interpretation of first-entry steps

The same benchmark gives the finite-ring interaction excess

\[
\Delta C_{N,j}=C_{N,j}-jE_s
\simeq jA\exp[-N/(\xi j)].
\]

A positive excess is resolved only when it exceeds the combined numerical and
isolated-reference allowance, approximately
\(\varepsilon_{N,j}+j\varepsilon_s\), by a declared factor \(\kappa\).
Thus, with \(\varepsilon_{\rm per}=\varepsilon_{N,j}/j+\varepsilon_s\),

\[
s\gtrsim\frac{1}{\xi\log[A/(\kappa\varepsilon_{\rm per})]}
\]

is an implicit resolution requirement when the logarithm is positive.
If the per-defect allowance approaches a fixed floor, increasing \(N\) alone
does not remove this limiting resolvable density. This is numerical resolution,
not a physical nonzero onset density or evidence of a first-order jump.

Consequently the report must show budget-allowed lower and upper density
envelopes and ambiguous first-entry sectors, alongside nominal \(1/N\) winding
steps. Allowances are empirical and conditional on the known candidate
library; they do not bound an undiscovered lower minimum. Pairwise crossing
allowances also do not replace all-sector competition when several branches
overlap. The strongest defensible numerical statement must respect those
limitations even when the model's separate theoretical continuity result is
available.
