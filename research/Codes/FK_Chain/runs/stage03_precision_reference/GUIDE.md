# Arbitrary-precision interaction reference: figure and methods guide

This is a separate diagnostic of stationary branches of the discrete FK model.
It preserves the production C library and its uncertainty-qualified equilibrium
selection. The main transition analysis remains the appropriate source for
which winding sector wins. These calculations answer a narrower question:
can positive finite-period interaction differences remain present after the
differences become smaller than ordinary double-precision energy resolution?

## Model, restrictions, and independent parameter convention

Each cell has an even number p of particles, winding j=1, and twisted continuation
u[n+p]=u[n]+1. The bond-centered reflection u[p-1-i]=1-u[i] is an explicit
restriction. Only the first half is solved, while all p force equations are
checked after reconstructing the full cell. Reflection removes the continuous
translation direction from the Newton solve. It does not prove stability against
all unrestricted perturbations. A separate full float64 Hessian screen therefore
retains positive-curvature and soft/unresolved classifications; soft/unresolved
does not mean an exact zero eigenvalue or a gapless phason.

The MP problem uses the nominal decimal couplings 0.0001, 0.001 and 0.01. The
exact represented binary64 values used by ordinary C calculations differ very
slightly. Both conventions are recorded. Every interaction subtraction compares
MP energies at one identical nominal decimal coupling. No production C energy
is subtracted from an MP energy, and these MP values do not silently replace C
sector energies.

## Stationary equations and Newton algorithm

Let h=p/2. For i=0 the reduced gradient is
3*u[0]-u[1]+2*pi*g*sin(2*pi*u[0]); interior entries have elastic part
2*u[i]-u[i-1]-u[i+1]; the last entry has elastic part
3*u[h-1]-u[h-2]-1. The diagonal Jacobian is 3+4*pi^2*g*cos(2*pi*u) at the
endpoints and 2+4*pi^2*g*cos(2*pi*u) inside, with off-diagonal entries -1.
These equations are half the gradient of the full reflection-restricted energy.
A tridiagonal Thomas solve gives the Newton step with O(p) storage. Backtracking
requires decreasing force norm and nonincreasing energy up to an explicitly
precision-scaled summation slack. The continuum kink is only an initial guess;
the final equations and energies are fully discrete.

Each cell is solved independently at d and 2*d decimal digits from the analytic
seed. The maximum full-chain force must be below 10^[-(d-20)], allowing only a
small explicitly recorded rounding slack. All coordinates, iterations, accepted
steps, energies, force residuals and symmetry checks are saved for both solves.
Precision doubling checks numerical convergence of the stationary branch. It
does not certify a global minimum or enumerate branches excluded by reflection.

## Reference and numerical allowance

For each coupling, the reference period is twice the largest plotted period.
The plotted excess is Y=E[p,1]-E[reference,1]. The reference energy is finite-size,
not an asserted exact infinite-system soliton energy. Periodic images still
exist in the reference; the larger cell strongly suppresses them in the dilute
regime but does not remove them as an identity.

A cell allowance is its absolute energy change between d and 2*d digits plus
64*p*eps_d*max(1,|E|). The interaction allowance adds the two cell allowances.
This is a conservative empirical precision diagnostic, not a mathematically
certified interval or an allowance for unseen minima. Positive excess is labeled
resolved only if it exceeds 100 times this allowance. The displayed excesses
must not be rounded to equal energies just because a conventional decimal
format cannot show their difference.

## Panel A: logarithmic interaction excess

The horizontal coordinate is the cell period divided by the independent exact
discrete tail reference xi=[acosh(1+2*pi^2*g)]^-1. The vertical coordinate is
log10(Y). A value -100 means positive excess 10^-100, not zero. Logs are evaluated
in arbitrary precision before conversion to plotting floats, preventing
underflow of tiny values. Different coupling colors retain the actual computed
energies. Dashed lines have the fixed decay exponent -p/xi, anchored at the most
isolated resolved point with p/xi>=8. Neither a slope nor an exponent is fitted
to obtain these lines. Agreement tests the exponential-interaction benchmark;
shorter periods can show overlap corrections.

## Panel B: numerical significance

The vertical coordinate is log10[Y/(100*allowance)]. Values above zero pass the
stated resolution screen. This is a deterministic precision margin, not a
statistical significance or confidence level. It separates a small physical
number from a number that is numerically unresolved at the precision used.

## Panel C: exponential rescaling

Adding p/xi to ln(Y) removes the leading exponential decay. A nearly constant
curve supports an approximately constant prefactor over that displayed range.
Deviation at less isolated periods can be a finite-overlap correction; the
reference itself remains finite. This panel does not establish a universal
critical exponent, a thermodynamic phase diagram, or a phason gap.

## Panel D: precision change and allowance

Solid traces show |E[d digits]-E[2*d digits]| for each plotted cell. Dashed traces
show the interaction allowance, which also includes the larger reference and
the conservative arithmetic scale. These quantities should remain far below
the interaction excess in panel A for a resolved sign. Different couplings use
different decimal precisions, so their numerical floors are deliberately
different. The panel compares computations, not repeated physical experiments.

## Why apparent insertion ties can occur

The production equilibrium branches have B_j=C_j-delta*j. Repeated arrays of
well-separated defects can have an interaction excess exponentially small in
their separation. Ordinary precision can then represent several C_j values as
effectively linear in j, leaving their insertion crossings numerically tied.
An observed finite-size cluster of nearly equal insertion mismatches can reflect
this numerical resolution limit. It is not by itself a first-order transition.
This diagnostic exhibits one explicit branch on which positive repulsion can be
resolved beyond ordinary precision. It does not establish that the branch is
the globally selected large-cell state in every sector.

Optional repeated-array rows use C[N,j]=j*E[p,1] when N=j*p. This is explicit
periodic repetition of one stationary cell, with physical length (N+j)*b.
Those rows are restricted rational-array diagnostics. They have not been
independently minimized with every large-cell degree of freedom and cannot
exclude states that break the imposed repetition.

## Files and reproduction

config.json records every period, coupling, precision and requested Hessian
backend. requirements-precision.txt records mpmath. source/ archives the exact
module and tests. cells/ contains all decimal coordinates and solver histories
at both precisions plus separate full float64 Hessian modes when requested.
precision_reference.json contains reference differences, budgets, checks,
restricted repetitions and artifact hashes. figures/ contains this figure as
PNG, PDF and SVG. PRECISION_REFERENCE_REPORT.pdf combines the explanation,
numeric table and figure. This guide is the accompanying text source.

Re-run the independent campaign in a new empty output directory; existing
outputs are rejected. Rendering the report reads the saved reference JSON and
does not call the stationary solver. The production library is never rewritten.
