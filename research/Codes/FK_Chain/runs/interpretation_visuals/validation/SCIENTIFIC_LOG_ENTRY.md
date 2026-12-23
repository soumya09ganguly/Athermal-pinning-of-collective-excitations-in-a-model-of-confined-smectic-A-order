## 2026-10-26 — Physics interpretation and actual-motion visual supplement

Added a mathematical companion explaining why equilibria, the Hessian, Bloch
wavevectors, lowest eigenvectors, translation-subspace overlaps and density
structure factors are needed. Genuine amsmath/amssymb/mathrsfs LaTeX, editable
source and six PNG/PDF/SVG figures accompany MP4/GIF movies in the style of
the user's three supplied substrate/particle/layer reference images.

Fourteen actual conservative velocity-Verlet trajectories reuse the unchanged
C FK driver at N643,j5 and g=1e-4,.0023713737,.01. Matched initial core speed
.003 produces about12 periods of weak-coupling translation and bounded strong-
coupling oscillations within.1773 periods over4000 reduced time units. The
intermediate finite-gap case also runs after this finite kick. Smaller strong-
coupling kicks approach the Hessian frequency, with a zero-amplitude frequency
extrapolation agreeing within.0061%. Equal initial core speed does not mean
equal injected energy. This is finite-kick motion, not a measured zero-force
depinning threshold or proof of an exactly vanishing thermodynamic gap.

All14 software tests,50 motion checks,2 saved-data static overlap checks,
547 independent saved-array audit checks and300 reproduction comparisons pass.
A fresh full replay reproduces56 initial/raw files byte-for-byte and all
physical arrays exactly; eight auxiliary phase projections differ below8.9e-15
because a copied real view changes BLAS summation layout. These overlapping
inventories are not independent physical replications. The earlier projection-
weight metadata correction and checkpoints are preserved; raw motion is unchanged.

The green potential is displayed as U/g, red markers project actual scalar
positions, and no director field or displacement magnification is inferred.
Source-frame maps, source/data hashes and separate research preservation retain
reproducibility. See PHASON_INTERPRETATION_START_HERE.md and the new report under
runs/interpretation_visuals. Original Stage04 and prior frozen collections remain
unchanged. Lifetime, finite-temperature and critical-window scaling remain paused.
