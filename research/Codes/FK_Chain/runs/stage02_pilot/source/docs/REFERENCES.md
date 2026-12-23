# References and their role in this project

The model equations and their reduced-unit derivations are given explicitly in [THEORY.md](THEORY.md). The sources below provide relevant physical context or document numerical methods and libraries. They are not substitutes for the project's own convergence data. Links and bibliographic details were checked on 2026-10-17.

## Classical onset and the distinction from quantum behavior

M. Gulácsi and K. S. Bedell, “Theory of Metal Insulator Transition in Strongly Correlated Electron Systems,” Los Alamos report/conference contribution (1994), available through [OSTI, document 10157032](https://www.osti.gov/servlets/purl/10157032).

The report's discussion of the classical sine-Gordon limit connects a soliton-entry threshold to the single-soliton energy and describes a logarithmic density onset from exponentially weak soliton interactions. It distinguishes this result from the square-root onset in the quantum problem. This supports testing a classical inverse-logarithmic benchmark; it does not establish the discrete chain's measured critical law.

## Pinning and a phason gap in incommensurate structures

O. Cépas and P. Quémerais, “Aubry transition with small distortions,” Physical Review E 110, 044206 (2024). [Journal DOI](https://doi.org/10.1103/PhysRevE.110.044206); [author preprint, arXiv:2405.01878v2](https://arxiv.org/abs/2405.01878v2).

The work shows that incommensurate structures can become pinned and develop a phason gap. Its modified substrate potential is a different model from the initial sinusoidal substrate here. Its role is to motivate a regime-specific phason claim and a separation between incommensurability and unpinned sliding.

## Limited-memory quasi-Newton minimization

D. C. Liu and J. Nocedal, “On the limited memory BFGS method for large scale optimization,” Mathematical Programming 45, 503–528 (1989). [Publisher page and DOI](https://link.springer.com/article/10.1007/BF01589116).

This is a primary reference for L-BFGS. The project uses its own documented implementation and finite-precision safeguards. Convergence guarantees for convex problems must not be read as proof of a global solution for the nonconvex FK energy.

## Symmetric eigensolvers

LAPACK Users' Guide, “Eigenvalue Problems.” [Official Netlib documentation](https://www.netlib.org/lapack/lug/node70.html).

This describes standard symmetric eigenvalue procedures and the reduction/solution/backtransformation structure. Actual solver and version must be recorded per run; Stage 01 C checks use direct Hessian action on known vectors, rather than a general LAPACK eigensolver.

NumPy documentation, “numpy.linalg.eigvalsh.” [Official API reference](https://numpy.org/doc/stable/reference/generated/numpy.linalg.eigvalsh.html).

The independent Python pilot-stability analysis uses this symmetric/Hermitian eigenvalue-only interface. The installed NumPy version belongs in provenance; the online manual's current version is not evidence of the version used in a run.

## Fourier transform conventions

FFTW manual, “What FFTW Really Computes.” [Official transform definitions](https://www.fftw.org/fftw3_doc/What-FFTW-Really-Computes.html).

This documents transform sign and normalization conventions. The initial direct point-particle density sum does not require FFTW. Any later FFT implementation must name the actual library and explicitly state its transform normalization, sampling, and window-power convention.

## Publication citation notes

The paper should cite the actual numerical libraries used in its completed runs and the primary physical literature for the final claims. This initial list is a verified starting bibliography, not a complete review of FK, commensurate–incommensurate, or smectic-polymer literature.

The user's manuscript supplies hypotheses to test. Its equations should be cited by manuscript version when final comparisons to Eqs. (22)–(24) are made, since an amended manuscript could renumber or change them.
