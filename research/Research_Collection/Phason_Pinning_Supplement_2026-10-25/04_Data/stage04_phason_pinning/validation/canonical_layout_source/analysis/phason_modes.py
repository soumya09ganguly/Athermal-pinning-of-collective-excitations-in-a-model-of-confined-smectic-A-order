"""Signed harmonic Bloch modes for a fixed-winding FK equilibrium.

Coordinates obey u[n+N]=u[n]+j. Small displacements obey
eta[n+N]=exp(1j*theta)*eta[n], theta=q*L, L=N+j (substrate period b=1).
The complex Hermitian cycle is permuted to bandwidth two and solved by
SciPy/LAPACK's selected banded eigensolver. No dense matrix is needed by
``solve_bloch``. LAPACK may allocate O(N**2) workspace for eigenvectors.

No eigenvalue clipping, absolute-value frequency conversion, or assertion of
gaplessness is made. Diagnostics test represented-input eigenpairs; they are
not an equilibrium-error bound. The collective phase tangent is a diagnostic
proxy, not a proof of phason identity or an exact zero mode.
"""
from __future__ import annotations

import time

import numpy as np
from scipy.linalg import eig_banded


def _state(u, j, g):
    u = np.asarray(u, dtype=float)
    if u.ndim != 1 or len(u) < 2 or not np.all(np.isfinite(u)):
        raise ValueError("u must be a finite 1D array with N >= 2")
    if isinstance(j, (bool, np.bool_)) or not isinstance(j, (int, np.integer)):
        raise ValueError("j must be an integer")
    if len(u) + int(j) <= 0:
        raise ValueError("L=N+j must be positive")
    if not np.isscalar(g) or not np.isfinite(g) or g < 0:
        raise ValueError("g must be finite and nonnegative")
    return u, int(j), float(g)


def _phase(theta):
    if not np.isscalar(theta) or not np.isfinite(theta):
        raise ValueError("theta must be a finite scalar")
    return float(theta)


def curvature(u, g):
    """Substrate curvature, reducing represented u before trig evaluation."""
    return 4*np.pi**2*g*np.cos(2*np.pi*(u-np.rint(u)))


def cycle_order(n):
    """0,1,N-1,2,N-2,... makes each physical cycle edge span at most two."""
    if isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)) or n < 2:
        raise ValueError("n must be an integer >= 2")
    result = [0]
    lo, hi = 1, n-1
    while lo <= hi:
        result.append(lo)
        lo += 1
        if lo <= hi:
            result.append(hi)
            hi -= 1
    return np.asarray(result, dtype=int)


def apply_bloch(u, j, g, theta, vectors):
    """Independent O(N*k) operator, including both springs at N=2."""
    u, _, g = _state(u, j, g)
    theta = _phase(theta)
    v = np.asarray(vectors, dtype=complex)
    if v.ndim not in (1, 2) or v.shape[0] != len(u) or not np.all(np.isfinite(v)):
        raise ValueError("vectors must be finite, shape (N,) or (N,k)")
    left, right = np.roll(v, 1, axis=0), np.roll(v, -1, axis=0)
    left[0] *= np.exp(-1j*theta)
    right[-1] *= np.exp(1j*theta)
    diagonal = 2 + curvature(u, g)
    if v.ndim == 2:
        diagonal = diagonal[:, None]
    return diagonal*v-left-right


def dense_bloch(u, j, g, theta):
    """Reference assembly, using each spring once; useful for small controls."""
    u, _, g = _state(u, j, g)
    theta = _phase(theta)
    n = len(u)
    h = np.diag(curvature(u, g)).astype(complex)
    for a in range(n):
        b = (a+1) % n
        phase = np.exp(1j*theta) if a == n-1 else 1.0
        h[a, a] += 1
        h[b, b] += 1
        h[a, b] -= phase
        h[b, a] -= np.conj(phase)
    return h


def banded_bloch(u, j, g, theta):
    """Return lower-band storage and permutation for complex Hermitian H.

    SciPy stores ab[a-b,b]=H[a,b] for a>=b. N=2 has two physical springs;
    their contributions are accumulated, rather than overwritten.
    """
    u, _, g = _state(u, j, g)
    theta = _phase(theta)
    n = len(u)
    order = cycle_order(n)
    inverse = np.empty(n, dtype=int)
    inverse[order] = np.arange(n)
    ab = np.zeros((min(3, n), n), dtype=complex, order="F")
    ab[0] = 2 + curvature(u, g)[order]
    for original_a in range(n):
        original_b = (original_a+1) % n
        a, b = inverse[original_a], inverse[original_b]
        hab = -np.exp(1j*theta) if original_a == n-1 else -1.0
        if a >= b:
            ab[a-b, b] += hab
        else:
            ab[b-a, a] += np.conj(hab)
    return ab, order


def solve_bloch(u, j, g, theta, k=12, *, guard=0):
    """Lowest *signed* eigenpairs, q=theta/L, residuals and timings.

    Eigenvectors in columns retain the boundary-only Bloch gauge specified in
    this module. ``guard`` additional eigenpairs can keep cut degeneracies
    available to downstream subspace comparisons. All computed pairs are
    returned; ``requested_k`` records the requested principal count.
    """
    start = time.perf_counter()
    u, j, g = _state(u, j, g)
    theta = _phase(theta)
    for name, value, minimum in (("k", k, 1), ("guard", guard, 0)):
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
            raise ValueError(f"{name} must be an integer >= {minimum}")
    n = len(u)
    count = min(n, int(k)+int(guard))
    ab, order = banded_bloch(u, j, g, theta)
    assembly_s = time.perf_counter()-start
    eig_start = time.perf_counter()
    values, permuted = eig_banded(ab, lower=True, eigvals_only=False,
                                  select="i", select_range=(0, count-1),
                                  overwrite_a_band=True, check_finite=False)
    vectors = np.empty_like(permuted)
    vectors[order] = permuted
    eigen_s = time.perf_counter()-eig_start
    residuals = np.linalg.norm(apply_bloch(u, j, g, theta, vectors)-vectors*values, axis=0)
    orthogonality = np.linalg.norm(vectors.conj().T@vectors-np.eye(count), ord=np.inf)
    operator_norm_bound = 4+float(np.max(np.abs(curvature(u, g))))
    return {"eigenvalues": values, "eigenvectors": vectors,
            "residuals": residuals, "orthogonality_error": float(orthogonality),
            "operator_norm_bound": operator_norm_bound,
            "relative_residuals": residuals/operator_norm_bound,
            "theta": theta, "q": theta/(n+j), "L": n+j,
            "requested_k": min(n, int(k)), "computed_k": count,
            "backend": "complex_hermitian_cycle_banded_cpu",
            "assembly_s": assembly_s, "eigensolve_s": eigen_s,
            "total_s": time.perf_counter()-start}


def _profile_derivative(u, j):
    """Unnormalized -du/dn using the imposed unwrapped winding."""
    forward = np.roll(u, -1).astype(np.longdouble)
    backward = np.roll(u, 1).astype(np.longdouble)
    forward[-1] = np.longdouble(u[0])+j
    backward[0] = np.longdouble(u[-1])-j
    return -np.asarray((forward-backward)/2, dtype=float)


def phase_tangent(u, j, theta=0.0):
    """Centered unwrapped profile derivative with a smooth Bloch envelope.

    A continuum kink shifted in particle-index space has displacement
    proportional to -du/dn. Discreteness and shape relaxation make this only a
    character proxy; it is not asserted to be an exact derivative of a family
    of equilibria. The returned tangent has unit norm, or is all zero.
    """
    u, j, _ = _state(u, j, 0.0)
    theta = _phase(theta)
    tangent = _profile_derivative(u, j)
    tangent = tangent*np.exp(1j*theta*np.arange(len(u))/len(u))
    norm = np.linalg.norm(tangent)
    return tangent/norm if norm else tangent


def mode_character(u, j, vectors, theta=0.0):
    """Normalized phase-tangent overlap and spatial participation per mode."""
    u, j, _ = _state(u, j, 0.0)
    vectors = np.asarray(vectors, dtype=complex)
    if vectors.ndim == 1:
        vectors = vectors[:, None]
    if vectors.ndim != 2 or vectors.shape[0] != len(u) or not np.all(np.isfinite(vectors)):
        raise ValueError("vectors must be finite with shape (N,k)")
    weights = np.abs(vectors)**2
    norms = np.sum(weights, axis=0)
    if np.any(norms <= 0):
        raise ValueError("zero vectors have no mode character")
    tangent = phase_tangent(u, j, theta)
    return {"phase_tangent_overlap": np.abs(tangent.conj()@vectors)**2/norms,
            "participation_fraction": norms**2/(len(u)*np.sum(weights**2, axis=0)),
            "phase_tangent_norm": float(np.linalg.norm(tangent))}


def subspace_overlap(target, vectors):
    """Projection weight invariant to rotations within a degenerate subspace.

    The vector columns need not be exactly orthonormal; QR supplies a stable
    orthonormal basis. Callers must select the physically relevant eigenspace.
    """
    target, vectors = np.asarray(target, complex), np.asarray(vectors, complex)
    if target.ndim != 1 or vectors.ndim != 2 or vectors.shape[0] != len(target):
        raise ValueError("target and vectors must have shapes (N,) and (N,k)")
    if not np.all(np.isfinite(target)) or not np.all(np.isfinite(vectors)):
        raise ValueError("all entries must be finite")
    norm = np.vdot(target, target).real
    if norm == 0:
        return 0.0
    if np.linalg.matrix_rank(vectors) != vectors.shape[1]:
        raise ValueError("subspace vectors must be linearly independent")
    basis, _ = np.linalg.qr(vectors, mode="reduced")
    return float(np.sum(np.abs(basis.conj().T@target)**2)/norm)


def density_mode_visibility(x, vectors, wavevectors):
    """Linear physical-particle density response |delta rho(Q)|**2/N.

    delta rho(Q)=-i Q sum_n exp(-i Q x_n) eta_n. x must be physical positions
    in substrate-period units, *not* particle labels. The eigenvector's Bloch
    phase must be compatible with the requested Q and static cell reciprocal
    vectors; this routine evaluates the finite-cell projection without hiding
    that selection rule. Q=0 returns exactly zero by number conservation.
    """
    x, vectors, wavevectors = (np.asarray(x, float), np.asarray(vectors, complex),
                              np.asarray(wavevectors, float))
    if vectors.ndim == 1:
        vectors = vectors[:, None]
    if x.ndim != 1 or vectors.ndim != 2 or vectors.shape[0] != len(x) or wavevectors.ndim != 1:
        raise ValueError("expected x:(N,), vectors:(N,k), wavevectors:(m,)")
    if not all(np.all(np.isfinite(a)) for a in (x, vectors, wavevectors)):
        raise ValueError("all inputs must be finite")
    response = (-1j*wavevectors[:, None])*(np.exp(-1j*wavevectors[:, None]*x[None, :])@vectors)
    return np.abs(response)**2/len(x)


def soliton_translation_projections(u, j, vectors, centers_index, *, width, theta=0.0):
    """Local kink translation amplitudes from weighted profile tangents.

    Centers and width are in *particle-index units*. Each amplitude is the
    least-squares coefficient of -du/dn in a wrapped Gaussian window; it is
    approximate, especially for overlapping cores. Window-width convergence
    and comparison with direct center tracking are required before physical
    use. No claim of mode lifetime or quantized center motion is made.
    """
    u, j, _ = _state(u, j, 0.0)
    theta = _phase(theta)
    vectors, centers = np.asarray(vectors, complex), np.asarray(centers_index, float)
    if vectors.ndim == 1:
        vectors = vectors[:, None]
    if vectors.ndim != 2 or vectors.shape[0] != len(u) or centers.ndim != 1:
        raise ValueError("expected vectors:(N,k), centers_index:(Ns,)")
    if not np.isfinite(width) or width <= 0 or not np.all(np.isfinite(centers)) or not np.all(np.isfinite(vectors)):
        raise ValueError("finite inputs and a positive width are required")
    tangent = _profile_derivative(u, j)
    distance_unwrapped = np.arange(len(u))[None, :]-centers[:, None]
    images = -np.floor(distance_unwrapped/len(u)+.5).astype(int)
    distance = distance_unwrapped+images*len(u)
    window = np.exp(-0.5*(distance/width)**2)
    denominator = np.sum(window*tangent[None, :]**2, axis=1)
    if np.any(denominator == 0):
        raise ValueError("local translation tangent is zero")
    coefficients = window*tangent[None, :]*np.exp(1j*theta*images)
    return coefficients@vectors/denominator[:, None]
