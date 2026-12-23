"""Independent equilibrium diagnostics for the dimensionless FK chain.

This module deliberately reconstructs energies, forces, and curvature from
coordinates, rather than reading the C program's derived quantities.  Coordinates
are unwrapped displacements ``u_n = x_n/b - n`` and obey ``u_(n+N)=u_n+j``.
``bond`` always means the physical spacing in units of b; ``bond_strain`` is
``u_(n+1)-u_n``.  No dimensional factors or fitted phase translations are hidden.

The curvature classification is a coarse numerical screen, not a rigorous error
bound and not a proof of global minimality.  A positive-curvature configuration
must also satisfy a force criterion before it can be called a local minimum.
"""
from __future__ import annotations

import math
import numpy as np

TWO_PI = 2.0 * np.pi


def _state(u, j, g=0.0, delta=0.0):
    """Validate one physical, finite scalar-displacement ring."""
    u = np.asarray(u, dtype=np.float64)
    if u.ndim != 1 or len(u) < 2 or not np.all(np.isfinite(u)):
        raise ValueError("u must be a finite one-dimensional array with N >= 2")
    if isinstance(j, (bool, np.bool_)) or not isinstance(j, (int, np.integer)):
        raise ValueError("j must be an integer winding number")
    j = int(j)
    if len(u) + j <= 0:
        raise ValueError("the number M=N+j of substrate periods must be positive")
    if not np.isfinite(g) or g < 0 or not np.isfinite(delta):
        raise ValueError("g must be finite and nonnegative, and delta finite")
    return u, j, float(g), float(delta)


def _phase(u):
    # Nearest-integer reduction matches the C remainder convention, including
    # preservation of represented integer displacements at a substrate minimum.
    return u - np.rint(u)


def _strain(u, j):
    du = np.roll(u, -1) - u
    du[-1] = (u[0] + j) - u[-1]
    return du


def evaluate(u, j, g, delta=0.0):
    """Recompute energy, force, winding and physical bond diagnostics.

    ``reference_relative`` is energy relative to the locked reference at the
    same mismatch: E - N*delta**2/2.  It is accumulated without subtracting two
    large total energies.  ``winding_error`` measures the numerically accumulated
    telescoping sum of bond strains minus j; it cannot independently establish
    that an input file was labelled with the correct sector.
    """
    u, j, g, delta = _state(u, j, g, delta)
    n = len(u)
    # Long-double differences/sums provide a separately evaluated energy while
    # retaining ordinary float64 coordinates and transcendental functions.
    ul = u.astype(np.longdouble)
    du_l = np.roll(ul, -1) - ul
    du_l[-1] = ul[0] + np.longdouble(j) - ul[-1]
    extension_l = du_l - np.longdouble(delta)
    substrate_l = (2.0 * np.longdouble(g)
                   * np.sin(np.pi * _phase(u)).astype(np.longdouble)**2)
    spring_l = np.sum(0.5 * extension_l**2, dtype=np.longdouble)
    substrate_sum_l = np.sum(substrate_l, dtype=np.longdouble)
    reference_l = (np.sum(0.5 * du_l**2, dtype=np.longdouble)
                   + substrate_sum_l - np.longdouble(delta) * j)
    du = _strain(u, j)
    force = du - np.roll(du, 1) - TWO_PI * g * np.sin(TWO_PI * _phase(u))
    bond = 1.0 + du
    return {
        "energy": float(spring_l + substrate_sum_l),
        "spring": float(spring_l), "substrate": float(substrate_sum_l),
        "reference_relative": float(reference_l),
        "max_force": float(np.max(np.abs(force))),
        "rms_force": float(np.linalg.norm(force) / np.sqrt(n)),
        "min_bond": float(np.min(bond)), "max_bond": float(np.max(bond)),
        "winding_error": float(np.sum(du_l, dtype=np.longdouble) - j),
        "force": force, "gradient": -force,
        "bond": bond, "bond_strain": du, "extension": du - delta,
    }


def hessian(u, j, g):
    """Assemble the signed, dense Hessian by accumulating every physical bond.

    Explicit accumulation matters at N=2: the ring contains two springs between
    the same pair, hence an off-diagonal coefficient -2 rather than -1.
    Winding is fixed during the perturbation, so tangent vectors are periodic.
    """
    u, _, g, _ = _state(u, j, g)
    n = len(u)
    matrix = np.zeros((n, n), dtype=np.float64)
    for a in range(n):
        b = (a + 1) % n
        matrix[a, a] += 1.0
        matrix[b, b] += 1.0
        matrix[a, b] -= 1.0
        matrix[b, a] -= 1.0
    matrix[np.diag_indices(n)] += 4.0 * np.pi**2 * g * np.cos(TWO_PI * _phase(u))
    return matrix


# An explicit alias is useful for callers matching the C routine's name.
build_hessian = hessian


def stability(u, j, g, force_tolerance=1e-10):
    """Return the lowest eight signed eigenpairs and diagnostic residuals.

    Dense ``numpy.linalg.eigh`` computes the full symmetric spectrum; the saved
    subset contains the lowest algebraic eigenvalues, never abs(eigenvalues) or
    frequencies clipped to zero.  Force convergence is reported separately from
    curvature classification.  ``screening_threshold`` is an intentionally
    conservative engineering screen, NOT a rigorous eigenvalue uncertainty.
    """
    if not np.isfinite(force_tolerance) or force_tolerance <= 0:
        raise ValueError("force_tolerance must be finite and positive")
    state = evaluate(u, j, g)
    matrix = hessian(u, j, g)
    spectrum, vectors = np.linalg.eigh(matrix)
    k = min(8, len(spectrum))
    eigenvalues = spectrum[:k].copy()
    eigenvectors = vectors[:, :k].copy()
    # Fix each otherwise arbitrary sign for reproducible figures/data.
    for col in range(k):
        pivot = np.argmax(np.abs(eigenvectors[:, col]))
        if eigenvectors[pivot, col] < 0:
            eigenvectors[:, col] *= -1.0
    residuals = np.linalg.norm(matrix @ eigenvectors - eigenvectors * eigenvalues, axis=0)
    residual_max = float(np.max(residuals))
    operator_scale = float(np.max(np.sum(np.abs(matrix), axis=1)))
    roundoff_scale = float(32 * np.finfo(float).eps * len(matrix) * max(1.0, operator_scale))
    threshold = float(max(1e-9, 10.0 * residual_max, roundoff_scale))
    lowest = float(eigenvalues[0])
    classification = ("unstable" if lowest < -threshold else
                      "positive_curvature" if lowest > threshold else "soft_unresolved")
    return {
        "eigenvalues": eigenvalues, "eigenvectors": eigenvectors,
        "lambda_min": lowest, "residuals": residuals,
        "residual_max": residual_max,
        "orthogonality_error": float(np.max(np.abs(eigenvectors.T @ eigenvectors - np.eye(k)))),
        "operator_scale": operator_scale, "roundoff_scale": roundoff_scale,
        "screening_threshold": threshold, "classification": classification,
        "force_converged": bool(state["max_force"] <= force_tolerance),
        "force_tolerance": float(force_tolerance), "max_force": state["max_force"],
        "computed_eigenpairs": len(spectrum), "saved_eigenpairs": k,
        "method": "numpy.linalg.eigh_dense_lowest_algebraic",
        "screening_note": "coarse numerical screen; not a rigorous error bound or global-minimum proof",
    }


def twisted_shift(u, j, shift):
    """Return u_(n+shift) with the integer winding added on every cell crossing."""
    u, j, _, _ = _state(u, j)
    if not isinstance(shift, (int, np.integer)):
        raise ValueError("shift must be an integer particle relabeling")
    index = np.arange(len(u), dtype=np.int64) + int(shift)
    cells, sites = np.divmod(index, len(u))
    return u[sites] + cells * j


def equivalent(u, v, j, coordinate_tolerance=1e-7):
    """Compare configurations under exact discrete symmetries only.

    The returned shift/offset specify ``u ~ twisted_shift(v,j,shift)+offset``.
    The offset is an INTEGER substrate translation chosen by nearest-integer
    rounding; a continuous mean-phase alignment is never performed.  The best
    accepted comparison is returned if any shift meets the max-coordinate test,
    otherwise the comparison with smallest RMS is returned for diagnostics.
    """
    u, j, _, _ = _state(u, j)
    v, _, _, _ = _state(v, j)
    if u.shape != v.shape:
        raise ValueError("equivalence requires equal particle counts")
    if not np.isfinite(coordinate_tolerance) or coordinate_tolerance <= 0:
        raise ValueError("coordinate_tolerance must be finite and positive")
    best, accepted = None, None
    n = len(u)
    for start in range(0, n, 64):
        shifts = np.arange(start, min(start+64, n))
        indices = np.arange(n)[None, :] + shifts[:, None]
        cells, sites = np.divmod(indices, n)
        difference = u[None, :] - (v[sites] + cells*j)
        offsets = np.rint(np.mean(difference, axis=1, dtype=np.longdouble)).astype(float)
        residual = difference - offsets[:, None]
        rms = np.linalg.norm(residual, axis=1) / np.sqrt(n)
        maximum = np.max(np.abs(residual), axis=1)
        for position, shift in enumerate(shifts):
            item = {"equivalent": bool(maximum[position] <= coordinate_tolerance),
                    "rms": float(rms[position]), "max_error": float(maximum[position]),
                    "shift": int(shift), "integer_offset": int(offsets[position])}
            if best is None or (item["rms"],item["max_error"]) < (best["rms"],best["max_error"]):
                best = item
            if item["equivalent"] and (accepted is None or item["rms"] < accepted["rms"]):
                accepted = item
    return (accepted or best) | {"coordinate_tolerance": float(coordinate_tolerance),
                               "symmetries": "twisted cyclic relabeling and integer substrate translation"}


def diagnostics(u, j, g):
    """Return local fields and half-integer phase crossings for visualization.

    Crossings are descriptors of the piecewise-linear unwrapped displacement,
    not automatically distinct physical solitons.  Repeated crossings of a level,
    near-flat half-level vertices, and net-count mismatches are explicitly flagged.
    The cyclic boundary segment is included once.  An arithmetic primitive cell
    from gcd(N,M) is reported separately from a test of actual profile repetition.
    """
    u, j, g, _ = _state(u, j, g)
    n = len(u)
    state = evaluate(u, j, g)
    phase_reduced = _phase(u)
    substrate_local = 2.0 * g * np.sin(np.pi * phase_reduced)**2
    spring_local = 0.5 * state["bond_strain"]**2
    defects, ambiguities = [], []
    vertex_tolerance = 32 * np.finfo(float).eps * max(1.0, float(np.max(np.abs(u))), abs(j))
    half_level = np.rint(u - 0.5) + 0.5
    on_half = np.abs(u - half_level) <= vertex_tolerance
    max_crossings = 100000
    truncated = False
    for i in range(n):
        a = float(u[i])
        b = float(u[i+1] if i+1 < n else u[0]+j)
        if a != b:
            low, high = min(a, b), max(a, b)
            first = math.floor(low - 0.5) + 1
            last = math.ceil(high - 0.5) - 1
            if last - first + 1 + len(defects) > max_crossings:
                truncated = True
                ambiguities.append({"segment": i, "reason": "crossing_count_limit"})
                break
            for k in range(first, last + 1):
                level = k + 0.5
                if min(abs(level-a), abs(level-b)) <= vertex_tolerance:
                    continue  # handled by the unique vertex below
                fraction = (level-a)/(b-a)
                center = i + fraction
                defects.append({"center": float(center), "center_index": float(center),
                                "center_x": float(center+level), "sign": 1 if b > a else -1,
                                "level": float(level), "segment": i, "at_vertex": False})
        if on_half[i]:
            level = float(half_level[i])
            left = float(u[i-1] if i else u[-1]-j)
            right = b
            dl, dr = left-level, right-level
            if abs(dl) <= vertex_tolerance or abs(dr) <= vertex_tolerance:
                ambiguities.append({"vertex": i, "level": level, "reason": "half_level_plateau"})
            elif dl*dr < 0:
                defects.append({"center": float(i), "center_index": float(i),
                                "center_x": float(i+level), "sign": 1 if dr > dl else -1,
                                "level": level, "segment": i, "at_vertex": True})
            else:
                ambiguities.append({"vertex": i, "level": level, "reason": "half_level_touch_without_crossing"})
    defects.sort(key=lambda d: (d["center"], d["level"]))
    levels = {}
    for defect in defects:
        levels.setdefault(defect["level"], []).append(defect)
    repeated_levels = [float(level) for level, crossings in levels.items() if len(crossings) > 1]
    net = sum(defect["sign"] for defect in defects)
    gcd = math.gcd(n, n+j)
    primitive_n, primitive_m, primitive_j = n//gcd, (n+j)//gcd, j//gcd
    repeat_difference = twisted_shift(u, j, primitive_n) - u - primitive_j
    repeat_max = float(np.max(np.abs(repeat_difference)))
    return {
        "phase": np.mod(u, 1.0), "phase_angle": TWO_PI * phase_reduced,
        "local_spring": spring_local, "local_substrate": substrate_local,
        "local_energy": spring_local + substrate_local,
        "bond": state["bond"], "bond_strain": state["bond_strain"],
        "defects": defects, "net_crossings": int(net),
        "absolute_crossings": len(defects), "net_crossings_match_winding": bool(net == j),
        "repeated_crossings": bool(repeated_levels), "repeated_levels": repeated_levels,
        "crossing_ambiguities": ambiguities, "crossing_count_truncated": truncated,
        "defect_interpretation_ambiguous": bool(ambiguities or repeated_levels or net != j),
        "crossing_note": "half-integer crossings describe a piecewise-linear profile; they do not by themselves identify physical solitons",
        "gcd_N_M": gcd, "reduced_N": primitive_n, "reduced_M": primitive_m,
        "reduced_j": primitive_j, "primitive_repeat_max_error": repeat_max,
        "primitive_repeat_rms_error": float(np.linalg.norm(repeat_difference)/np.sqrt(n)),
        "primitive_repeat_note": "gcd gives an arithmetic candidate cell; repetition requires the reported coordinate error to be small",
    }
