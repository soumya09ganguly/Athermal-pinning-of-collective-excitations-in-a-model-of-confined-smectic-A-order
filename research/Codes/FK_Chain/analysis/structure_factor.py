"""Static FK density spectra in physical space and particle-index space.

The physical ring has x_n=b*(n+u_n), L=b*(N+j), and reciprocal Q_k=2*pi*k/L.
Point-density powers use S(Q)=|sum_n exp(-i*Q*x_n)|**2/N.  Consequently S(0)=N.
They include the coherent static density, and are not a thermal fluctuation
spectrum.  The connected topological density below is a different observable:
it lives on N particle-index bonds, and its mean/DC component is removed.

No simulation, filesystem access, plotting, or random state occurs here.
"""
from __future__ import annotations

import numpy as np


def _coordinates(positions, length):
    positions = np.asarray(positions, dtype=float)
    if positions.ndim != 1 or not len(positions):
        raise ValueError("positions must be a nonempty one-dimensional array")
    if not np.all(np.isfinite(positions)):
        raise ValueError("positions must be finite")
    length = float(length)
    if not np.isfinite(length) or length <= 0:
        raise ValueError("ring length must be positive and finite")
    return np.remainder(positions, length), length


def _indices(indices):
    values = np.asarray(indices)
    if values.ndim != 1 or not len(values):
        raise ValueError("reciprocal indices must be a nonempty one-dimensional array")
    if not np.all(np.isfinite(values)) or not np.all(values == np.floor(values)):
        raise ValueError("periodic reciprocal indices must be finite integers")
    if np.max(np.abs(values)) > np.iinfo(np.int64).max:
        raise ValueError("reciprocal indices exceed int64 range")
    return values.astype(np.int64)


def physical_positions(u, j, b=1.0):
    """Return physical coordinates and ring length, including twisted winding.

    The returned coordinates are unwrapped x_n=b*(n+u_n).  Fourier routines wrap
    them internally.  Negative j is permitted provided N+j>0; particles need not
    be sorted for the density calculation.
    """
    u = np.asarray(u, dtype=float)
    if u.ndim != 1 or len(u) < 2 or not np.all(np.isfinite(u)):
        raise ValueError("u must contain at least two finite coordinates")
    if not np.isfinite(j) or j != int(j) or len(u)+j <= 0:
        raise ValueError("integer winding must give a positive physical length")
    b = float(b)
    if not np.isfinite(b) or b <= 0:
        raise ValueError("substrate period b must be positive and finite")
    return b*(np.arange(len(u))+u), float(b*(len(u)+int(j)))


def point_structure_factor(positions, length, indices):
    """Direct coherent point-density spectrum at exact ring reciprocal points.

    A reciprocal index k denotes physical Q=2*pi*k/L, not 2*pi*k/N.  Negative
    indices are retained.  The sum is evaluated in bounded chunks to keep the
    phase matrix small.  No mean is removed: the k=0 forward peak is N.
    """
    positions, length = _coordinates(positions, length)
    k = _indices(indices)
    q = 2*np.pi*k/length
    amplitude = np.empty(len(k), dtype=complex)
    # Wrapping the cycles before evaluating exp reduces large-angle roundoff.
    chunk = max(1, 262144//len(positions))
    fractional = positions/length
    for start in range(0, len(k), chunk):
        cycles = np.remainder(k[start:start+chunk, None]*fractional, 1.0)
        amplitude[start:start+chunk] = np.sum(np.exp(-2j*np.pi*cycles), axis=1)
    return dict(k=k, Q=q, amplitude=amplitude, S=abs(amplitude)**2/len(positions),
                particle_count=len(positions), length=length,
                normalization="|sum exp(-i Q x)|^2 / number_of_points",
                coordinate="physical x; Q in inverse physical length",
                connected=False)


def particle_structure_factor(u, j, indices, b=1.0):
    """Physical-particle density spectrum, x_n=b*(n+u_n), L=b*(N+j)."""
    positions, length = physical_positions(u, j, b=b)
    return point_structure_factor(positions, length, indices)


def cic_assignment(positions, length, grid_size):
    """Assign points to two neighboring nodes of a periodic uniform grid.

    The returned grid contains counts, not count per unit length.  Its total
    therefore equals the number of points, and its FFT needs no grid-spacing
    factor to approximate the point-density Fourier amplitude.
    """
    positions, length = _coordinates(positions, length)
    if not isinstance(grid_size, (int, np.integer)) or grid_size < 4:
        raise ValueError("grid_size must be an integer at least four")
    scaled = positions/length*int(grid_size)
    left = np.floor(scaled).astype(np.int64)
    fraction = scaled-left
    counts = np.zeros(int(grid_size), dtype=float)
    np.add.at(counts, left % grid_size, 1-fraction)
    np.add.at(counts, (left+1) % grid_size, fraction)
    return counts


def cic_structure_factor(positions, length, indices, grid_size):
    """Grid/FFT reference with explicit cloud-in-cell assignment correction.

    k must lie strictly below Nyquist.  The continuous CIC assignment window is
    W_k=sinc(k/M)^2, where numpy.sinc(t)=sin(pi*t)/(pi*t).  Dividing by W removes
    this leading window but NOT the aliases of a point distribution.  Raw and
    corrected errors are always measured against the direct sum at identical
    reciprocal points.  The intended science result is the direct sum; grid
    refinement demonstrates when the FFT representation resolves it.
    """
    positions, length = _coordinates(positions, length)
    k = _indices(indices)
    counts = cic_assignment(positions, length, grid_size)
    if np.any(2*np.abs(k) >= grid_size):
        raise ValueError("requested reciprocal indices must be strictly below FFT Nyquist")
    raw = np.fft.fft(counts)[k % grid_size]
    window = np.sinc(k/grid_size)**2
    corrected = raw/window
    direct = point_structure_factor(positions, length, k)
    count = len(positions)
    return dict(k=k, Q=direct["Q"], grid_size=int(grid_size),
                grid_spacing=length/grid_size, grid_counts=counts,
                cic_window=window, amplitude_raw=raw, amplitude_corrected=corrected,
                S_raw=abs(raw)**2/count, S_corrected=abs(corrected)**2/count,
                direct_amplitude=direct["amplitude"], direct_S=direct["S"],
                normalized_amplitude_error_raw=abs(raw-direct["amplitude"])/count,
                normalized_amplitude_error_corrected=abs(corrected-direct["amplitude"])/count,
                normalized_power_error_raw=abs(abs(raw)**2/count-direct["S"])/count,
                normalized_power_error_corrected=abs(abs(corrected)**2/count-direct["S"])/count,
                mass_residual=float(np.sum(counts)-count),
                correction_note="CIC window removed; point-density alias error remains and must be checked by refinement",
                normalization=direct["normalization"], coordinate=direct["coordinate"])


def soliton_structure_factor(centers, length, indices):
    """Point spectrum of explicitly supplied PHYSICAL soliton-center positions.

    It uses the number of centers in its denominator.  Particle-index centers
    must first be converted to physical positions by their stated extraction
    convention; silently interchanging the two coordinates changes the peaks.
    Center extraction uncertainty is not estimated by this function.
    """
    result = point_structure_factor(centers, length, indices)
    result["observable"] = "soliton-center point density in physical coordinates"
    return result


def topological_structure_factor(u, j, indices=None):
    """Connected bond-strain density on the particle-index ring.

    rho_i=u_(i+1)-u_i with twisted seam and sum rho=j.  We return C(r)=mean_i
    delta_rho_i*delta_rho_(i+r), S_index(k)=FFT(C)=|FFT(delta_rho)|^2/N.
    Its natural q=2*pi*k/N is in radians per particle index, NOT physical Q.
    At k=0 the connected density vanishes up to mean-subtraction roundoff.
    The previous correlation pilot's stored power was S_index/N.
    """
    physical_positions(u, j)  # shared finite-coordinate/winding validation
    u = np.asarray(u, dtype=np.longdouble)
    n = len(u)
    rho = np.roll(u, -1)-u
    rho[-1] = u[0]+np.longdouble(j)-u[-1]
    rho = np.asarray(rho, dtype=float)
    centered = rho-np.mean(rho)
    transform = np.fft.fft(centered)
    c = np.fft.ifft(abs(transform)**2).real/n
    if indices is None:
        k = np.rint(np.fft.fftfreq(n)*n).astype(np.int64)
    else:
        k = _indices(indices)
        if np.any(2*np.abs(k) > n):
            raise ValueError("topological reciprocal indices exceed particle-index Nyquist")
    amplitude = transform[k % n]
    return dict(k=k, q_index=2*np.pi*k/n, amplitude=amplitude,
                S=abs(amplitude)**2/n, density=rho, centered_density=centered,
                correlation=c, winding_sum=float(np.sum(rho)),
                normalization="|FFT(rho-mean(rho))|^2 / N = FFT(C)",
                coordinate="particle-index bonds; q in radians per particle index",
                connected=True)


def analyze_static(u, j, indices, grid_sizes=(), centers=None, b=1.0):
    """Collect static spectra; physical centers, if supplied, use x units.

    All requested indices apply to physical direct and CIC spectra.  The full
    topological-index FFT is returned separately because its Nyquist limit and
    coordinate differ.  Dictionary arrays are left as NumPy arrays for the
    caller to serialize without hidden rounding or discarded complex phases.
    """
    positions, length = physical_positions(u, j, b=b)
    result = dict(physical_positions=positions, physical_length=length,
                  particle_direct=point_structure_factor(positions, length, indices),
                  particle_cic=[cic_structure_factor(positions, length, indices, m)
                                for m in grid_sizes],
                  topological=topological_structure_factor(u, j))
    if centers is not None and len(centers):
        result["soliton_direct"] = soliton_structure_factor(centers, length, indices)
    return result
