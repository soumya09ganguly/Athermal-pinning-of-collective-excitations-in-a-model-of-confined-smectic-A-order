"""Optional FP64 cuSOLVER backend, loaded only when explicitly selected.

Calls NVIDIA's C ABI via ctypes. NVIDIA CUDA 12 runtime/library wheels supply
the shared libraries; no CUDA compiler, custom kernels, or driver installation
is required. One persistent session owns the handle and bounded reusable buffers.
No CPU fallback occurs inside this module. All nonzero API/devInfo results fail.
"""
from __future__ import annotations

import atexit
import ctypes as ct
from importlib import metadata as package_metadata
from pathlib import Path
import re
import threading
import time

import numpy as np


class GPUUnavailable(RuntimeError):
    """GPU runtime, device, or required numerical libraries are unavailable."""


_LOCK = threading.Lock()
_SESSION = None


def _library_path(distribution, relative):
    try:
        root = package_metadata.distribution(distribution)
    except package_metadata.PackageNotFoundError as error:
        raise GPUUnavailable(f"Missing optional dependency {distribution}") from error
    path = Path(root.locate_file(relative))
    if not path.is_file():
        raise GPUUnavailable(f"NVIDIA library not found: {path}")
    return path


class _Session:
    def __init__(self):
        self.libraries = []
        self.loaded_paths = {}
        self.buffers = {}
        self.handle = ct.c_void_p()
        self.closed = False
        self.packages = {}
        started = time.perf_counter()
        # Load dependencies globally, so pip's separate package locations do not
        # depend on the user's LD_LIBRARY_PATH or system-wide linker changes.
        specifications = [
            ('nvidia-nvjitlink-cu12', 'nvidia/nvjitlink/lib/libnvJitLink.so.12'),
            ('nvidia-cuda-runtime-cu12', 'nvidia/cuda_runtime/lib/libcudart.so.12'),
            ('nvidia-cuda-nvrtc-cu12', 'nvidia/cuda_nvrtc/lib/libnvrtc.so.12'),
            ('nvidia-cublas-cu12', 'nvidia/cublas/lib/libcublasLt.so.12'),
            ('nvidia-cublas-cu12', 'nvidia/cublas/lib/libcublas.so.12'),
            ('nvidia-cusparse-cu12', 'nvidia/cusparse/lib/libcusparse.so.12'),
            ('nvidia-cusolver-cu12', 'nvidia/cusolver/lib/libcusolver.so.11'),
        ]
        try:
            for distribution, relative in specifications:
                path = _library_path(distribution, relative)
                library = ct.CDLL(str(path), mode=ct.RTLD_GLOBAL)
                self.libraries.append(library)
                self.loaded_paths[path.name] = str(path)
                self.packages[distribution] = package_metadata.version(distribution)
            self.runtime = self.libraries[1]
            self.solver = self.libraries[-1]
            self._declare_abi()
            # Initializes the CUDA runtime's primary context; a cold-start cost
            # recorded separately from subsequent warm solves.
            self._cuda('cudaFree', ct.c_void_p())
            self._solver('cusolverDnCreate', ct.byref(self.handle))
            runtime_version, driver_version = ct.c_int(), ct.c_int()
            self._cuda('cudaRuntimeGetVersion', ct.byref(runtime_version))
            self._cuda('cudaDriverGetVersion', ct.byref(driver_version))
            self.runtime_version = runtime_version.value
            self.driver_version = driver_version.value
            header = Path(package_metadata.distribution('nvidia-cusolver-cu12').locate_file(
                'nvidia/cusolver/include/cusolver_common.h'))
            text = header.read_text() if header.is_file() else ''
            self.enum_source = str(header) if text else 'CUDA 12 cuSOLVER ABI'
            self.range_index = self._enum(text, 'CUSOLVER_EIG_RANGE_I', 1002)
            self.range_all = self._enum(text, 'CUSOLVER_EIG_RANGE_ALL', 1001)
            self.initialization_seconds = time.perf_counter() - started
        except (OSError, RuntimeError) as error:
            self.close()
            raise GPUUnavailable(f"CUDA/cuSOLVER initialization failed: {error}") from error

    @staticmethod
    def _enum(header, name, fallback):
        match = re.search(r'\b' + re.escape(name) + r'\s*=\s*([0-9]+)', header)
        return int(match.group(1)) if match else fallback

    def _declare_abi(self):
        void, integer, real, size = ct.c_void_p, ct.c_int, ct.c_double, ct.c_size_t
        pvoid, pint = ct.POINTER(void), ct.POINTER(integer)
        declarations = {
            'cudaFree': [void], 'cudaMalloc': [pvoid, size],
            'cudaMemcpy': [void, void, size, integer],
            'cudaDeviceSynchronize': [],
            'cudaRuntimeGetVersion': [pint], 'cudaDriverGetVersion': [pint],
            'cudaMemGetInfo': [ct.POINTER(size), ct.POINTER(size)],
        }
        for name, arguments in declarations.items():
            method = getattr(self.runtime, name)
            method.argtypes, method.restype = arguments, integer
        self.runtime.cudaGetErrorString.argtypes = [integer]
        self.runtime.cudaGetErrorString.restype = ct.c_char_p
        solver_declarations = {
            'cusolverDnCreate': [pvoid], 'cusolverDnDestroy': [void],
            'cusolverDnDsyevd_bufferSize': [void, integer, integer, integer,
                                           void, integer, void, pint],
            'cusolverDnDsyevd': [void, integer, integer, integer, void,
                                 integer, void, void, integer, void],
            'cusolverDnDsyevdx_bufferSize': [void, integer, integer, integer,
                integer, void, integer, real, real, integer, integer, pint,
                void, pint],
            'cusolverDnDsyevdx': [void, integer, integer, integer,
                integer, void, integer, real, real, integer, integer, pint,
                void, void, integer, void],
        }
        for name, arguments in solver_declarations.items():
            method = getattr(self.solver, name)
            method.argtypes, method.restype = arguments, integer

    def _cuda(self, name, *arguments):
        status = getattr(self.runtime, name)(*arguments)
        if status:
            message = self.runtime.cudaGetErrorString(status)
            raise RuntimeError(f'{name} status={status}: {message.decode() if message else "unknown CUDA error"}')

    def _solver(self, name, *arguments):
        status = getattr(self.solver, name)(*arguments)
        if status:
            raise RuntimeError(f'{name} cuSOLVER status={status}')

    def _malloc(self, count):
        pointer = ct.c_void_p()
        self._cuda('cudaMalloc', ct.byref(pointer), count)
        return pointer

    def _free_record(self, record):
        for name in ('matrix', 'values', 'info', 'workspace'):
            pointer = record.get(name)
            if pointer:
                self._cuda('cudaFree', pointer)

    def workspace(self, n, k, mode):
        # At most one allocation set per mode; never cache every benchmark size.
        old = self.buffers.get(mode)
        if old and old['n'] == n and old['k'] == k:
            return old, False
        if old:
            self._free_record(old)
            del self.buffers[mode]
        record = {'n': n, 'k': k}
        try:
            record['matrix'] = self._malloc(8*n*n)
            record['values'] = self._malloc(8*n)
            record['info'] = self._malloc(ct.sizeof(ct.c_int))
            work = ct.c_int()
            found = ct.c_int()
            if mode == 'all':
                self._solver('cusolverDnDsyevd_bufferSize', self.handle,
                    1, 0, n, record['matrix'], n, record['values'], ct.byref(work))
            else:
                self._solver('cusolverDnDsyevdx_bufferSize', self.handle,
                    1, self.range_index, 0, n, record['matrix'], n,
                    0.0, 0.0, 1, k, ct.byref(found), record['values'], ct.byref(work))
            if work.value <= 0:
                raise RuntimeError('cuSOLVER returned invalid workspace size')
            record['lwork'] = work.value
            record['workspace'] = self._malloc(8*work.value)
            record['device_bytes'] = 8*(n*n+n+work.value)+ct.sizeof(ct.c_int)
            self.buffers[mode] = record
        except BaseException:
            self._free_record(record)
            raise
        return record, True

    def close(self):
        if self.closed:
            return
        self.closed = True
        for record in self.buffers.values():
            try:
                self._free_record(record)
            except Exception:
                pass
        self.buffers.clear()
        if self.handle:
            try:
                self._solver('cusolverDnDestroy', self.handle)
            except Exception:
                pass
            self.handle = ct.c_void_p()


def close_gpu():
    """Release this process's persistent session; used for cold-start checks."""
    global _SESSION
    with _LOCK:
        if _SESSION is not None:
            _SESSION.close()
            _SESSION = None


atexit.register(close_gpu)


def solve_gpu(u, j, g, k=8, *, mode='selected', **unused):
    """Return requested signed low eigenpairs from FP64 Dsyevd[x].

    The full mode still returns only the first k vectors, but computes the full
    spectrum on the GPU. Column-major host input and copies of first k complete
    device columns match the cuSOLVER ABI. API completion is synchronized before
    timing boundaries. Independent numerical validation is in hessian_backends.
    """
    global _SESSION
    started = time.perf_counter()
    u = np.asarray(u, dtype=np.float64)
    if u.ndim != 1 or len(u) < 2 or not np.isfinite(u).all():
        raise ValueError('u must be a finite vector of length >= 2')
    if isinstance(j, (bool, np.bool_)) or not isinstance(j, (int, np.integer)) or len(u)+j <= 0:
        raise ValueError('j must be an integer with N+j>0')
    if not np.isscalar(g) or not np.isfinite(g) or g < 0:
        raise ValueError('g must be finite and nonnegative')
    if isinstance(k, (bool, np.bool_)) or not isinstance(k, (int, np.integer)) or k < 1:
        raise ValueError('k must be a positive integer')
    if mode not in ('selected', 'all'):
        raise ValueError('mode must be selected or all')
    n, k = len(u), min(int(k), len(u))
    timings = {'setup_s': 0.0, 'assembly_s': 0.0, 'solve_s': 0.0,
               'transfer_s': 0.0, 'validation_s': 0.0}
    with _LOCK:
        tick = time.perf_counter()
        initialized = _SESSION is None
        if initialized:
            _SESSION = _Session()
        session = _SESSION
        record, allocated = session.workspace(n, k, mode)
        timings['setup_s'] = time.perf_counter()-tick
        tick = time.perf_counter()
        matrix = np.zeros((n,n), dtype=np.float64, order='F')
        sites = np.arange(n)
        matrix[sites,sites] = 2.0 + 4*np.pi**2*g*np.cos(2*np.pi*(u-np.rint(u)))
        matrix[sites,(sites+1)%n] -= 1.0
        matrix[(sites+1)%n,sites] -= 1.0
        timings['assembly_s'] = time.perf_counter()-tick
        tick = time.perf_counter()
        session._cuda('cudaMemcpy',record['matrix'],ct.c_void_p(matrix.ctypes.data),matrix.nbytes,1)
        session._cuda('cudaDeviceSynchronize')
        h2d = time.perf_counter()-tick
        tick = time.perf_counter()
        found = ct.c_int()
        if mode == 'all':
            session._solver('cusolverDnDsyevd',session.handle,1,0,n,
                record['matrix'],n,record['values'],record['workspace'],record['lwork'],record['info'])
        else:
            session._solver('cusolverDnDsyevdx',session.handle,1,session.range_index,0,n,
                record['matrix'],n,0.0,0.0,1,k,ct.byref(found),record['values'],
                record['workspace'],record['lwork'],record['info'])
        session._cuda('cudaDeviceSynchronize')
        timings['solve_s'] = time.perf_counter()-tick
        tick = time.perf_counter()
        info = ct.c_int()
        session._cuda('cudaMemcpy',ct.cast(ct.byref(info),ct.c_void_p),record['info'],ct.sizeof(info),2)
        if info.value != 0:
            raise RuntimeError(f'cuSOLVER devInfo={info.value}; eigensolver failed')
        if mode == 'selected' and found.value != k:
            raise RuntimeError(f'cuSOLVER returned {found.value} eigenpairs, expected {k}')
        values = np.empty(k,dtype=np.float64)
        vectors = np.empty((n,k),dtype=np.float64,order='F')
        session._cuda('cudaMemcpy',ct.c_void_p(values.ctypes.data),record['values'],values.nbytes,2)
        session._cuda('cudaMemcpy',ct.c_void_p(vectors.ctypes.data),record['matrix'],vectors.nbytes,2)
        session._cuda('cudaDeviceSynchronize')
        d2h = time.perf_counter()-tick
        timings['transfer_s'] = h2d+d2h
        timings['total_s'] = time.perf_counter()-started
        free, total = ct.c_size_t(), ct.c_size_t()
        session._cuda('cudaMemGetInfo',ct.byref(free),ct.byref(total))
        return {'eigenvalues':values,'eigenvectors':vectors,'status':'ok',
                'computed_eigenpairs':n if mode == 'all' else k,
                'method':'cusolverDnDsyevd' if mode == 'all' else 'cusolverDnDsyevdx',
                'timings_seconds':timings,
                'metadata':{'backend':'gpu_'+mode,'dtype':'float64','n':n,'k':k,
                    'mode':mode,'cusolver_devInfo':info.value,'range_index_enum':session.range_index,
                    'enum_source':session.enum_source,'cold_session_initialized':initialized,
                    'workspace_reallocated':allocated,'device_bytes':record['device_bytes'],
                    'workspace_bytes':8*record['lwork'],'matrix_storage_bytes':matrix.nbytes,
                    'h2d_s':h2d,'d2h_s':d2h,'gpu_free_memory_bytes_after_solve':free.value,
                    'gpu_total_memory_bytes':total.value,'initialization_s':session.initialization_seconds,
                    'runtime_version':session.runtime_version,'driver_version':session.driver_version,
                    'library_paths':session.loaded_paths,'packages':session.packages,
                    'memory_layout':'column-major','math_precision':'native FP64',
                    'context_policy':'one persistent serialized CUDA session per process'}}
