"""Writable compilation caches with bounded Windows path lengths."""
import ctypes
from ctypes import wintypes
import hashlib
import os
from pathlib import Path


def numba_cache_directory(workspace, *, platform=None, environment=None):
    environment = os.environ if environment is None else environment
    if (platform or os.name) == 'nt':
        # Numba appends a module hash, function name and temporary suffix. Its
        # regular open() calls cannot reliably create these below a deep workspace.
        identity = hashlib.sha256(str(Path(workspace).resolve()).casefold().encode()).hexdigest()[:16]
        # Stay on the workspace volume: Windows process isolation can redirect
        # temporary writes across volumes, making atomic replacement fail.
        workspace = Path(workspace).resolve()
        base = next((parent for parent in (workspace, *workspace.parents)
                     if len(str(parent)) <= 64), Path(workspace.anchor))
        path = base / '.lipidexplorer-cache' / identity / 'numba'
    else:
        path = Path(workspace) / 'cache' / 'numba'
    path.mkdir(parents=True, exist_ok=True)
    return path


def configure_compute_qos(policy=None, *, platform=None):
    requested = (policy or os.environ.get('LIPID_COMPUTE_QOS', 'high')).strip().lower()
    report = {'policy': requested, 'applied': False, 'pid': os.getpid()}
    if (platform or os.name) != 'nt' or requested == 'system':
        return report
    if requested != 'high':
        report['error'] = 'invalid_compute_qos'
        return report
    try:
        kernel = ctypes.WinDLL('kernel32', use_last_error=True)
        class PowerThrottling(ctypes.Structure):
            _fields_ = [('Version', wintypes.ULONG), ('ControlMask', wintypes.ULONG),
                        ('StateMask', wintypes.ULONG)]
        current = kernel.GetCurrentProcess
        current.argtypes = []; current.restype = wintypes.HANDLE
        apply = kernel.SetProcessInformation
        apply.argtypes = [wintypes.HANDLE, ctypes.c_int, ctypes.c_void_p, wintypes.DWORD]
        apply.restype = wintypes.BOOL
        # ProcessPowerThrottling = 4. Execution-speed control = 1, disabled = 0.
        # This selects HighQoS for this owned compute process, independent of
        # the Electron window's visibility. Worker/thread quotas still apply.
        state = PowerThrottling(1, 1, 0)
        report['applied'] = bool(apply(current(), 4, ctypes.byref(state), ctypes.sizeof(state)))
        if not report['applied']:
            report['winerror'] = ctypes.get_last_error()
    except (AttributeError, OSError) as exc:
        report['error'] = type(exc).__name__
    return report
