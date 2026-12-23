# Copyright (C) 2026 Alperen Sözer
# SPDX-License-Identifier: AGPL-3.0-or-later
# Free software under the GNU Affero General Public License, version 3 or later (LICENSE); commercial licence: COMMERCIAL.md.
"""The computer: memory a plan needs and has, the memory setting, live processes, the GPU."""
import os
import sys

THREAD_VARS = ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'NUMEXPR_NUM_THREADS')
# the linear-algebra libraries' thread counts: a pool worker sets them to 1 (as many busy threads as cores)


PLAN_MEMORY_GB = dict(normal=7.0, low=4.0)   # peak of one plan, fine RTDOSE grid (50 million voxels: 6.35 and 3.26 GB measured)
LOW_MEMORY_BELOW_GB = 12.0                   # memory 'auto': 'low' on a computer with less memory than this


def _windowsMemory():
    import ctypes

    class Status(ctypes.Structure):
        _fields_ = [('length', ctypes.c_ulong), ('load', ctypes.c_ulong), ('total', ctypes.c_ulonglong),
                    ('avail', ctypes.c_ulonglong), ('pageTotal', ctypes.c_ulonglong), ('pageAvail', ctypes.c_ulonglong),
                    ('virtualTotal', ctypes.c_ulonglong), ('virtualAvail', ctypes.c_ulonglong), ('extended', ctypes.c_ulonglong)]
    st = Status(); st.length = ctypes.sizeof(Status)
    ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(st))
    return st.total / 2 ** 30, st.avail / 2 ** 30


def _macFree():
    """Free plus reclaimable pages of macOS (vm_stat), GB."""
    import re
    import subprocess
    text = subprocess.run(['vm_stat'], capture_output=True, text=True, timeout=5).stdout
    page = int(re.search(r'page size of (\d+) bytes', text).group(1))
    pages = {k.strip(): int(v.strip().rstrip('.')) for k, v in re.findall(r'^([^:]+):\s+(\d+)\.?$', text, re.M)}
    keep = ('Pages free', 'Pages inactive', 'Pages speculative', 'Pages purgeable')
    return sum(pages.get(k, 0) for k in keep) * page / 2 ** 30


def availableMemoryGb():
    """Physical memory a plan can take now (GB): Windows' available memory, Linux' MemAvailable, macOS' free and
    reclaimable pages; None when it cannot be read."""
    try:
        if os.name == 'nt':
            return _windowsMemory()[1]
        if os.path.exists('/proc/meminfo'):
            with open('/proc/meminfo') as f:
                for line in f:
                    if line.startswith('MemAvailable:'):
                        return int(line.split()[1]) / 2 ** 20
        if sys.platform == 'darwin':
            return _macFree()
        return os.sysconf('SC_AVPHYS_PAGES') * os.sysconf('SC_PAGE_SIZE') / 2 ** 30
    except Exception:  # noqa: BLE001
        return None


def totalMemoryGb():
    """Physical memory of the computer (GB); None when it cannot be read."""
    try:
        if os.name == 'nt':
            return _windowsMemory()[0]
        return os.sysconf('SC_PHYS_PAGES') * os.sysconf('SC_PAGE_SIZE') / 2 ** 30
    except Exception:  # noqa: BLE001
        return None


def memoryMode(setting='auto'):
    """'low' or 'normal' for the setting `memory` (auto: low below LOW_MEMORY_BELOW_GB of memory).  Both give the same
    numbers; low keeps the largest arrays of a plan in temporary files and runs one plan at a time."""
    if setting in ('low', 'normal'):
        return setting
    total = totalMemoryGb()
    return 'low' if total is not None and total < LOW_MEMORY_BELOW_GB else 'normal'


def processAlive(pid):
    """True while process `pid` runs (False when it cannot be found)."""
    try:
        pid = int(pid)
        if os.name == 'nt':
            import ctypes
            k = ctypes.windll.kernel32
            k.OpenProcess.restype = ctypes.c_void_p
            h = k.OpenProcess(0x1000, False, pid)             # PROCESS_QUERY_LIMITED_INFORMATION
            if not h:
                return False
            code = ctypes.c_ulong()
            ok = k.GetExitCodeProcess(ctypes.c_void_p(h), ctypes.byref(code))
            k.CloseHandle(ctypes.c_void_p(h))
            return bool(ok) and code.value == 259             # STILL_ACTIVE
        os.kill(pid, 0)
        return True
    except PermissionError:
        return True
    except (OSError, ValueError, TypeError):
        return False


def exitWithParent():
    """The start of a pool worker (ProcessPoolExecutor initializer): a thread that ends the worker as soon as the
    process that started it is gone.  A run ended from outside (the task manager, a killed console) would otherwise
    leave its workers running, holding memory and the GPU."""
    import multiprocessing
    import threading
    parent = multiprocessing.parent_process()
    if parent is None:
        return

    def watch():
        parent.join()                                 # returns when the parent has ended
        os._exit(1)
    threading.Thread(target=watch, daemon=True, name='exitWithParent').start()


def _awakeClock():
    """The system clock that does not count sleep: Windows QueryUnbiasedInterruptTime, macOS CLOCK_UPTIME_RAW, Linux
    CLOCK_MONOTONIC (suspend not counted); time.monotonic where none of them can be read."""
    import time
    if os.name == 'nt':
        try:
            import ctypes
            k32 = ctypes.windll.kernel32
            t = ctypes.c_ulonglong()
            if k32.QueryUnbiasedInterruptTime(ctypes.byref(t)):
                def windows():
                    k32.QueryUnbiasedInterruptTime(ctypes.byref(t))
                    return t.value / 1e7                    # 100 ns units
                return windows
        except (AttributeError, OSError):
            pass
    for name in ('CLOCK_UPTIME_RAW', 'CLOCK_MONOTONIC') if sys.platform == 'darwin' else ('CLOCK_MONOTONIC',):
        clock = getattr(time, name, None)
        if clock is not None:
            try:
                time.clock_gettime(clock)
                return lambda c=clock: time.clock_gettime(c)
            except OSError:
                pass
    return time.monotonic


_CLOCK = _awakeClock()


def awakeSeconds():
    """Seconds on a clock that stands still while the computer sleeps: for durations (a closed lid or a sleep does not
    add to a plan's time).  Only differences of it mean anything."""
    return _CLOCK()


def autoJobs(gpu, plans, memory='auto'):
    """Plans computed at the same time when the user leaves it to BEDMAP: two on a GPU (one on the GPU while the other
    does its CPU steps) when the free memory holds two, else one; one on the CPU, whose dose already uses every core;
    one with the memory setting low."""
    free = availableMemoryGb()
    if not gpu or plans < 2 or free is None or memoryMode(memory) == 'low':
        return 1, free
    return (2 if free >= 2 * PLAN_MEMORY_GB['normal'] + 2 else 1), free


def gpuAvailable():
    """A GPU the engine can use: any card with Vulkan, Metal or Direct3D 12 through WebGPU (wgpuEngine)."""
    from . import wgpuEngine
    return wgpuEngine.available()
