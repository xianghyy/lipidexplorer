"""Resource limits shared by file scheduling and numerical workers."""
from __future__ import annotations
import math
import os
from pathlib import Path


def available_cpus() -> int:
    try:
        count = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        count = os.cpu_count() or 1
    try:
        quota, period = Path('/sys/fs/cgroup/cpu.max').read_text().split()
        if quota != 'max':
            count = min(count, max(1, math.ceil(int(quota) / int(period))))
    except (OSError, ValueError, ZeroDivisionError):
        pass
    return max(1, count)


def worker_count(requested: int, tasks: int | None = None) -> int:
    limit = available_cpus()
    if tasks is not None:
        limit = min(limit, max(1, tasks))
    return max(1, min(int(requested), limit))
