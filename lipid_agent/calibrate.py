"""Hardware resource detection and calibration for LipidExplorer.

Key Architectural Principles:
1. Sequential Execution (串行执行):
   - Stage 1: Data processing (peak detection, alignment, gap filling). Runs first,
     spawning compute_threads processes. Finishes, writes snapshot to disk/db,
     and garbage-collects memory.
   - Stage 2: Identification (MS2 library matching and scoring). Runs second,
     spawning identification_workers processes.
   - Because Stage 1 and Stage 2 are strictly sequential and never run concurrently,
     their memory peaks do not sum together. Each stage has full access to the
     available memory budget!

2. Active Memory Detection & High Utilization (动态检测与充分利用):
   - The OS only needs a small headroom (~1.5GB on 8GB, ~2.5GB on 16GB, ~3.0GB on 32GB).
   - The remaining memory (e.g. ~13.5GB on 16GB RAM, ~29GB on 32GB RAM) is fully
     allocated to LipidExplorer.
   - Neither stage will sit idle using only half the available RAM.

3. Worker & Thread Ratio (计算进程与鉴定进程配比):
   - Data processing compute threads is strictly half of identification workers:
     compute_threads = max(1, identification_workers // 2)
   - Identification workers scale aggressively with CPU cores and memory:
     - 4-core / 8GB:   3 identification workers, 1 compute thread (~6.5GB usable)
     - 8-core / 16GB:  7 identification workers, 3 compute threads (~13.5GB usable)
     - 12-core / 16GB: 10 identification workers, 5 compute threads (~13.5GB usable)
     - 16-core / 16GB: 14 identification workers, 7 compute threads (~13.5GB usable)
     - 16-core / 32GB: 14 identification workers, 7 compute threads (~29.0GB usable)
     - 24-core / 32GB: 22 identification workers, 11 compute threads (~29.0GB usable)
"""
from __future__ import annotations
import json
import os
from pathlib import Path
import sys

PROFILE_VERSION = 2


def detect_hardware_profile() -> dict:
    import psutil
    cpu_count = os.cpu_count() or 4
    vm = psutil.virtual_memory()
    total_ram_gb = vm.total / (1024 ** 3)
    avail_ram_gb = vm.available / (1024 ** 3)

    # 1. 留足操作系统与界面基本余量（"剩下几个就够了"），其余内存全额释放给科学计算
    # 8GB: 留 1.5GB -> 可用 ~6.5GB
    # 16GB: 留 2.5GB -> 可用 ~13.5GB (充分使用 84% 物理内存，杜绝"用一半留一半")
    # 32GB: 留 3.0GB -> 可用 ~29.0GB
    # 64GB+: 留 4.0GB -> 可用 ~60.0GB+
    if total_ram_gb <= 8.5:
        os_reserve_gb = 1.5
    elif total_ram_gb <= 16.5:
        os_reserve_gb = 2.5
    elif total_ram_gb <= 32.5:
        os_reserve_gb = 3.0
    else:
        os_reserve_gb = 4.0

    nominal_usable_gb = max(2.0, total_ram_gb - os_reserve_gb)

    # 动态检测当前空闲/可用物理内存（预留 1.0GB 动态安全余量）
    dynamic_usable_gb = max(2.0, avail_ram_gb - 1.0)
    # 取两者合理值：优先释放最大名义预算，同时确保在内存较紧张时不低于名义预算的 75%
    usable_ram_gb = round(max(2.0, min(nominal_usable_gb, max(nominal_usable_gb * 0.75, dynamic_usable_gb))), 2)

    # 2. 内存对并发进程的支撑上限：
    # 实测每个鉴定进程在重度匹配时峰值 RSS 仅约 250~350MB。
    # 按宽裕的 450MB/worker 计算，13.5GB 内存可支撑多达 30 个鉴定进程，绝不会因内存卡死。
    ram_worker_cap = max(2, int(usable_ram_gb / 0.45))

    # 3. CPU 多核合理分配：保留 1~2 个核心保证桌面 UI 与操作系统前台响应流畅
    if cpu_count <= 4:
        cpu_workers = max(1, cpu_count - 1)
    elif cpu_count <= 8:
        cpu_workers = max(2, cpu_count - 1)
    else:
        cpu_workers = max(4, cpu_count - 2)

    # 鉴定进程数：充分利用多核 CPU 与大内存
    ident_workers = max(1, min(cpu_workers, ram_worker_cap))

    # 数据处理计算线程数：严格为鉴定进程数的一半（串行阶段独立运行，互不干扰）
    compute_threads = max(1, ident_workers // 2)

    # 全额可用内存预算（MB）
    worker_memory_mb = int(usable_ram_gb * 1024)

    # 缓存预算（MB）：随可用内存充分扩容，加速谱图检索与重对齐
    result_cache_mb = min(8192, max(512, int(usable_ram_gb * 128)))

    profile = {
        "cpu_count": cpu_count,
        "total_ram_gb": round(total_ram_gb, 2),
        "available_ram_gb": round(avail_ram_gb, 2),
        "identification_workers": ident_workers,
        "compute_threads": compute_threads,
        "worker_memory_mb": worker_memory_mb,
        "result_cache_mb": result_cache_mb,
        "version": PROFILE_VERSION,
    }
    return profile


def save_hardware_profile(target_dir: Path | str | None = None) -> Path:
    profile = detect_hardware_profile()
    if target_dir is None:
        target_dir = Path(__file__).resolve().parent
    else:
        target_dir = Path(target_dir)

    target_dir.mkdir(parents=True, exist_ok=True)
    out_file = target_dir / "hardware_profile.json"
    with open(out_file, "w", encoding="utf-8") as f:
        json.dump(profile, f, indent=2, ensure_ascii=False)
    return out_file


def load_hardware_profile(search_dir: Path | str | None = None) -> dict:
    current_prof = detect_hardware_profile()

    # Locate profile file if present
    target_file = None
    if search_dir is not None:
        p = Path(search_dir) / "hardware_profile.json"
        if p.is_file():
            target_file = p
    if target_file is None:
        local_p = Path(__file__).resolve().parent / "hardware_profile.json"
        if local_p.is_file():
            target_file = local_p

    if target_file is not None:
        try:
            with open(target_file, "r", encoding="utf-8") as f:
                saved = json.load(f)
            # If saved profile matches current machine CPU, RAM, and version, use it
            if (saved.get("version", 0) >= PROFILE_VERSION and
                saved.get("cpu_count") == current_prof["cpu_count"] and
                abs(saved.get("total_ram_gb", 0) - current_prof["total_ram_gb"]) < 1.0):
                return saved
        except Exception:
            pass

    # Machine has different hardware or file outdated/missing: update and save profile
    try:
        out_dir = target_file.parent if target_file else Path(__file__).resolve().parent
        save_hardware_profile(out_dir)
    except Exception:
        pass
    return current_prof


def main():
    target = sys.argv[1] if len(sys.argv) > 1 else None
    out_file = save_hardware_profile(target)
    prof = detect_hardware_profile()
    print("=" * 60)
    print("[LipidExplorer Hardware Dynamic Calibration (v2)]")
    print(f"System Hardware: CPU = {prof['cpu_count']} cores, RAM = {prof['total_ram_gb']} GB (Available: {prof['available_ram_gb']} GB)")
    print(f"Optimal Allocation (Sequential Pipeline):")
    print(f"  - identification_workers: {prof['identification_workers']}")
    print(f"  - compute_threads:        {prof['compute_threads']} (strictly half of workers)")
    print(f"  - worker_memory_mb:       {prof['worker_memory_mb']} MB (~{round(prof['worker_memory_mb']/1024, 1)} GB)")
    print(f"  - result_cache_mb:        {prof['result_cache_mb']} MB")
    print(f"Configuration file written to: {out_file}")
    print("=" * 60)


if __name__ == "__main__":
    main()
