"""《LiDAR 与多模态 SLAM：从几何直觉到统一优化》全书五卷数值验证入口。

运行方式（独立运行，仅需 Python 3.10+ 与 NumPy，零 SciPy 依赖）：
    python3 run_all.py
"""

from __future__ import annotations

import json
from pathlib import Path
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))

import verify_vol1
import verify_vol2
import verify_vol3
import verify_vol4
import verify_vol5
import observe, check_estimation, check_matching, check_map, check_sensors


def main() -> int:
    volumes = [
        ("vol1", "卷一（第 1–5 章：数学、滤波与因子图地基）", verify_vol1.run),
        ("vol2", "卷二（第 6–7 章：Map 脊梁与索引演进）", verify_vol2.run),
        ("vol3", "卷三（第 8–11 章：前端几何、退化路标与多模态）", verify_vol3.run),
        ("vol4", "卷四（第 12–14 章：后端耦合、闭环与平面 BA）", verify_vol4.run),
        ("vol5", "卷五（第 15–18 章：动态、语义、3DGS 与评测）", verify_vol5.run),
    ]

    results: dict[str, dict] = {}
    timings_ms: dict[str, float] = {}
    t_total0 = time.perf_counter()

    for key, title, runner in volumes:
        print(f"\n--- {title} ---")
        t0 = time.perf_counter()
        results[key] = runner()
        timings_ms[key] = round((time.perf_counter() - t0) * 1000.0, 2)

    extra = {name: fn() for name, fn in [
        ("stereo_icp_vio", observe.verify_entry), ("gps_rtk_wheel", check_sensors.run),
        ("estimation", check_estimation.run), ("matching", check_matching.run),
        ("map", check_map.run)]}
    print("补充实验通过", json.dumps(extra, ensure_ascii=False, default=lambda x: x.tolist()))
    total_s = time.perf_counter() - t_total0
    total_chapters = sum(len(v) for v in results.values())
    assert total_chapters == 18, f"预期 18 章全部验证通过，实际为 {total_chapters}"

    print("\n=== 全书五卷共 18 章纯 NumPy 数值验证全部通过 ===")
    for key, title, _ in volumes:
        n_ch = len(results[key])
        print(f"  - {title}: {n_ch} 章通过，耗时 {timings_ms[key]:.2f} ms")
    print(f"  - 总计: {total_chapters} 章通过，总耗时 {total_s:.3f} s")
    print(json.dumps(results, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
