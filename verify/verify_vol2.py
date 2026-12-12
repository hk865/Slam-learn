"""卷二（第 6–7 章）纯 NumPy 数值验证脚本（Map 脊梁：存储内容、可逆更新与空间索引演进）。

验证内容：
1. Ch06: 地图存什么与怎么改——匿名世界系混合重影 vs 可逆关键帧局部点云重投影消重影，
         以及大平面共享误差下 100 点有效标准差（10.198 mm vs 误当独立 2.236 mm）。
2. Ch07: 地图表征演进（KD-Tree vs 空间哈希 vs 可逆关键帧地图）——
         在 4000 点三维地图上对比全图暴力扫描、手写纯 NumPy KD-Tree 精确最近邻、空间哈希 27 邻域查找
         （平均 13.0 候选）及增量插入/位姿回环重投影可逆性。
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from verify_vol1 import make_three_patches


@dataclass
class _KDNode:
    axis: int | None
    split: float
    left: _KDNode | None
    right: _KDNode | None
    indices: np.ndarray | None


def _build_kdtree(pts: np.ndarray, idx: np.ndarray, leaf_size: int = 16) -> _KDNode:
    if len(idx) <= leaf_size:
        return _KDNode(axis=None, split=0.0, left=None, right=None, indices=idx)
    sub = pts[idx]
    axis = int(np.argmax(np.ptp(sub, axis=0)))
    order = np.argsort(sub[:, axis], kind="mergesort")
    sorted_idx = idx[order]
    mid = len(sorted_idx) // 2
    split = float(pts[sorted_idx[mid], axis])
    return _KDNode(
        axis=axis,
        split=split,
        left=_build_kdtree(pts, sorted_idx[:mid], leaf_size),
        right=_build_kdtree(pts, sorted_idx[mid:], leaf_size),
        indices=None,
    )


def _query_kdtree(node: _KDNode, pts: np.ndarray, q: np.ndarray, best_dist2: float, best_idx: int) -> tuple[float, int]:
    if node.indices is not None:
        diff = pts[node.indices] - q[None, :]
        d2 = np.sum(diff * diff, axis=1)
        loc = int(np.argmin(d2))
        val = float(d2[loc])
        if val < best_dist2:
            return val, int(node.indices[loc])
        return best_dist2, best_idx

    assert node.axis is not None and node.left is not None and node.right is not None
    delta = float(q[node.axis]) - node.split
    near, far = (node.left, node.right) if delta <= 0.0 else (node.right, node.left)
    best_dist2, best_idx = _query_kdtree(near, pts, q, best_dist2, best_idx)
    if delta * delta < best_dist2:
        best_dist2, best_idx = _query_kdtree(far, pts, q, best_dist2, best_idx)
    return best_dist2, best_idx


def verify_ch06() -> dict:
    """第 6 章（地图存什么与怎么改）：可逆关键帧重投影消重影 + 大平面共享先验误差上限。"""
    # 1. 匿名世界系混合体素无法拆帧 vs 关键帧局部系可逆重投影消重影
    wall_y0 = make_three_patches(200)[0]  # 200 pts on y=0
    drift = 0.25  # 第 200 帧产生 +0.25 m y 漂移
    pts_f10_w = wall_y0.copy()
    pts_f200_local = wall_y0.copy()  # 局部系无畸变点
    t_f200_old = np.array([0.0, drift, 0.0])
    pts_f200_w_old = pts_f200_local + t_f200_old

    mixed = np.vstack([pts_f10_w, pts_f200_w_old])
    mixed_thickness_mm = float(np.std(mixed[:, 1]) * 1000.0)

    # 关键帧局部系存储允许回环把 f200 位姿拉回 -0.25 m
    t_f200_new = np.array([0.0, 0.0, 0.0])
    pts_f200_w_new = pts_f200_local + t_f200_new
    reprojected = np.vstack([pts_f10_w, pts_f200_w_new])
    reprojected_thickness_mm = float(np.std(reprojected[:, 1]) * 1000.0)
    assert abs(mixed_thickness_mm - 125.0) < 1e-6 and reprojected_thickness_mm < 1e-9

    # 2. 地图平面共享误差上限 (m=100, sigma=20mm, tau=10mm)
    m, sigma, tau = 100, 0.02, 0.01
    C = (sigma ** 2) * np.eye(m) + (tau ** 2) * np.ones((m, m))
    info_corr = float(np.ones(m) @ np.linalg.solve(C, np.ones(m)))
    std_corr_mm = float(1000.0 / np.sqrt(info_corr))
    std_naive_mm = float(1000.0 * np.sqrt((sigma ** 2 + tau ** 2) / m))
    assert abs(std_corr_mm - 10.198) < 0.01 and abs(std_naive_mm - 2.236) < 0.01

    res = {
        "mixed_wall_std_mm": round(mixed_thickness_mm, 2),
        "reprojected_wall_std_mm": round(reprojected_thickness_mm, 6),
        "shared_std_mm": round(std_corr_mm, 3),
        "naive_indep_std_mm": round(std_naive_mm, 3),
    }
    print("[Ch06 PASS]", res)
    return res


def verify_ch07() -> dict:
    """第 7 章（地图表征演进）：KD-Tree vs 空间哈希 vs 可逆关键帧地图对比。"""
    rng = np.random.default_rng(33)
    pts_map = rng.uniform(-10.0, 10.0, size=(4000, 3))
    voxel_m = 1.0

    # 1. 空间哈希（O(1) 增量插入，27 邻域查询）
    grid: dict[tuple[int, int, int], list[int]] = {}
    for idx, cell in enumerate(np.floor(pts_map / voxel_m).astype(np.int64)):
        grid.setdefault((int(cell[0]), int(cell[1]), int(cell[2])), []).append(idx)

    # 2. 纯 NumPy KD-Tree（需批量构建树）
    kdtree = _build_kdtree(pts_map, np.arange(len(pts_map), dtype=np.int64), leaf_size=16)

    # 在表面附近生成 50 个查询点（扰动 0.20 m < 体素半径 0.50 m）
    queries = pts_map[:50] + rng.normal(0.0, 0.20, size=(50, 3))
    cand_counts = []
    for q in queries:
        best_exact = float(np.min(np.linalg.norm(pts_map - q, axis=1)))

        c = tuple(np.floor(q / voxel_m).astype(int))
        cands = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    cands.extend(grid.get((c[0] + dx, c[1] + dy, c[2] + dz), ()))
        cand_counts.append(len(cands))
        best_hash = float(np.min(np.linalg.norm(pts_map[cands] - q, axis=1)))
        np.testing.assert_allclose(best_hash, best_exact, atol=1e-12)

        best_d2, _ = _query_kdtree(kdtree, pts_map, q, float("inf"), -1)
        best_kd = float(np.sqrt(best_d2))
        np.testing.assert_allclose(best_kd, best_exact, atol=1e-12)

    # 3. 增量插入 & 位姿可逆性对照：新增 1 帧 200 点后触发 0.30 m 闭环修正
    new_local = rng.uniform(-2.0, 2.0, size=(200, 3)) * np.array([1.0, 0.0, 1.0])
    bad_offset = np.array([0.0, 0.30, 0.0])
    # 不可逆世界系哈希体素：按旧位姿写入后，若仅知体素均值无法分离旧点与新帧点
    pts_static_ref = rng.uniform(-2.0, 2.0, size=(200, 3)) * np.array([1.0, 0.0, 1.0])
    merged_irreversible = np.vstack([pts_static_ref, new_local + bad_offset])
    # 可逆关键帧地图：保留每帧局部点云与位姿引用，闭环将新帧位姿归零即可 O(1) 改位姿并重投影消除重影
    keyframe_poses = [np.zeros(3), bad_offset.copy()]
    keyframe_poses[1] = np.zeros(3)  # 回环更新位姿
    rebuilt_reversible = np.vstack([pts_static_ref + keyframe_poses[0], new_local + keyframe_poses[1]])
    assert float(np.std(merged_irreversible[:, 1]) * 1000.0) > 100.0
    assert float(np.std(rebuilt_reversible[:, 1]) * 1000.0) < 1e-9

    res = {
        "map_points": len(pts_map),
        "queries_verified": len(queries),
        "mean_27nn_candidates": round(float(np.mean(cand_counts)), 1),
        "kdtree_exact_match": True,
        "reversible_reprojection_wall_std_mm": round(float(np.std(rebuilt_reversible[:, 1]) * 1000.0), 6),
    }
    print("[Ch07 PASS]", res)
    return res


def run() -> dict:
    return {"ch06": verify_ch06(), "ch07": verify_ch07()}


if __name__ == "__main__":
    run()
