"""卷五（第 15–18 章）纯 NumPy 数值验证脚本（动态半静态、语义场景图、面元/3DGS/纹理、标定与评测）。

验证内容：
1. Ch15: 3D 自由空间射线穿空体素状态机（动态移走被驱逐 vs 遮挡静止墙零误删对照）。
2. Ch16: 停车场语义 SLAM 三策略定量对照——① 纯几何无语义被移动车辆拉偏；
         ② 纯语义盲删全 car 类别导致横向/轴向退化；③ 语义先验 + 射线穿空联合保留静止车辆、仅踢移动车。
3. Ch17: 512 纹素各向异性采样频带对照（8x64 vs 64x8 vs 64x64）。
4. Ch18: 标定与严格评测——1D 共享误差 NEES 一致性检验与 6-DoF 多维 NEES（chi2/d）校准对比。
"""

from __future__ import annotations

from itertools import product
import numpy as np


def _ray_voxels(origin: np.ndarray, hit: np.ndarray, voxel_m: float) -> list[tuple[int, int, int]]:
    vec = hit - origin
    dist = float(np.linalg.norm(vec))
    if dist <= 2.0 * voxel_m:
        return []
    n_steps = int(np.floor((dist - voxel_m) / (0.5 * voxel_m)))
    ts = np.linspace(0.5 * voxel_m, dist - 1.2 * voxel_m, max(1, n_steps))
    pts = origin[None, :] + (ts[:, None] / dist) * vec[None, :]
    vox = np.floor(pts / voxel_m).astype(np.int64)
    return list({(int(r[0]), int(r[1]), int(r[2])) for r in vox})


def verify_ch15() -> dict:
    """第 15 章（动态与半静态地图）：3D 自由空间射线穿空与遮挡保护对照。"""
    voxel_m = 0.5
    origin = np.array([0.0, 0.0, 0.0])
    wall_vox, cart_vox = (20, 0, 0), (10, 0, 0)
    static_hits = {wall_vox: 5, cart_vox: 3}
    free_clears: dict[tuple[int, int, int], int] = {}
    evicted: set[tuple[int, int, int]] = set()

    for _ in range(5):
        for v in _ray_voxels(origin, np.array([3.25, 0.25, 0.25]), voxel_m):
            free_clears[v] = free_clears.get(v, 0) + 1
    assert free_clears.get(wall_vox, 0) == 0

    for _ in range(2):
        for v in _ray_voxels(origin, np.array([10.25, 0.25, 0.25]), voxel_m):
            free_clears[v] = free_clears.get(v, 0) + 1
            if v in static_hits and free_clears[v] >= 2:
                evicted.add(v)
    assert cart_vox in evicted and wall_vox not in evicted

    res = {
        "wall_clears_under_occlusion": free_clears.get(wall_vox, 0),
        "cart_clears_after_leave": free_clears.get(cart_vox, 0),
        "evicted_voxels": sorted(list(evicted)),
    }
    print("[Ch15 PASS]", res)
    return res


def _jac_rows(pts: list[tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    return np.array([np.r_[np.cross(p, n), n] for p, n in pts], dtype=np.float64)


def _patch(center: np.ndarray, a: np.ndarray, b: np.ndarray, n: np.ndarray) -> list[tuple[np.ndarray, np.ndarray]]:
    return [(center + i * a + j * b, n) for i, j in product((-1.0, 0.0, 1.0), repeat=2)]


def verify_ch16() -> dict:
    """第 16 章（语义先验与场景图）：停车场纯几何 vs 纯语义盲删 vs 语义+射线穿空联合判别。"""
    ex, ey, ez = np.eye(3)
    bg_pts = (
        _patch(-ez, 4.0 * ex, 2.0 * ey, ez)
        + _patch(4.0 * ey, 4.0 * ex, ez, -ey)
        + _patch(-4.0 * ey, 4.0 * ex, ez, ey)
    )
    parked_cars = (
        _patch(np.array([6.0, -2.5, 0.0]), 0.4 * ey, 0.4 * ez, -ex)
        + _patch(np.array([10.0, 2.5, 0.0]), 0.4 * ey, 0.4 * ez, -ex)
        + _patch(np.array([-5.0, -2.5, 0.0]), 0.4 * ey, 0.4 * ez, ex)
        + _patch(np.array([-8.0, 2.5, 0.0]), 0.4 * ey, 0.4 * ez, ex)
    )
    moving_car_front = _patch(np.array([5.0, 0.0, 0.0]), 0.4 * ey, 0.4 * ez, -ex)

    P_pred = np.diag([0.02 ** 2] * 3 + [0.20 ** 2, 0.02 ** 2, 0.02 ** 2])
    P_inv = np.linalg.inv(P_pred)
    sigma_pt = 0.02

    def solve_case(pts_with_residuals: list[tuple[np.ndarray, np.ndarray, float]]) -> tuple[float, float, float]:
        J = _jac_rows([(p, n) for p, n, _ in pts_with_residuals])
        r = np.array([res for _, _, res in pts_with_residuals], dtype=np.float64)
        w = 1.0 / (sigma_pt ** 2)
        H_geom = w * (J.T @ J)
        lam_trans_min = float(np.linalg.eigvalsh(H_geom[3:, 3:])[0])
        H_post = P_inv + H_geom
        P_post = np.linalg.inv(H_post)
        dx = -np.linalg.solve(H_post, w * (J.T @ r))
        return round(float(dx[3] * 1000.0), 2), round(float(1000.0 * np.sqrt(P_post[3, 3])), 2), round(lam_trans_min, 2)

    case_no_sem = [(p, n, 0.0) for p, n in bg_pts + parked_cars] + [(p, n, float(n @ (.20*ex))) for p, n in moving_car_front]
    shift_geom_mm, std_geom_mm, lam_geom = solve_case(case_no_sem)

    case_blind_sem = [(p, n, 0.0) for p, n in bg_pts]
    shift_blind_mm, std_blind_mm, lam_blind = solve_case(case_blind_sem)

    # 策略 C 的输入已完成正确分类，本算例不验证在线检测器。
    case_joint = [(p, n, 0.0) for p, n in bg_pts + parked_cars]
    shift_joint_mm, std_joint_mm, lam_joint = solve_case(case_joint)

    assert abs(shift_geom_mm + 39.99) < 0.01
    assert solve_case([(p, -n, -r) for p,n,r in case_no_sem]) == solve_case(case_no_sem)
    assert lam_blind < 1e-6 and std_blind_mm > 199.0
    assert abs(shift_joint_mm) < 1e-6 and std_joint_mm < 5.0 and lam_joint > 1000.0

    res = {
        "pure_geom_poisoned": {"axial_shift_mm": shift_geom_mm, "axial_std_mm": std_geom_mm, "trans_H_min_eig": lam_geom},
        "blind_semantic_delete": {"axial_shift_mm": shift_blind_mm, "axial_std_mm": std_blind_mm, "trans_H_min_eig": lam_blind},
        "semantic_plus_raycast": {"axial_shift_mm": shift_joint_mm, "axial_std_mm": std_joint_mm, "trans_H_min_eig": lam_joint},
    }
    print("[Ch16 PASS]", res)
    return res


def verify_ch17() -> dict:
    """第 17 章（面元、3DGS 与自适应表观纹理）：512 纹素各向异性采样频带对照。"""
    terms = [(1, 0, 0.04, 0.1), (5, 0, 0.11, 0.5), (11, 0, 0.12, 1.2), (21, 0, 0.09, 0.7), (0, 2, 0.08, 0.25)]

    def field(u, v, nu=128, nv=128):
        return 0.5 + sum(a * np.sin(2 * np.pi * (ku * u + kv * v) + p) for ku, kv, a, p in terms if 2 * ku < nu and 2 * kv < nv)

    def sample(n):
        return (np.arange(n) + 0.5) / n

    u, v = np.meshgrid(sample(128), sample(128))
    truth = field(u, v)

    def interp(A, uq, vq):
        h, w = A.shape
        x, y = uq * w - 0.5, vq * h - 0.5
        i, j = np.floor(x).astype(int), np.floor(y).astype(int)
        r, s = x - i, y - j
        return (
            (1 - s) * ((1 - r) * A[j % h, i % w] + r * A[j % h, (i + 1) % w])
            + s * ((1 - r) * A[(j + 1) % h, i % w] + r * A[(j + 1) % h, (i + 1) % w])
        )

    tex_rows = []
    eps = 1e-5
    for nu, nv in ((8, 64), (16, 32), (32, 16), (64, 8), (64, 64)):
        uu, vv = np.meshgrid(sample(nu), sample(nv))
        A = field(uu, vv, nu, nv)
        pred = interp(A, u, v)
        rms = float(np.sqrt(np.mean((pred - truth) ** 2)))
        grad = (interp(A, u + eps, v) - interp(A, u - eps, v)) / (2.0 * eps)
        tex_rows.append((f"{nu}x{nv}", int(nu * nv), round(rms, 5), round(float(np.mean(grad ** 2)), 4)))

    # 验证等预算 512 纹素下 64x8 相比 8x64 显著降低 RMS 误差
    assert tex_rows[3][2] < 0.25 * tex_rows[0][2]

    res = {"anisotropic_texels": tex_rows}
    print("[Ch17 PASS]", res)
    return res


def verify_ch18() -> dict:
    """第 18 章（标定、严格评测与展望）：1D 共享误差 NEES 与 6-DoF 多维 NEES 一致性检验。"""
    rng = np.random.default_rng(55)
    m, sigma, tau = 100, 0.02, 0.01
    true_var = sigma ** 2 / m + tau ** 2
    naive_var = (sigma ** 2 + tau ** 2) / m
    errs = rng.normal(0.0, np.sqrt(true_var), size=2000)
    nees_cal = float(np.mean((errs ** 2) / true_var))
    nees_bad = float(np.mean((errs ** 2) / naive_var))
    np.testing.assert_allclose(nees_cal, 1.0, atol=0.1)
    assert nees_bad > 15.0

    # 6-DoF 相关协方差 NEES_norm = mean(e^T P^-1 e) / 6
    A = rng.normal(size=(6, 6))
    P_true = A @ A.T + np.eye(6)
    L_true = np.linalg.cholesky(P_true)
    samples = rng.normal(size=(2000, 6)) @ L_true.T
    P_overconf = 0.25 * P_true  # 低估标准差 2 倍 => NEES 放大 4 倍
    nees_6d_cal = float(np.mean(np.sum(samples * np.linalg.solve(P_true, samples.T).T, axis=1)) / 6.0)
    nees_6d_bad = float(np.mean(np.sum(samples * np.linalg.solve(P_overconf, samples.T).T, axis=1)) / 6.0)
    np.testing.assert_allclose(nees_6d_cal, 1.0, atol=0.08)
    np.testing.assert_allclose(nees_6d_bad, 4.0 * nees_6d_cal, rtol=1e-12)

    res = {
        "nees_calibrated_1d": round(nees_cal, 3),
        "nees_overconfident_1d": round(nees_bad, 2),
        "nees_calibrated_6d": round(nees_6d_cal, 3),
        "nees_overconfident_6d": round(nees_6d_bad, 3),
    }
    print("[Ch18 PASS]", res)
    return res


def run() -> dict:
    return {
        "ch15": verify_ch15(),
        "ch16": verify_ch16(),
        "ch17": verify_ch17(),
        "ch18": verify_ch18(),
    }


if __name__ == "__main__":
    run()
