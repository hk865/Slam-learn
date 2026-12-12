"""卷三（第 8–11 章）纯 NumPy 数值验证脚本（前端几何匹配、共享面与退化路标、运动/地形先验、VIO 到 LIVO 补全）。

验证内容：
1. Ch08: Arun SVD + 反射修正 + 13 轮 ICP 收敛 + 180° 错误局部极小值对照、
         Bonnabel 周期墙面非交换极限与跨线假拉力、PCA 谱间隔与法向稳定性、
         VoxelMap 球坐标不确定度传播与曲率分裂准则。
2. Ch09: 10 标量二阶矩压缩与 Woodbury 3x3 共享面协方差消元、秩一更新选点（200 mm -> 12.0 mm）、
         移动 20 cm 横板骗过马氏门（0.9964）并致 -199.28 mm 假位移、隧道法向噪声引起虚假满秩。
3. Ch10: 100 ms 旋转扫描畸变与 IMU 去畸变、1° 倾角 1s 重力泄流漂移、坡角特征值 1-|cos(Delta)|、
         3° 缓坡误施地面重力先验被压扁（1.57 m -> 0.07 m）。
4. Ch11: 可变纹素 Schur 补 K/(1+K) 与直廊 LIVO 视觉自由度补全（200.0 mm -> 28.57 mm）。
"""

from __future__ import annotations

from itertools import product
import numpy as np
from verify_vol1 import exp_so3, log_so3, make_three_patches


def nearest_neighbors(src: np.ndarray, tgt: np.ndarray, chunk: int = 512) -> tuple[np.ndarray, np.ndarray]:
    n_src = len(src)
    dists = np.empty(n_src, dtype=np.float64)
    ids = np.empty(n_src, dtype=np.int64)
    tgt_sq = np.sum(tgt * tgt, axis=1)[None, :]
    for s0 in range(0, n_src, chunk):
        s1 = min(n_src, s0 + chunk)
        block = src[s0:s1]
        src_sq = np.sum(block * block, axis=1)[:, None]
        sq = np.maximum(0.0, src_sq + tgt_sq - 2.0 * (block @ tgt.T))
        idx = np.argmin(sq, axis=1)
        ids[s0:s1] = idx
        dists[s0:s1] = np.sqrt(sq[np.arange(s1 - s0), idx])
    return dists, ids


def arun_svd(p: np.ndarray, q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    mu_p, mu_q = p.mean(axis=0), q.mean(axis=0)
    U, s, Vt = np.linalg.svd((p - mu_p).T @ (q - mu_q))
    if s[1] <= 1e-12:
        raise ValueError("点集接近共线退化")
    det_fix = float(np.sign(np.linalg.det(Vt.T @ U.T)))
    R_est = Vt.T @ np.diag([1.0, 1.0, det_fix]) @ U.T
    return R_est, mu_q - R_est @ mu_p


def fh_periodic(u: np.ndarray | float, h: float, beta: float = 0.30) -> np.ndarray | float:
    unit = np.asarray(u) / h - beta
    return 0.5 * (h * (unit - np.rint(unit))) ** 2


def verify_ch08() -> dict:
    """第 8 章（几何与匹配演进）：ICP 收敛与错峰、周期墙面跨线假拉力与极限、PCA 谱间隔、球坐标传播。"""
    R_true = exp_so3(np.array([0.0, 0.0, np.pi / 2.0]))
    t_true = np.array([1.0, 2.0, 1.0])
    wall, floor, side = make_three_patches(512)
    q = np.vstack([wall, floor, side])
    p = (q - t_true) @ R_true

    R_svd, t_svd = arun_svd(p, q)
    np.testing.assert_allclose(R_svd, R_true, atol=1e-10)
    np.testing.assert_allclose(t_svd, t_true, atol=1e-10)

    # 反射修正
    p_pl = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [1.0, 1.0, 0.0]])
    q_pl = np.array([[0.0, 0.0, 0.0], [0.0, 2.0, 0.0], [2.0, 0.0, 0.0], [1.0, 1.0, 0.0]])
    np.testing.assert_allclose(np.linalg.det(arun_svd(p_pl, q_pl)[0]), 1.0, atol=1e-12)

    # 小扰动未知对应 ICP
    R_cur = R_true @ exp_so3(np.array([0.03, -0.04, 0.12]))
    t_cur = t_true + np.array([0.08, -0.05, 0.06])
    prev_ids = None
    rmse_hist = []
    for _ in range(40):
        d, ids = nearest_neighbors(p @ R_cur.T + t_cur, q)
        rmse_hist.append(float(np.sqrt(np.mean(d * d))))
        if prev_ids is not None and np.array_equal(ids, prev_ids):
            break
        R_cur, t_cur = arun_svd(p, q[ids])
        prev_ids = ids
    assert np.diff(rmse_hist).max() < 1e-12
    np.testing.assert_allclose(R_cur, R_true, atol=1e-10)

    # 180° 错误不动点
    R_bad = R_true @ exp_so3(np.array([0.0, 0.0, np.pi]))
    t_bad = t_true + np.array([0.2, 0.2, 0.0])
    prev_bad = None
    for _ in range(60):
        d_bad, ids_bad = nearest_neighbors(p @ R_bad.T + t_bad, q)
        if prev_bad is not None and np.array_equal(ids_bad, prev_bad):
            break
        R_bad, t_bad = arun_svd(p, q[ids_bad])
        prev_bad = ids_bad
    bad_rot_deg = float(np.degrees(np.linalg.norm(log_so3(R_true.T @ R_bad))))
    bad_trans_m = float(np.linalg.norm(t_bad - t_true))
    bad_rmse_m = float(np.sqrt(np.mean(d_bad * d_bad)))
    assert bad_rot_deg > 90.0 and bad_trans_m > 1.0 and bad_rmse_m < 0.1

    # Bonnabel 周期墙面非交换极限 & 跨线假拉力
    ex = np.array([1.0, 0.0, 0.0])
    limit_rows = []
    for h in (0.20, 0.05, 0.01):
        span = 0.60 if h == 0.01 else 1.20
        n = round(span / h)
        x, z = np.meshgrid((np.arange(n) + 0.5) * h, (np.arange(n) + 0.5) * h)
        X, Z = np.meshgrid((np.arange(-n, 2 * n) + 0.8) * h, (np.arange(n) + 0.5) * h)
        pw = np.c_[x.ravel(), np.zeros(x.size), z.ravel()]
        qw = np.c_[X.ravel(), np.zeros(X.size), Z.ravel()]

        def meas(u: float) -> tuple[float, float]:
            dist, idx = nearest_neighbors(pw + u * ex, qw)
            cost = 0.5 * float(np.mean(dist * dist))
            np.testing.assert_allclose(cost, fh_periodic(u, h, 0.30), atol=1e-11)
            return cost, float(np.mean(qw[idx, 0] - pw[:, 0]))

        e0, mean_shift = meas(0.0)
        d2_micro = (meas(0.05 * h)[0] - 2.0 * e0 + meas(-0.05 * h)[0]) / ((0.05 * h) ** 2)
        d2_macro = (meas(0.073)[0] - 2.0 * e0 + meas(-0.073)[0]) / (0.073 ** 2)
        np.testing.assert_allclose(mean_shift, 0.30 * h, atol=1e-12)
        limit_rows.append((h, int(x.size), round(mean_shift, 5), round(d2_micro, 6), round(d2_macro, 6)))

    h = 0.05
    x, z = np.meshgrid((np.arange(40) + 0.5) * h, (np.arange(40) + 0.5) * h)
    X, Z = np.meshgrid((np.arange(-40, 80) + 0.2) * h, (np.arange(40) + 0.5) * h)
    a = np.c_[x.ravel(), np.zeros(x.size), z.ravel()]
    b = np.c_[X.ravel(), np.zeros(X.size), Z.ravel()]
    _, idx_flip = nearest_neighbors(a, b)
    flip_shift = float(np.mean(b[idx_flip, 0] - a[:, 0]))
    np.testing.assert_allclose(flip_shift, -0.015, atol=1e-12)

    # PCA 谱间隔法向抖动
    rng = np.random.default_rng(7)
    C_sheet, C_rod = np.diag([1.0, 0.8, 0.001]), np.diag([1.0, 0.002, 0.001])
    sheet_ang, rod_ang = [], []
    for _ in range(200):
        E = rng.normal(0.0, 0.002, size=(3, 3))
        E = 0.5 * (E + E.T)
        sheet_ang.append(float(np.degrees(np.arccos(min(1.0, abs(np.linalg.eigh(C_sheet + E)[1][2, 0]))))))
        rod_ang.append(float(np.degrees(np.arccos(min(1.0, abs(np.linalg.eigh(C_rod + E)[1][2, 0]))))))

    # VoxelMap 球坐标不确定度传播 & 曲率分裂
    sig_r, sig_ang = 0.02, np.radians(0.05)
    cov_ratios = [(d_v, round(d_v * sig_ang * 1000.0, 3), round(((d_v * sig_ang) ** 2) / (sig_r ** 2), 4)) for d_v in (5.0, 30.0)]
    l_max = float(np.sqrt(2.0 * 0.01 / 0.5))

    res = {
        "n_points": int(len(q)),
        "icp_iters": int(len(rmse_hist)),
        "icp_init_rmse_m": round(rmse_hist[0], 6),
        "icp_final_rmse_m": round(rmse_hist[-1], 10),
        "bad_init_trap_rot_deg": round(bad_rot_deg, 2),
        "bad_init_trap_trans_m": round(bad_trans_m, 4),
        "bad_init_trap_rmse_m": round(bad_rmse_m, 4),
        "limit_rows": limit_rows,
        "flip_phase_shift_m": round(flip_shift, 4),
        "sheet_normal_jitter_deg": round(float(np.mean(sheet_ang)), 3),
        "rod_normal_jitter_deg": round(float(np.mean(rod_ang)), 2),
        "voxelmap_tangential_std_mm_at_5m_30m": cov_ratios,
        "curvature_patch_radius_m": round(l_max, 2),
    }
    print("[Ch08 PASS]", res)
    return res


def _jac_rows(pts: list[tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    return np.array([np.r_[np.cross(p, n), n] for p, n in pts], dtype=np.float64)


def _patch(center: np.ndarray, a: np.ndarray, b: np.ndarray, n: np.ndarray) -> list[tuple[np.ndarray, np.ndarray]]:
    return [(center + i * a + j * b, n) for i, j in product((-1.0, 0.0, 1.0), repeat=2)]


def verify_ch09() -> dict:
    """第 9 章（共享面、信息选点与广义退化路标）：10 标量矩 + Woodbury 3x3 消元、秩一选点、移动横板欺骗、虚假满秩。"""
    m, sigma, tau = 100, 0.02, 0.01
    rng = np.random.default_rng(23)
    p = rng.normal(size=(m, 3))
    w = rng.uniform(0.2, 1.0, size=m)
    z = np.column_stack([p, np.ones(m)])
    M = z.T @ (w[:, None] * z)

    R, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    R[:, 0] *= np.linalg.det(R)
    t = rng.normal(size=3)
    alpha = np.radians(10.0)
    u = np.array([np.cos(alpha), 0.0, np.sin(alpha)])
    n = np.array([-np.sin(alpha), 0.0, np.cos(alpha)])
    ey = np.array([0.0, 1.0, 0.0])
    q0 = np.array([0.0, 0.0, -0.8])

    B = np.zeros((6, 4))
    B[:3, :3] = np.cross(R.T @ n, np.eye(3))
    B[3:, 3] = n
    J_pt = np.column_stack([np.cross(p, R.T @ n), np.tile(n, (m, 1))])
    np.testing.assert_allclose(B @ M @ B.T, J_pt.T @ (w[:, None] * J_pt), atol=1e-10)

    E_tan = np.column_stack([ey, u])
    F = np.vstack([np.column_stack([R.T @ E_tan, np.zeros(3)]), np.r_[(t - q0) @ E_tan, -1.0]])
    Sigma_pi = np.diag([0.03 ** 2, 0.04 ** 2, 0.05 ** 2])
    U = np.column_stack([(p @ R.T + t - q0) @ E_tan, -np.ones(m)])
    C_full = np.diag(1.0 / w) + U @ Sigma_pi @ U.T
    M_eff = M - M @ F @ np.linalg.solve(np.linalg.inv(Sigma_pi) + F.T @ M @ F, F.T @ M)
    woodbury_err = float(np.max(np.abs(B @ M_eff @ B.T - J_pt.T @ np.linalg.solve(C_full, J_pt))))
    assert woodbury_err < 1e-10

    # 秩一选点 + 移动 20 cm 横板欺骗
    ex, ez = np.array([1.0, 0.0, 0.0]), np.array([0.0, 0.0, 1.0])
    P_pred = np.diag([0.02 ** 2] * 3 + [0.20 ** 2, 0.02 ** 2, 0.02 ** 2])
    C9 = (sigma ** 2) * np.eye(9) + (tau ** 2) * np.ones((9, 9))
    wall_pts = _patch(2.0 * ey, ex, ez, ey)
    panel_pts = _patch(4.0 * ex, ey, ez, ex)
    v_x = np.r_[np.zeros(3), ex]

    def post_std_mm(pts_l) -> float:
        J = _jac_rows(pts_l)
        y = J @ P_pred @ v_x
        return float(1000.0 * np.sqrt(max(0.0, float(v_x @ P_pred @ v_x) - float(y @ np.linalg.solve(C9 + J @ P_pred @ J.T, y)))))

    wall_std = post_std_mm(wall_pts)
    panel_std = post_std_mm(panel_pts)
    moving = [(pt + 0.20 * ex, nm) for pt, nm in panel_pts]
    J_m = _jac_rows(moving)
    S = C9 + J_m @ P_pred @ J_m.T
    r_m = np.full(9, 0.20)
    shift = -P_pred @ J_m.T @ np.linalg.solve(S, r_m)
    mahal_sq = float(r_m @ np.linalg.solve(S, r_m))

    # 隧道法向噪声致虚假满秩
    rng_n = np.random.default_rng(99)
    n_pts, sigma_n = 400, 0.02
    N_noisy = []
    for _ in range(n_pts):
        th = rng_n.uniform(0.0, 2.0 * np.pi)
        nc = np.array([0.0, np.cos(th), np.sin(th)]) + rng_n.normal(0.0, sigma_n, size=3)
        N_noisy.append(nc / np.linalg.norm(nc))
    N_arr = np.array(N_noisy)
    lam_min_fake = float(np.linalg.eigvalsh(N_arr.T @ N_arr)[0])
    assert lam_min_fake > 0.5 * (n_pts * sigma_n ** 2)

    res = {
        "moment_woodbury_max_err": woodbury_err,
        "rank1_wall_axial_std_mm": round(wall_std, 2),
        "rank1_panel_axial_std_mm": round(panel_std, 2),
        "moving_panel_shift_mm": round(float(shift[3] * 1000.0), 2),
        "moving_panel_mahal_sq": round(mahal_sq, 4),
        "fake_full_rank_lambda_min": round(lam_min_fake, 4),
        "expected_noise_floor": round(n_pts * (sigma_n ** 2), 4),
    }
    print("[Ch09 PASS]", res)
    return res


def verify_ch10() -> dict:
    """第 10 章（运动畸变与地形/重力先验）：100 ms 去畸变、重力泄流、坡角特征值与 3° 长坡道压扁陷阱。"""
    # 1. 100 ms 去畸变
    dt_scan, v_lin, omega_z, r_arm = 0.100, 3.0, np.radians(120.0), 3.6
    rng = np.random.default_rng(11)
    taus = np.linspace(0.0, dt_scan, 360)
    q_world = np.column_stack([np.full(360, r_arm), rng.uniform(-2.0, 2.0, 360), rng.uniform(0.0, 2.0, 360)])
    R_end = exp_so3(np.array([0.0, 0.0, omega_z * dt_scan]))
    t_end = np.array([v_lin * dt_scan, 0.0, 0.0])
    pts_lidar, pts_deskew = np.zeros_like(q_world), np.zeros_like(q_world)
    for i, tau in enumerate(taus):
        Ri = exp_so3(np.array([0.0, 0.0, omega_z * tau]))
        ti = np.array([v_lin * tau, 0.0, 0.0])
        pts_lidar[i] = Ri.T @ (q_world[i] - ti)
        pts_deskew[i] = (R_end.T @ Ri) @ pts_lidar[i] + R_end.T @ (ti - t_end)
    skew_rmse = float(np.sqrt(np.mean(np.sum((pts_lidar @ R_end.T + t_end - q_world) ** 2, axis=1))))
    deskew_rmse = float(np.sqrt(np.mean(np.sum((pts_deskew @ R_end.T + t_end - q_world) ** 2, axis=1))))
    assert skew_rmse > 0.4 and deskew_rmse < 1e-12

    # 2. 1° 倾角 1s 漂移
    g = 9.81
    dv_leak = float(g * np.sin(np.radians(1.0)))
    dp_leak = 0.5 * dv_leak

    # 3. 坡角特征值与 3° 长坡压扁
    ramp_eigs = {
        deg: round(
            float(
                np.linalg.eigvalsh(
                    np.array([[0.0, 1.0], [-np.sin(np.radians(deg)), np.cos(np.radians(deg))]]).T
                    @ np.array([[0.0, 1.0], [-np.sin(np.radians(deg)), np.cos(np.radians(deg))]])
                )[0]
            ),
            6,
        )
        for deg in (5, 10, 90)
    }
    n_kfs, ds, slope_rad = 31, 1.0, np.radians(3.0)
    z_true_end = float((n_kfs - 1) * ds * np.sin(slope_rad))
    sigma_odom_p, sigma_g, cauchy_c2 = 0.015, 0.02, 9.0
    w_cauchy = 1.0 / (1.0 + ((slope_rad / sigma_g) ** 2) / cauchy_c2)
    H_p = np.zeros((n_kfs - 1, n_kfs - 1))
    b_p = np.zeros(n_kfs - 1)
    for k in range(1, n_kfs):
        i = k - 1
        target_diff = slope_rad if k == 1 else 0.0
        wo = 1.0 / (sigma_odom_p ** 2)
        if i == 0:
            H_p[0, 0] += wo
            b_p[0] += wo * target_diff
        else:
            H_p[i, i] += wo
            H_p[i - 1, i - 1] += wo
            H_p[i, i - 1] -= wo
            H_p[i - 1, i] -= wo
            b_p[i] += wo * target_diff
            b_p[i - 1] -= wo * target_diff
        H_p[i, i] += w_cauchy / (sigma_g ** 2)
    z_flat = float(np.sum(ds * np.sin(np.linalg.solve(H_p, b_p))))
    assert z_true_end > 1.5 and z_flat < 0.1

    res = {
        "linear_disp_m": round(v_lin * dt_scan, 4),
        "rot_chord_m": round(float(r_arm * np.sin(omega_z * dt_scan)), 4),
        "raw_skew_rmse_m": round(skew_rmse, 4),
        "deskewed_rmse_m": deskew_rmse,
        "one_deg_tilt_1s_vel_drift_mps": round(dv_leak, 4),
        "one_deg_tilt_1s_pos_drift_m": round(dp_leak, 4),
        "ramp_min_eigs": ramp_eigs,
        "true_3deg_30m_end_z_m": round(z_true_end, 3),
        "flattened_end_z_m": round(z_flat, 3),
    }
    print("[Ch10 PASS]", res)
    return res


def verify_ch11() -> dict:
    """第 11 章（VIO 到 LIVO 自由度补全）：可变纹素 Schur 补 K/(1+K) 与直廊视觉轴向补全。"""
    gx = np.array([2.0, -1.0, 3.0, -4.0])
    J_cur, J_ref = np.column_stack([gx, -np.eye(4)]), np.column_stack([np.zeros(4), -np.eye(4)])
    schur_ratios = {}
    for K in (0, 1, 3, 9):
        H = J_cur.T @ J_cur + K * (J_ref.T @ J_ref)
        Heff = float(H[0, 0] - H[0, 1:] @ np.linalg.solve(H[1:, 1:], H[1:, 0]))
        ratio = Heff / float(H[0, 0])
        np.testing.assert_allclose(ratio, K / (1.0 + K), atol=1e-12)
        schur_ratios[K] = round(ratio, 4)

    P_pred_x = 0.20 ** 2
    std_lidar_mm = float(1000.0 * np.sqrt(P_pred_x))
    info_vis_x = 0.75 * (800.0 ** 2) / 4.0 * 0.01
    std_livo_mm = float(1000.0 / np.sqrt(1.0 / P_pred_x + info_vis_x))
    assert std_lidar_mm > 199.0 and std_livo_mm < 30.0

    res = {
        "schur_info_ratios": schur_ratios,
        "corridor_x_std_lidar_only_mm": round(std_lidar_mm, 2),
        "corridor_x_std_with_visual_mm": round(std_livo_mm, 2),
    }
    print("[Ch11 PASS]", res)
    return res


def run() -> dict:
    return {
        "ch08": verify_ch08(),
        "ch09": verify_ch09(),
        "ch10": verify_ch10(),
        "ch11": verify_ch11(),
    }


if __name__ == "__main__":
    run()
