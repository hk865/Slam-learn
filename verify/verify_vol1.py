"""卷一（第 1–5 章）纯 NumPy 数值验证脚本（全书数学与优化地基）。

验证内容：
1. Ch01: 统一残差视角下的 6 类理想几何秩变化与 1D 标定/过自信 NEES 评测口径对照。
2. Ch02: SO(3) 指数/对数映射往返误差（< 1e-12）、罗德里格斯解析导数与右雅可比 Jr(phi) 数值有限差分（< 1e-6）、
         右扰动 6-DoF Gauss-Newton 二次收敛。
3. Ch03: 点云弹簧网络信息矩阵 H = J^T W J 最小特征值与长廊退化子空间对齐验证（含补面满秩恢复）。
4. Ch04: 1D 两把尺子解析卡尔曼与高斯 MAP 闭合解等价（< 1e-12）；
         3D 姿态观测（m=300 维残差、n=6 维误差状态）单步 EKF/ESKF vs 迭代 ESIKF 收敛精度对照，
         以及 Woodbury 降维更新与标准大矩阵增益更新向量数值等价（< 1e-11）和 m=1000, d=18 矩阵验证。
5. Ch05: 3 帧因子图（先验 + 里程计 + 回环）全图联合求解 vs Schur 补边缘化第 0 帧后求解剩下 2 帧（差 < 1e-11）。
"""

from __future__ import annotations

from itertools import product
import numpy as np


def hat(v: np.ndarray) -> np.ndarray:
    x, y, z = np.asarray(v, dtype=np.float64)
    return np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]], dtype=np.float64)


def vee(M: np.ndarray) -> np.ndarray:
    return np.array([M[2, 1], M[0, 2], M[1, 0]], dtype=np.float64)


def exp_so3(phi: np.ndarray) -> np.ndarray:
    """SO(3) 指数映射（小角采用泰勒展开避免浮点相消）。"""
    phi = np.asarray(phi, dtype=np.float64)
    theta = float(np.linalg.norm(phi))
    K = hat(phi)
    if theta < 1e-4:
        t2 = theta * theta
        a = 1.0 - t2 / 6.0 + (t2 * t2) / 120.0
        b = 0.5 - t2 / 24.0 + (t2 * t2) / 720.0
        return np.eye(3) + a * K + b * (K @ K)
    t2 = theta * theta
    return np.eye(3) + (np.sin(theta) / theta) * K + ((1.0 - np.cos(theta)) / t2) * (K @ K)


def log_so3(R: np.ndarray) -> np.ndarray:
    """SO(3) 对数映射（采用 atan2 与近 pi 特征分支以保证全角度高精度）。"""
    R = np.asarray(R, dtype=np.float64)
    skew = vee(R - R.T)
    sin_norm = 0.5 * float(np.linalg.norm(skew))
    cos_val = 0.5 * (float(np.trace(R)) - 1.0)
    theta = float(np.arctan2(sin_norm, cos_val))
    if theta < 1e-4:
        t2 = theta * theta
        inv_sinc = 1.0 + t2 / 6.0 + 7.0 * (t2 * t2) / 360.0
        return 0.5 * inv_sinc * skew
    if np.pi - theta < 1e-5:
        eigvals, eigvecs = np.linalg.eigh(R)
        axis = eigvecs[:, int(np.argmax(eigvals))]
        if float(axis @ skew) < 0.0:
            axis = -axis
        return theta * axis
    return (theta / (2.0 * np.sin(theta))) * skew


def right_jacobian_so3(phi: np.ndarray) -> np.ndarray:
    """SO(3) 右雅可比 Jr(phi)。"""
    phi = np.asarray(phi, dtype=np.float64)
    theta = float(np.linalg.norm(phi))
    K = hat(phi)
    if theta < 1e-4:
        t2 = theta * theta
        c1 = 0.5 - t2 / 24.0 + (t2 * t2) / 720.0
        c2 = 1.0 / 6.0 - t2 / 120.0 + (t2 * t2) / 5040.0
        return np.eye(3) - c1 * K + c2 * (K @ K)
    t2 = theta * theta
    return np.eye(3) - ((1.0 - np.cos(theta)) / t2) * K + ((theta - np.sin(theta)) / (t2 * theta)) * (K @ K)


def right_jacobian_inv_so3(phi: np.ndarray) -> np.ndarray:
    """SO(3) 右雅可比逆矩阵 Jr^{-1}(phi)。"""
    phi = np.asarray(phi, dtype=np.float64)
    theta = float(np.linalg.norm(phi))
    K = hat(phi)
    if theta < 1e-4:
        t2 = theta * theta
        coeff = 1.0 / 12.0 + t2 / 720.0 + (t2 * t2) / 30240.0
        return np.eye(3) + 0.5 * K + coeff * (K @ K)
    coeff = (1.0 / (theta * theta)) - (1.0 + np.cos(theta)) / (2.0 * theta * np.sin(theta))
    return np.eye(3) + 0.5 * K + coeff * (K @ K)


def make_three_patches(n_per_patch: int = 512) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    rng = np.random.default_rng(20261212)
    ex, ey, ez = np.eye(3)
    return (
        rng.uniform(0.0, 2.0, size=(n_per_patch, 3)) * (1.0 - ey),
        rng.uniform(0.0, 2.0, size=(n_per_patch, 3)) * (1.0 - ez),
        rng.uniform(0.0, 2.0, size=(n_per_patch, 3)) * (1.0 - ex),
    )


def _jac_rows(pts: list[tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    return np.array([np.r_[np.cross(p, n), n] for p, n in pts], dtype=np.float64)


def _patch(center: np.ndarray, a: np.ndarray, b: np.ndarray, n: np.ndarray) -> list[tuple[np.ndarray, np.ndarray]]:
    return [(center + i * a + j * b, n) for i, j in product((-1.0, 0.0, 1.0), repeat=2)]


def verify_ch01() -> dict:
    """第 1 章（总纲）：场景退化秩路标 + 评测置信度一致性（NEES）演示。"""
    ex, ey, ez = np.eye(3)
    alpha10 = np.radians(10.0)
    u10 = ex * np.cos(alpha10) + ez * np.sin(alpha10)
    n10 = -ex * np.sin(alpha10) + ez * np.cos(alpha10)
    floor = _patch(-ez, 3.0 * ex, ey, ez)
    ramp = _patch(-n10, 3.0 * u10, ey, n10)
    walls = _patch(2.0 * ey, 3.0 * ex, ez, ey) + _patch(-2.0 * ey, 3.0 * ex, ez, -ey)
    hall = floor + walls
    panel = _patch(4.0 * ex, ey, ez, ex)
    tube = []
    for theta in np.arange(12) * np.pi / 6.0:
        rad = np.cos(theta) * ey + np.sin(theta) * ez
        tube += [(x_v * ex + 2.0 * rad, rad) for x_v in (-3.0, 0.0, 3.0)]

    G_grav = np.eye(6)[:2]
    ranks = {}
    for name, pts, expected in (
        ("floor", floor, (3, 3)),
        ("ramp", ramp, (3, 4)),
        ("ramp_walls", ramp + walls, (5, 5)),
        ("corridor", hall, (5, 5)),
        ("tube", tube, (4, 5)),
        ("corridor_panel", hall + panel, (6, 6)),
    ):
        J = _jac_rows(pts)
        r_pair = (int(np.linalg.matrix_rank(J, tol=1e-9)), int(np.linalg.matrix_rank(np.vstack([J, G_grav]), tol=1e-9)))
        assert r_pair == expected
        ranks[name] = r_pair

    rng = np.random.default_rng(55)
    m, sigma, tau = 100, 0.02, 0.01
    true_var = sigma ** 2 / m + tau ** 2
    naive_var = (sigma ** 2 + tau ** 2) / m
    errs = rng.normal(0.0, np.sqrt(true_var), size=2000)
    nees_cal = float(np.mean((errs ** 2) / true_var))
    nees_bad = float(np.mean((errs ** 2) / naive_var))
    np.testing.assert_allclose(nees_cal, 1.0, atol=0.1)
    assert nees_bad > 15.0

    res = {"ranks": ranks, "nees_calibrated_1d": round(nees_cal, 3), "nees_overconfident_1d": round(nees_bad, 2)}
    print("[Ch01 PASS]", res)
    return res


def verify_ch02() -> dict:
    """第 2 章（运动学与李代数）：Exp/Log 往返、罗德里格斯解析导数与右雅可比有限差分、6-DoF GN 二次收敛。"""
    # 1. 多尺度 Exp/Log 往返误差 < 1e-12
    test_phis = [
        np.array([1e-8, -2e-8, 3e-8]),
        np.array([0.3, -0.4, 0.7]),
        np.array([1.6, -1.1, 0.85]),
        np.array([0.0, 0.0, np.pi - 1e-3]),
    ]
    roundtrip_phi_errs = []
    roundtrip_R_errs = []
    for phi in test_phis:
        R = exp_so3(phi)
        assert abs(float(np.linalg.det(R)) - 1.0) < 1e-12
        np.testing.assert_allclose(R.T @ R, np.eye(3), atol=1e-12)
        phi_rec = log_so3(R)
        R_rec = exp_so3(phi_rec)
        err_phi = float(np.max(np.abs(phi_rec - phi)))
        err_R = float(np.max(np.abs(R_rec - R)))
        assert err_phi < 1e-12 and err_R < 1e-12
        roundtrip_phi_errs.append(err_phi)
        roundtrip_R_errs.append(err_R)

    # 2. 罗德里格斯解析导数 d(Exp(phi) p)/d(phi) = -R(phi) [p]_x Jr(phi) 与右雅可比有限差分 < 1e-6
    phi0 = np.array([0.3, -0.4, 0.7])
    p_vec = np.array([1.2, -0.7, 2.1])
    eps = 1e-7
    R0 = exp_so3(phi0)
    Jr_ana = right_jacobian_so3(phi0)
    Jr_num = np.zeros((3, 3))
    J_rot_pt_ana = -R0 @ hat(p_vec) @ Jr_ana
    J_rot_pt_num = np.zeros((3, 3))
    for k in range(3):
        dphi = np.zeros(3)
        dphi[k] = eps
        Jr_num[:, k] = log_so3(R0.T @ exp_so3(phi0 + dphi)) / eps
        J_rot_pt_num[:, k] = (exp_so3(phi0 + dphi) @ p_vec - exp_so3(phi0 - dphi) @ p_vec) / (2.0 * eps)

    jr_max_err = float(np.max(np.abs(Jr_ana - Jr_num)))
    rodrigues_jac_err = float(np.max(np.abs(J_rot_pt_ana - J_rot_pt_num)))
    assert jr_max_err < 1e-6 and rodrigues_jac_err < 1e-6
    np.testing.assert_allclose(Jr_ana @ right_jacobian_inv_so3(phi0), np.eye(3), atol=1e-12)

    # 3. 右扰动 6-DoF Gauss-Newton 二次收敛
    R_true = exp_so3(np.array([0.0, 0.0, np.pi / 2.0]))
    t_true = np.array([1.0, 2.0, 1.0])
    wall, floor, side = make_three_patches(256)
    q = np.vstack([wall, floor, side])
    p = (q - t_true) @ R_true
    yaw_err = np.radians(10.0)
    R_est = R_true @ exp_so3(np.array([0.0, 0.0, yaw_err]))
    t_est = t_true + np.array([0.25, -0.15, 0.10])
    err_angles, step_angles = [], []
    for _ in range(6):
        rot_err_deg = float(np.degrees(np.linalg.norm(log_so3(R_true.T @ R_est))))
        err_angles.append(rot_err_deg)
        if rot_err_deg < 1e-10 and float(np.linalg.norm(t_est - t_true)) < 1e-10:
            break
        n = len(p)
        r = (p @ R_est.T + t_est - q).reshape(-1)
        J = np.zeros((3 * n, 6), dtype=np.float64)
        for i in range(n):
            J[3 * i : 3 * i + 3, :3] = -R_est @ hat(p[i])
            J[3 * i : 3 * i + 3, 3:] = np.eye(3)
        step = np.linalg.solve(J.T @ J, -(J.T @ r))
        step_angles.append(float(np.degrees(np.linalg.norm(step[:3]))))
        R_est = R_est @ exp_so3(step[:3])
        t_est = t_est + step[3:]
    assert abs(step_angles[0] - np.degrees(np.sin(yaw_err))) < 0.05
    np.testing.assert_allclose(R_est, R_true, atol=1e-10)

    res = {
        "exp_log_roundtrip_max_err": max(max(roundtrip_phi_errs), max(roundtrip_R_errs)),
        "jr_num_max_err": jr_max_err,
        "rodrigues_jac_max_err": rodrigues_jac_err,
        "err_angles_deg": [round(float(x), 6) for x in err_angles],
        "first_step_deg": round(step_angles[0], 4),
    }
    print("[Ch02 PASS]", res)
    return res


def verify_ch03() -> dict:
    """第 3 章（非线性最小二乘与退化）：点云弹簧网络信息矩阵 H=J^T W J 最小特征值与长廊退化子空间对齐。"""
    # 构造沿斜向 35° 延伸的非轴对齐三维长廊（地面 + 左右侧墙），验证 H 的零空间与长廊轴向严格对齐
    yaw_corr = np.radians(35.0)
    u_ax = np.array([np.cos(yaw_corr), np.sin(yaw_corr), 0.0])
    v_lat = np.array([-np.sin(yaw_corr), np.cos(yaw_corr), 0.0])
    ez = np.array([0.0, 0.0, 1.0])

    floor = _patch(-1.0 * ez, 4.0 * u_ax, 1.5 * v_lat, ez)
    wall_l = _patch(2.0 * v_lat, 4.0 * u_ax, 1.0 * ez, -v_lat)
    wall_r = _patch(-2.0 * v_lat, 4.0 * u_ax, 1.0 * ez, v_lat)
    corridor_pts = floor + wall_l + wall_r

    rng = np.random.default_rng(303)
    weights = rng.uniform(0.5, 2.0, size=len(corridor_pts)) / (0.02 ** 2)
    J_corr = _jac_rows(corridor_pts)
    H_corr = J_corr.T @ (weights[:, None] * J_corr)

    eigvals, eigvecs = np.linalg.eigh(H_corr)
    v_deg_true = np.r_[np.zeros(3), u_ax]
    subspace_alignment = abs(float(eigvecs[:, 0] @ v_deg_true))
    assert float(eigvals[0]) < 1e-9 and float(eigvals[1]) > 100.0
    assert subspace_alignment > 1.0 - 1e-12

    # 补充远端横墙后，退化被完全消除（满秩且最小特征值跃升）
    end_panel = _patch(6.0 * u_ax, 1.5 * v_lat, 1.0 * ez, -u_ax)
    pts_closed = corridor_pts + end_panel
    w_closed = np.r_[weights, np.full(len(end_panel), 1.0 / (0.02 ** 2))]
    J_closed = _jac_rows(pts_closed)
    H_closed = J_closed.T @ (w_closed[:, None] * J_closed)
    lam_min_closed = float(np.linalg.eigvalsh(H_closed)[0])
    assert int(np.linalg.matrix_rank(H_closed, tol=1e-6)) == 6 and lam_min_closed > 100.0

    res = {
        "corridor_lambda_min": float(eigvals[0]),
        "corridor_lambda_2nd": round(float(eigvals[1]), 2),
        "degenerate_subspace_cos": round(subspace_alignment, 12),
        "closed_corridor_lambda_min": round(lam_min_closed, 2),
    }
    print("[Ch03 PASS]", res)
    return res


def verify_ch04() -> dict:
    """第 4 章（滤波阶梯 KF->EKF->ESKF->ESIKF 与 Woodbury）：1D 两把尺子、3D 高维点云对比与 Woodbury 降维等价。"""
    # 1. 1D 两把尺子：解析卡尔曼公式 vs 高斯 MAP 加权最小二乘闭合解 (< 1e-12)
    x_pred, P_1d = 10.2, 0.40 ** 2
    z_obs, R_1d = 9.7, 0.25 ** 2
    K_1d = P_1d / (P_1d + R_1d)
    x_kf_1d = x_pred + K_1d * (z_obs - x_pred)
    P_kf_1d = (1.0 - K_1d) * P_1d

    info_map = 1.0 / P_1d + 1.0 / R_1d
    x_map_1d = (x_pred / P_1d + z_obs / R_1d) / info_map
    P_map_1d = 1.0 / info_map
    diff_1d_mean = abs(x_kf_1d - x_map_1d)
    diff_1d_var = abs(P_kf_1d - P_map_1d)
    assert diff_1d_mean < 1e-12 and diff_1d_var < 1e-12

    # 2. 3D 姿态观测（100 个三维地标点 => m=300 维残差，n=6 维误差状态）：
    #    对比单步 EKF（欧拉角加性线性化）、单步 ESKF（流形右扰动）与迭代 ESIKF，并验证 Woodbury 等价性
    rng = np.random.default_rng(404)
    n_pts = 100
    m = 3 * n_pts
    n_state = 6
    p_local = rng.uniform(-3.0, 3.0, size=(n_pts, 3))
    R_true = exp_so3(np.array([0.18, -0.22, 0.65]))
    t_true = np.array([1.2, -0.8, 0.5])
    q_meas = p_local @ R_true.T + t_true

    # 大初值误差（约 38° 姿态偏转 + 0.35 m 平移偏差）使单步线性化显著欠步/错向
    R_bar = R_true @ exp_so3(np.array([0.28, -0.35, 0.48]))
    t_bar = t_true + np.array([0.30, -0.18, 0.12])
    P0 = np.diag([1.0 ** 2, 1.0 ** 2, 1.0 ** 2, 0.6 ** 2, 0.6 ** 2, 0.6 ** 2])
    P0_inv = np.linalg.inv(P0)
    sigma_pt = 0.02
    R_diag = np.full(m, sigma_pt ** 2)
    R_meas = np.diag(R_diag)
    R_inv = np.diag(1.0 / R_diag)

    def eval_res_and_jac(R_cur: np.ndarray, t_cur: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        r_vec = (p_local @ R_cur.T + t_cur - q_meas).reshape(-1)
        H_mat = np.zeros((m, n_state), dtype=np.float64)
        for idx in range(n_pts):
            H_mat[3 * idx : 3 * idx + 3, :3] = -R_cur @ hat(p_local[idx])
            H_mat[3 * idx : 3 * idx + 3, 3:] = np.eye(3)
        return r_vec, H_mat

    def euler_zyx_to_rot(eul: np.ndarray) -> np.ndarray:
        rx, ry, rz = eul
        return exp_so3(np.array([0.0, 0.0, rz])) @ exp_so3(np.array([0.0, ry, 0.0])) @ exp_so3(np.array([rx, 0.0, 0.0]))

    def rot_to_euler_zyx(R_mat: np.ndarray) -> np.ndarray:
        sy = float(np.clip(-R_mat[2, 0], -1.0, 1.0))
        ry = float(np.arcsin(sy))
        rx = float(np.arctan2(R_mat[2, 1], R_mat[2, 2]))
        rz = float(np.arctan2(R_mat[1, 0], R_mat[0, 0]))
        return np.array([rx, ry, rz], dtype=np.float64)

    # 2a. 单步 EKF（Euler ZYX 加性线性化）
    eul0 = rot_to_euler_zyx(R_bar)
    eps_e = 1e-7
    r_ekf0 = (p_local @ euler_zyx_to_rot(eul0).T + t_bar - q_meas).reshape(-1)
    H_ekf = np.zeros((m, n_state), dtype=np.float64)
    for k in range(3):
        de = np.zeros(3)
        de[k] = eps_e
        R_p = euler_zyx_to_rot(eul0 + de)
        R_m = euler_zyx_to_rot(eul0 - de)
        H_ekf[:, k] = ((p_local @ R_p.T - p_local @ R_m.T) / (2.0 * eps_e)).reshape(-1)
    for idx in range(n_pts):
        H_ekf[3 * idx : 3 * idx + 3, 3:] = np.eye(3)
    dx_ekf = -np.linalg.solve(P0_inv + H_ekf.T @ R_inv @ H_ekf, H_ekf.T @ R_inv @ r_ekf0)
    R_ekf = euler_zyx_to_rot(eul0 + dx_ekf[:3])
    t_ekf = t_bar + dx_ekf[3:]

    # 2b. 单步 ESKF + 严格 Woodbury (6x6) vs 标准大矩阵 (300x300) 增益更新向量等价性 (< 1e-11)
    r0, H0 = eval_res_and_jac(R_bar, t_bar)
    vec_wb = np.linalg.solve(P0_inv + H0.T @ R_inv @ H0, H0.T @ R_inv @ r0)
    vec_std = P0 @ H0.T @ np.linalg.solve(H0 @ P0 @ H0.T + R_meas, r0)
    wb_gain_vec_diff = float(np.max(np.abs(vec_wb - vec_std)))
    assert wb_gain_vec_diff < 1e-11

    R_eskf = R_bar @ exp_so3(-vec_wb[:3])
    t_eskf = t_bar - vec_wb[3:]

    # 2c. 迭代 ESIKF（流形 MAP 迭代 + J_r^{-1} 切空间先验回拉）
    R_esikf, t_esikf = R_bar.copy(), t_bar.copy()
    for _ in range(10):
        rk, Hk = eval_res_and_jac(R_esikf, t_esikf)
        dtheta = log_so3(R_bar.T @ R_esikf)
        dx_prior = np.r_[dtheta, t_esikf - t_bar]
        Jk = np.eye(6)
        Jk[:3, :3] = right_jacobian_inv_so3(dtheta)
        H_info = Jk.T @ P0_inv @ Jk + Hk.T @ R_inv @ Hk
        g_vec = Jk.T @ P0_inv @ dx_prior + Hk.T @ R_inv @ rk
        step = np.linalg.solve(H_info, -g_vec)
        R_esikf = R_esikf @ exp_so3(step[:3])
        t_esikf = t_esikf + step[3:]
        if float(np.linalg.norm(step)) < 1e-12:
            break

    def pose_metrics(R_e: np.ndarray, t_e: np.ndarray) -> tuple[float, float, float]:
        rot_deg = float(np.degrees(np.linalg.norm(log_so3(R_true.T @ R_e))))
        trans_mm = float(np.linalg.norm(t_e - t_true) * 1000.0)
        rmse_mm = float(np.sqrt(np.mean(np.sum((p_local @ R_e.T + t_e - q_meas) ** 2, axis=1))) * 1000.0)
        return rot_deg, trans_mm, rmse_mm

    ekf_rot, ekf_trans, ekf_rmse = pose_metrics(R_ekf, t_ekf)
    eskf_rot, eskf_trans, eskf_rmse = pose_metrics(R_eskf, t_eskf)
    esikf_rot, esikf_trans, esikf_rmse = pose_metrics(R_esikf, t_esikf)
    assert esikf_rot < 0.05 * min(ekf_rot, eskf_rot)
    assert esikf_rmse < 0.05 * min(ekf_rmse, eskf_rmse)

    # 3. 保留原 m=1000, d=18 Woodbury 完整矩阵等价校验
    rng_wb = np.random.default_rng(42)
    m_big, d_big = 1000, 18
    P_big = np.diag(np.concatenate([np.full(3, 0.02), np.full(3, 0.10), np.full(12, 0.01)]) ** 2)
    H_big = np.zeros((m_big, d_big), dtype=np.float64)
    H_big[:, :6] = rng_wb.normal(0.0, 1.0, size=(m_big, 6))
    R_big_diag = rng_wb.uniform(0.01, 0.05, size=m_big) ** 2
    K_std_big = P_big @ H_big.T @ np.linalg.inv(H_big @ P_big @ H_big.T + np.diag(R_big_diag))
    K_wb_big = np.linalg.inv(np.linalg.inv(P_big) + H_big.T @ np.diag(1.0 / R_big_diag) @ H_big) @ H_big.T @ np.diag(1.0 / R_big_diag)
    wb_big_diff = float(np.max(np.abs(K_std_big - K_wb_big)))
    assert wb_big_diff < 1e-11

    res = {
        "rule_1d_mean_diff": diff_1d_mean,
        "rule_1d_var_diff": diff_1d_var,
        "woodbury_300x6_gain_vec_diff": wb_gain_vec_diff,
        "woodbury_1000x18_mat_diff": wb_big_diff,
        "ekf_1step": {"rot_deg": round(ekf_rot, 3), "trans_mm": round(ekf_trans, 2), "rmse_mm": round(ekf_rmse, 2)},
        "eskf_1step": {"rot_deg": round(eskf_rot, 3), "trans_mm": round(eskf_trans, 2), "rmse_mm": round(eskf_rmse, 2)},
        "esikf_iter": {"rot_deg": round(esikf_rot, 6), "trans_mm": round(esikf_trans, 4), "rmse_mm": round(esikf_rmse, 4)},
    }
    print("[Ch04 PASS]", res)
    return res


def verify_ch05() -> dict:
    """第 5 章（因子图与 Schur 补边缘化）：3 帧小图全图联合求解 vs 边缘化第 0 帧后求解剩下 2 帧（< 1e-11）。"""
    rng = np.random.default_rng(505)
    d = 3  # 每帧状态维度（如 SE(2) 误差状态 [dtheta, dx, dy]）

    def add_unary(H: np.ndarray, b: np.ndarray, idx: int, J: np.ndarray, e: np.ndarray, W: np.ndarray) -> None:
        sl = slice(d * idx, d * (idx + 1))
        H[sl, sl] += J.T @ W @ J
        b[sl] += J.T @ W @ e

    def add_binary(
        H: np.ndarray, b: np.ndarray, i: int, j: int, Ji: np.ndarray, Jj: np.ndarray, e: np.ndarray, W: np.ndarray
    ) -> None:
        si, sj = slice(d * i, d * (i + 1)), slice(d * j, d * (j + 1))
        H[si, si] += Ji.T @ W @ Ji
        H[sj, sj] += Jj.T @ W @ Jj
        H[si, sj] += Ji.T @ W @ Jj
        H[sj, si] += Jj.T @ W @ Ji
        b[si] += Ji.T @ W @ e
        b[sj] += Jj.T @ W @ e

    def make_spd(size: int, scale: float) -> np.ndarray:
        A = rng.normal(0.0, 1.0, size=(size, size))
        return scale * (A.T @ A + np.eye(size))

    # 四个因子：先验(0)、里程计(0->1)、里程计(1->2)、回环(0->2)
    Jp0 = np.eye(d)
    ep0 = rng.normal(0.0, 0.2, size=d)
    Wp0 = make_spd(d, 20.0)

    J01_0 = -np.eye(d) + 0.1 * rng.normal(size=(d, d))
    J01_1 = np.eye(d) + 0.05 * rng.normal(size=(d, d))
    e01 = rng.normal(0.0, 0.3, size=d)
    W01 = make_spd(d, 10.0)

    J12_1 = -np.eye(d) + 0.1 * rng.normal(size=(d, d))
    J12_2 = np.eye(d) + 0.05 * rng.normal(size=(d, d))
    e12 = rng.normal(0.0, 0.3, size=d)
    W12 = make_spd(d, 10.0)

    J02_0 = -np.eye(d) + 0.12 * rng.normal(size=(d, d))
    J02_2 = np.eye(d) + 0.08 * rng.normal(size=(d, d))
    e02 = rng.normal(0.0, 0.4, size=d)
    W02 = make_spd(d, 6.0)

    # 方法 1：全图 3 帧联合线性求解
    H_full = np.zeros((3 * d, 3 * d), dtype=np.float64)
    b_full = np.zeros(3 * d, dtype=np.float64)
    add_unary(H_full, b_full, 0, Jp0, ep0, Wp0)
    add_binary(H_full, b_full, 0, 1, J01_0, J01_1, e01, W01)
    add_binary(H_full, b_full, 1, 2, J12_1, J12_2, e12, W12)
    add_binary(H_full, b_full, 0, 2, J02_0, J02_2, e02, W02)
    dx_full = np.linalg.solve(H_full, -b_full)
    dx_full_keep = dx_full[d:]

    # 方法 2：仅对第 0 帧的马尔可夫毯（先验0 + 里程计0->1 + 回环0->2）做 Schur 补边缘化得到 H_prior, b_prior
    H_mb = np.zeros((3 * d, 3 * d), dtype=np.float64)
    b_mb = np.zeros(3 * d, dtype=np.float64)
    add_unary(H_mb, b_mb, 0, Jp0, ep0, Wp0)
    add_binary(H_mb, b_mb, 0, 1, J01_0, J01_1, e01, W01)
    add_binary(H_mb, b_mb, 0, 2, J02_0, J02_2, e02, W02)

    H_mm = H_mb[:d, :d]
    H_mr = H_mb[:d, d:]
    H_rr = H_mb[d:, d:]
    b_m = b_mb[:d]
    b_r = b_mb[d:]

    H_mm_inv_H_mr = np.linalg.solve(H_mm, H_mr)
    H_prior = H_rr - H_mr.T @ H_mm_inv_H_mr
    b_prior = b_r - H_mr.T @ np.linalg.solve(H_mm, b_m)

    # 仅保留剩下 2 帧，将边缘化先验与未触及第 0 帧的里程计因子 (1->2) 叠加求解
    H_rem = H_prior.copy()
    b_rem = b_prior.copy()
    add_binary(H_rem, b_rem, 0, 1, J12_1, J12_2, e12, W12)
    dx_marg = np.linalg.solve(H_rem, -b_rem)

    max_diff = float(np.max(np.abs(dx_full_keep - dx_marg)))
    fill_in_norm = float(np.linalg.norm(H_prior[:d, d:]))
    assert max_diff < 1e-11 and fill_in_norm > 1.0

    res = {
        "full_vs_schur_max_diff": max_diff,
        "marginal_prior_fill_in_norm": round(fill_in_norm, 3),
        "kept_frames_dim": len(dx_marg),
    }
    print("[Ch05 PASS]", res)
    return res


def run() -> dict:
    return {
        "ch01": verify_ch01(),
        "ch02": verify_ch02(),
        "ch03": verify_ch03(),
        "ch04": verify_ch04(),
        "ch05": verify_ch05(),
    }


if __name__ == "__main__":
    run()
