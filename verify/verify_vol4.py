"""卷四（第 12–14 章）纯 NumPy 数值验证脚本（耦合与时序统一、重访闭环、先验驱动地图优化）。

验证内容：
1. Ch12: 18D 交叉协方差更新零偏、同源重复计权（Double Counting）制造假置信度对照。
2. Ch13: 99 帧加权往返闭环（冻结/边缘化/联合 PGO）、+4.0 m 误回环下 L2 与 Cauchy IRLS 对照。
3. Ch14: 0.12 m 薄墙正反面法向定向（点积 -1.0）、4 帧 BALM2 10 标量平面 BA 联合收敛与 Map 重投影。
"""

from __future__ import annotations

import numpy as np
from verify_vol1 import exp_so3


def verify_ch12() -> dict:
    """第 12 章（耦合与时序统一）：交叉协方差更新零偏、同源重复计权危害。"""
    rng = np.random.default_rng(42)
    m, d = 1000, 18
    P = np.diag(np.concatenate([np.full(3, 0.02), np.full(3, 0.10), np.full(12, 0.01)]) ** 2)
    P[3, 12] = P[12, 3] = 0.0005  # Cov(p_x, b_ax)
    H = np.zeros((m, d), dtype=np.float64)
    H[:, :6] = rng.normal(0.0, 1.0, size=(m, 6))
    R_inv = np.diag(1.0 / (rng.uniform(0.01, 0.05, size=m) ** 2))
    K_wb = np.linalg.inv(np.linalg.inv(P) + H.T @ R_inv @ H) @ H.T @ R_inv
    z_innov = rng.normal(0.0, 0.02, size=m)
    dx_wb = K_wb @ z_innov
    assert abs(float(dx_wb[12])) > 0.0

    # 重复计权对照：真实独立先验 sigma=0.10m + 1 次独立观测 sigma=0.05m；若误将同一观测再喂回一次
    p_prior_var, obs_var = 0.10 ** 2, 0.05 ** 2
    var_once = 1.0 / (1.0 / p_prior_var + 1.0 / obs_var)
    var_double = 1.0 / (1.0 / p_prior_var + 2.0 / obs_var)
    std_once_mm = float(1000.0 * np.sqrt(var_once))
    std_double_mm = float(1000.0 * np.sqrt(var_double))
    assert std_double_mm < 0.8 * std_once_mm

    res = {
        "p_x_update_m": round(float(dx_wb[3]), 6),
        "b_ax_cross_update": round(float(dx_wb[12]), 6),
        "valid_post_std_mm": round(std_once_mm, 2),
        "double_counted_std_mm": round(std_double_mm, 2),
    }
    print("[Ch12 PASS]", res)
    return res


def _travel_loop(sigma_back: float, use_loop: bool = True, false_loop_val: float | None = None, robust_c: float | None = None):
    real = np.r_[0.0, np.cumsum(np.repeat([5.0 / 49.0, -5.0 / 49.0], 49))]
    z = np.repeat([5.0 / 49.0, -4.0 / 49.0], 49)
    s = np.repeat([0.02, sigma_back], 49)
    A = np.eye(98) - np.eye(98, k=-1)
    Aw, bw = A / s[:, None], z / s
    if use_loop:
        sigma_loop = 0.14
        Aw_full = np.vstack([Aw, np.eye(98)[-1] / sigma_loop])
        bw_full = np.r_[bw, (false_loop_val if false_loop_val is not None else 0.0) / sigma_loop]
    else:
        Aw_full, bw_full = Aw, bw

    if robust_c is None:
        est_free = np.linalg.lstsq(Aw_full, bw_full, rcond=None)[0]
    else:
        est_free = np.linalg.lstsq(Aw, bw, rcond=None)[0]
        c2 = robust_c ** 2
        for _ in range(15):
            r = Aw_full @ est_free - bw_full
            w = 1.0 / (1.0 + (r ** 2) / c2)
            w[:-1] = 1.0
            est_free = np.linalg.lstsq(Aw_full * np.sqrt(w)[:, None], bw_full * np.sqrt(w), rcond=None)[0]
    return real, np.r_[0.0, est_free]


def verify_ch13() -> dict:
    """第 13 章（重访静态 Map、关键帧与 PGO）：99 帧闭环对照与误回环鲁棒性。"""
    rows = {}
    for label, s_b, loop, exp51, exp100 in (
        ("odom_only", 0.02, False, 5.0, 1.0),
        ("equal_loop", 0.02, True, 14.0 / 3.0, 1.0 / 3.0),
        ("weighted_loop_3x", 0.06, True, 54.0 / 11.0, 1.0 / 11.0),
    ):
        real, est = _travel_loop(s_b, loop)
        np.testing.assert_allclose(est[49], exp51, atol=1e-10)
        np.testing.assert_allclose(est[-1], exp100, atol=1e-10)
        rows[label] = {
            "x51": round(float(est[49]), 4),
            "x100": round(float(est[-1]), 4),
            "ate_m": round(float(np.sqrt(np.mean((est - real) ** 2))), 4),
            "err51_m": round(float(abs(est[49] - 5.0)), 4),
        }

    real, est_l2 = _travel_loop(0.02, True, false_loop_val=4.0, robust_c=None)
    _, est_cauchy = _travel_loop(0.02, True, false_loop_val=4.0, robust_c=3.0)
    ate_l2 = float(np.sqrt(np.mean((est_l2 - real) ** 2)))
    ate_cauchy = float(np.sqrt(np.mean((est_cauchy - real) ** 2)))
    assert ate_l2 > 1.5 and ate_cauchy < 0.7

    res = {"loop_cases": rows, "false_loop_ate_l2_m": round(ate_l2, 4), "false_loop_ate_cauchy_m": round(ate_cauchy, 4)}
    print("[Ch13 PASS]", res)
    return res


def verify_ch14() -> dict:
    """第 14 章（先验驱动地图优化与 BALM2）：法向定向防薄墙误合并 + BALM2 10 标量簇 BA 收敛。"""
    rng = np.random.default_rng(123)
    pts_front = np.column_stack([np.full(200, 2.0), rng.uniform(-1, 2, 200), rng.uniform(0.2, 2.0, 200)])
    pts_back = np.column_stack([np.full(200, 2.12), rng.uniform(-1, 2, 200), rng.uniform(0.2, 2.0, 200)])
    ray_front = pts_front.mean(0) - np.array([0.0, 0.0, 1.0])
    ray_back = pts_back.mean(0) - np.array([4.0, 0.0, 1.0])
    n_f = np.array([1.0, 0.0, 0.0]) * (-1.0 if float(np.array([1.0, 0.0, 0.0]) @ (-ray_front)) < 0 else 1.0)
    n_b = np.array([1.0, 0.0, 0.0]) * (-1.0 if float(np.array([1.0, 0.0, 0.0]) @ (-ray_back)) < 0 else 1.0)
    dot_fb = float(n_f @ n_b)
    np.testing.assert_allclose(dot_fb, -1.0, atol=1e-12)

    n_frames = 4
    true_poses = [(np.eye(3), np.array([0.5 * k, 0.0, 0.0])) for k in range(n_frames)]
    world_planes = [
        np.column_stack([rng.uniform(-1, 3, 120), np.full(120, 2.5), rng.uniform(0, 2, 120)]),
        np.column_stack([np.full(120, 3.5), rng.uniform(-1, 2, 120), rng.uniform(0, 2, 120)]),
        np.column_stack([rng.uniform(-1, 3, 120), rng.uniform(-1, 2, 120), np.zeros(120)]),
    ]
    clusters = [[(k, len(pb), pb.sum(axis=0), pb.T @ pb) for k, (Rk, tk) in enumerate(true_poses) for pb in [(pw - tk) @ Rk]] for pw in world_planes]

    poses = [(true_poses[0][0].copy(), true_poses[0][1].copy())]
    for k in range(1, n_frames):
        poses.append((true_poses[k][0] @ exp_so3(np.array([0.005 * k, -0.006 * k, 0.015 * k])), true_poses[k][1] + np.array([0.04 * k, -0.03 * k, 0.02 * k])))

    def ba_cost(cur_poses) -> float:
        tot = 0.0
        for obs in clusters:
            N, sw, Mw = 0, np.zeros(3), np.zeros((3, 3))
            for k, cnt, sb, Mb in obs:
                Rk, tk = cur_poses[k]
                Rs = Rk @ sb
                N += cnt
                sw += Rs + cnt * tk
                Mw += Rk @ Mb @ Rk.T + np.outer(Rs, tk) + np.outer(tk, Rs) + cnt * np.outer(tk, tk)
            cov = Mw / N - np.outer(sw / N, sw / N)
            tot += N * max(0.0, float(np.linalg.eigvalsh(cov)[0])) / (0.01 ** 2)
        return tot

    cost_before = ba_cost(poses)
    damping, n_free = 1e-3, n_frames - 1
    for _ in range(20):
        c0 = ba_cost(poses)
        if c0 < 1e-10:
            break
        g, H = np.zeros(6 * n_free), np.zeros((6 * n_free, 6 * n_free))
        for obs in clusters:
            N, sw, Mw = 0, np.zeros(3), np.zeros((3, 3))
            for k, cnt, sb, Mb in obs:
                Rk, tk = poses[k]
                Rs = Rk @ sb
                N += cnt
                sw += Rs + cnt * tk
                Mw += Rk @ Mb @ Rk.T + np.outer(Rs, tk) + np.outer(tk, Rs) + cnt * np.outer(tk, tk)
            mu_c = sw / N
            n_c = np.linalg.eigh(Mw / N - np.outer(mu_c, mu_c))[1][:, 0]
            w_cl = 1.0 / (0.01 ** 2)
            for k, cnt, sb, Mb in obs:
                if k == 0:
                    continue
                Rk, tk = poses[k]
                a_i = Rk.T @ n_c
                c_i = float(n_c @ (tk - mu_c))
                S_i = -np.array([[0, -a_i[2], a_i[1]], [a_i[2], 0, -a_i[0]], [-a_i[1], a_i[0], 0]])
                sl = slice(6 * (k - 1), 6 * k)
                g[sl] += w_cl * np.r_[S_i @ (Mb @ a_i + c_i * sb), (float(a_i @ sb) + cnt * c_i) * n_c]
                H_pt = w_cl * np.outer(S_i @ sb, n_c)
                H[sl, sl] += np.block([[w_cl * (S_i @ Mb @ S_i.T), H_pt], [H_pt.T, w_cl * cnt * np.outer(n_c, n_c)]])
        step = np.linalg.solve(H + damping * np.eye(6 * n_free), -g)
        trial = [(poses[0][0].copy(), poses[0][1].copy())] + [
            (poses[k][0] @ exp_so3(step[6 * (k - 1) : 6 * k][:3]), poses[k][1] + step[6 * (k - 1) : 6 * k][3:]) for k in range(1, n_frames)
        ]
        if ba_cost(trial) < c0:
            poses, damping = trial, max(1e-6, damping * 0.5)
        else:
            damping *= 10.0

    cost_after = ba_cost(poses)
    max_err_mm = max(float(np.linalg.norm(poses[k][1] - true_poses[k][1])) * 1000.0 for k in range(1, n_frames))
    assert cost_after < 1e-4 * cost_before and max_err_mm < 1.0

    res = {
        "thin_wall_oriented_normal_dot": dot_fb,
        "ba_cost_before": round(cost_before, 2),
        "ba_cost_after": round(cost_after, 6),
        "max_pos_err_after_mm": round(max_err_mm, 4),
    }
    print("[Ch14 PASS]", res)
    return res


def run() -> dict:
    return {"ch12": verify_ch12(), "ch13": verify_ch13(), "ch14": verify_ch14()}


if __name__ == "__main__":
    run()
