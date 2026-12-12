"""复核 §8.1、§8.3、§9.2–9.3、§11.3 的勘误，运行 python3 verify/check_matching.py。"""
import json
import numpy as np
from verify_vol3 import arun_svd, fh_periodic


def run() -> dict:
    # §8.1 用非共面镜像迫使 SVD 进入反射分支，比较迹损失与平方和。
    axes = np.diag([3., 2., 1.])
    p = np.vstack([axes, -axes])
    q = p * [1., 1., -1.]
    R, t = arun_svd(p, q)
    W = p.T @ q
    U, s, Vt = np.linalg.svd(W)
    M = Vt @ R @ U
    np.testing.assert_allclose([np.linalg.det(R), np.linalg.det(M)], [1., -1.])
    sse = np.sum((p @ R.T + t - q) ** 2)
    np.testing.assert_allclose(s.sum() - np.trace(R @ W), 2 * s[-1])
    np.testing.assert_allclose(sse, 4 * s[-1])
    np.testing.assert_allclose(sse, 8.)

    # 直接在目标线上找最近邻，再与周期代价及其导数核对。
    h = .05
    corrections = []
    for beta in (.30, -.30):
        targets = (np.arange(-4, 5) + beta) * h
        u = np.linspace(-1.7 * h, 1.7 * h, 103)
        exact = .5 * np.min((u[:, None] - targets) ** 2, axis=1)
        np.testing.assert_allclose(exact, fh_periodic(u, h, beta), atol=1e-15)
        e = .01 * h
        left, mid, right = fh_periodic(np.array([-e, 0., e]), h, beta)
        step = -(right - left) / (2 * e)
        np.testing.assert_allclose(step, targets[np.argmin(np.abs(targets))])
        np.testing.assert_allclose((left + right - 2 * mid) / e**2, 1.)
        corrections.append(round(1e3 * step, 6))
    np.testing.assert_allclose(corrections, [15., -15.])

    # §8.3 两张扁平椭球法向一致或相互正交时，协方差和的行列式不同。
    plane = np.diag([1., 1., .001])
    aligned = plane + plane
    turned = plane + plane[::-1, ::-1]
    assert np.linalg.det(aligned) < np.linalg.det(turned)
    assert np.linalg.inv(aligned)[2, 2] > np.linalg.inv(aligned)[0, 0]

    # §9.2–9.3 独立点噪声与共享截距误差。用完整的九维创新验证均值模型。
    i, j = np.meshgrid([-1., 0., 1.], [-1., 0., 1.])
    J = np.zeros((9, 6))
    J[:, 1], J[:, 2], J[:, 3] = j.ravel(), -i.ravel(), 1.
    P = np.diag([.02, .02, .02, .20, .02, .02]) ** 2
    C = .02**2 * np.eye(9) + .01**2 * np.ones((9, 9))
    S = C + J @ P @ J.T
    r = .2 * np.ones(9)
    K = np.linalg.solve(S, J @ P).T
    Ppost = P - K @ J @ P
    dx = -(K @ r)[3]
    d2 = r @ np.linalg.solve(S, r)
    s2 = .02**2 / 9 + .01**2
    np.testing.assert_allclose([Ppost[3, 3], dx, d2],
                               np.array([P[3, 3] * s2, -.2 * P[3, 3], .2**2]) / (P[3, 3] + s2))
    np.testing.assert_allclose(np.linalg.slogdet(P)[1] - np.linalg.slogdet(Ppost)[1],
                               np.linalg.slogdet(S)[1] - np.linalg.slogdet(C)[1])
    # 最小特征值和残差到解的最大增益通过雅可比奇异值相联系。
    A = np.diag([np.sqrt(1e-5), 1., 2.])
    gain = np.linalg.norm(np.linalg.pinv(A), 2)
    np.testing.assert_allclose(gain, 1 / np.sqrt(np.linalg.eigvalsh(A.T @ A)[0]))

    # §11.1 转动时，光心与 IMU 的相对偏置会随姿态改变。
    R0 = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    R1 = np.eye(3)
    p_IC = np.array([.2, .1, 0.])
    v0, a, gravity = np.array([1., 0., .3]), np.array([.4, .2, 0.]), np.array([0., 0., -9.81])
    dt, scale = .2, 1.3
    p0 = -R0 @ p_IC
    p1 = p0 + v0 * dt + .5 * a * dt**2
    camera_delta = (p1 + R1 @ p_IC) / scale
    imu_delta = scale * camera_delta - (R1 - R0) @ p_IC
    preint = R0.T @ (imu_delta - v0 * dt - .5 * gravity * dt**2)
    np.testing.assert_allclose(preint, .5 * R0.T @ (a - gravity) * dt**2, atol=1e-14)

    # §11.3 四个纹素，三个历史参考帧。将视觉噪声的单位完整带入。
    g = 80. / np.sqrt(30.) * np.array([2., -1., 3., -4.])
    Jcur = np.column_stack([g, -np.eye(4)])
    Jref = np.column_stack([np.zeros(4), -np.eye(4)])
    H = (Jcur.T @ Jcur + 3 * Jref.T @ Jref) / 2.**2
    info = H[0, 0] - H[0, 1:] @ np.linalg.solve(H[1:, 1:], H[1:, 0])
    np.testing.assert_allclose(info, 1200.)
    post_mm = 1000. / np.sqrt(1 / .20**2 + info)
    np.testing.assert_allclose(post_mm, 1000. / 35.)
    return {"mirror_sse": float(sse), "phase_steps_mm": corrections,
            "panel_post_std_mm": round(float(1000 * np.sqrt(Ppost[3, 3])), 2),
            "panel_bias_mm": round(float(1000 * dx), 2), "mahal_sq": round(float(d2), 4),
            "residual_gain": round(float(gain), 2), "visual_info_m_inv2": round(float(info), 6),
            "visual_post_std_mm": round(float(post_mm), 2)}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
