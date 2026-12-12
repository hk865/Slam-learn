"""复核 §§3.2、4.1、4.4 和 5.1–5.4 的勘误。运行 python3 verify/check_estimation.py。"""
import json
import numpy as np

if __package__:
    from .verify_vol1 import exp_so3, log_so3, hat, right_jacobian_so3, right_jacobian_inv_so3
else:
    from verify_vol1 import exp_so3, log_so3, hat, right_jacobian_so3, right_jacobian_inv_so3


def jacobian(f, size, eps=1e-6):
    return np.column_stack([(f(eps * e) - f(-eps * e)) / (2 * eps) for e in np.eye(size)])


def estimate():
    # §3.2 投影梯度要除以 λ，白化残差在奇异向量上的投影要除以 √λ。
    a = np.array([[np.sqrt(0.02)], [0.]])
    gain = np.linalg.solve(a.T @ a, a.T)
    np.testing.assert_allclose(gain @ gain.T, [[50.]])
    # §4.1 没有直接观测 x，也可能通过与 y 的相关性更新 x。
    prior = np.array([[1., .6], [.6, 1.]])
    h = np.array([[0., 1.]])
    np.testing.assert_allclose((prior @ h.T) / (h @ prior @ h.T + 1.), [[.3], [.5]])

    # §§4.4、5.4 在非零姿态差处比较增益形式与带雅可比的法方程。
    phi = np.array([.34, -.17, .21])
    J = right_jacobian_inv_so3(phi)
    np.testing.assert_allclose(J, jacobian(lambda d: log_so3(exp_so3(phi) @ exp_so3(d)), 3), atol=1e-8)
    P = np.diag([.12, .04, .02])
    H = np.array([[.4, -.5, 1.], [.9, .1, -.2]])
    R = np.diag([.08, .06])
    r = np.array([.22, -.04])
    A = J.T @ np.linalg.solve(P, J) + H.T @ np.linalg.solve(R, H)
    g = J.T @ np.linalg.solve(P, phi) + H.T @ np.linalg.solve(R, r)
    gn = np.linalg.solve(A, -g)
    transport = right_jacobian_so3(phi)
    proj = transport @ P @ transport.T
    K = np.linalg.solve(H @ proj @ H.T + R, H @ proj).T
    step = K @ (-r + H @ transport @ phi) - transport @ phi
    np.testing.assert_allclose(gn, step, atol=1e-12)
    return float(np.max(np.abs(gn - step)))


def pose_jacobians():
    # §5.1 六维向量为 [旋转, 平移]。Exp/Log 采用完整 SE(3)，boxplus 采用世界系加法。
    def pose(R, p):
        T = np.eye(4)
        T[:3, :3], T[:3, 3] = R, p
        return T

    def exp(d):
        return pose(exp_so3(d[:3]), right_jacobian_so3(-d[:3]) @ d[3:])

    def log(T):
        w = log_so3(T[:3, :3])
        return np.r_[w, right_jacobian_inv_so3(-w) @ T[:3, 3]]

    def plus(T, d):
        return pose(T[:3, :3] @ exp_so3(d[:3]), T[:3, 3] + d[3:])

    def basis(T):
        C = np.eye(6)
        C[3:, 3:] = T[:3, :3].T
        return C

    X0 = exp(np.array([.35, -.21, .32, 1.2, 2., 3.]))
    X1 = exp(np.array([-.14, .25, .66, 3.1, 1., 2.]))
    Z = exp(np.array([-.43, .45, .14, 1.8, -.9, -1.1]))
    inv = np.linalg.inv
    E = inv(Z) @ inv(X0) @ X1
    D = jacobian(lambda u: log(E @ exp(u)), 6)
    T = inv(X1) @ X0
    R = T[:3, :3]
    # 将 §2.3 的 [平移, 旋转] 排列换成 §5.1 的 [旋转, 平移]。
    I, O = np.eye(3), np.zeros((3, 3))
    swap = np.block([[O, I], [I, O]])
    Ad = swap @ np.block([[R, hat(T[:3, 3]) @ R], [O, R]]) @ swap.T
    analytic = np.hstack((-D @ Ad @ basis(X0), D @ basis(X1)))
    measured = jacobian(lambda d: log(inv(Z) @ inv(plus(X0, d[:6])) @ plus(X1, d[6:])), 12)
    np.testing.assert_allclose(analytic, measured, atol=2e-8, rtol=0)
    return float(np.max(np.abs(analytic - measured)))


def imu():
    # §5.2 单步反例，以及同一段惯性读数从不同世界系初值出发的多步验证。
    gravity = np.array([0., 0., -9.81])

    def world_step(R, v, p, w, a, dt):
        acc = gravity + R @ a
        return R @ exp_so3(w * dt), v + acc * dt, p + v * dt + .5 * acc * dt**2

    _, _, displacement = world_step(np.eye(3), np.array([1., 0., 0.]), np.zeros(3),
                                    np.zeros(3), -gravity, .1)
    np.testing.assert_allclose(displacement, [.1, 0., 0.])
    free_distance = float(displacement[0])
    t = np.arange(40) / 400
    omega = np.column_stack((.4 + t, -.1 + t, .8 - t))
    specific_force = np.column_stack((1. + t, .1 - t, 9.81 + 2 * t))
    dt = 1. / 400
    dR, dv, dp = np.eye(3), np.zeros(3), np.zeros(3)
    for w, a in zip(omega, specific_force):
        dp = dp + dv * dt + .5 * dR @ a * dt**2
        dv = dv + dR @ a * dt
        dR = dR @ exp_so3(w * dt)
    T = dt * len(t)
    errors = []
    for scale in (1., -.8):
        Ri = exp_so3(scale * np.array([.13, -.07, .3]))
        vi = scale * np.array([1., .5, -.2])
        pi = scale * np.array([3., -2., 1.])
        R, v, p = Ri, vi, pi
        for w, a in zip(omega, specific_force):
            R, v, p = world_step(R, v, p, w, a, dt)
        np.testing.assert_allclose(Ri @ dR, R, atol=1e-12, rtol=0)
        np.testing.assert_allclose(vi + gravity * T + Ri @ dv, v, atol=1e-12, rtol=0)
        predicted = pi + vi * T + .5 * gravity * T**2 + Ri @ dp
        np.testing.assert_allclose(predicted, p, atol=1e-12, rtol=0)
        errors.append(float(np.linalg.norm(predicted - p)))
    return free_distance, max(errors)


def marginalization():
    # §§5.1、5.3 按 f0、f01、f02、f12 排列，先只消去触及 x0 的因子。
    J = np.array([[1., 0., 0.], [-1., 1., 0.], [-1., 0., 1.], [0., -1., 1.]])
    W = np.diag([2., 1., 1., 1.])
    residual = np.array([0., 0., 1., 0.])
    H, g = J.T @ W @ J, J.T @ W @ residual
    H12 = np.outer(J[-1, 1:], J[-1, 1:])
    prior = H[1:, 1:] - H12 - H[1:, :1] @ H[:1, 1:] / H[0, 0]
    rhs = -g[1:] + H[1:, 0] * g[0] / H[0, 0]
    result = np.linalg.solve(prior + H12, rhs)
    np.testing.assert_allclose(result, [-1/3, -2/3])
    np.testing.assert_allclose(result, np.linalg.solve(H, -g)[1:])
    covariance = np.linalg.inv(prior + H12)
    np.testing.assert_allclose(covariance, np.linalg.inv(H)[1:, 1:])
    np.testing.assert_allclose(covariance, np.array([[7., 5.], [5., 7.]]) / 6)
    np.testing.assert_allclose(np.diag(np.linalg.inv(prior + 2 * H12)), [1.1, 1.1])
    return result.tolist()


def run():
    distance, error = imu()
    return dict(uniform_motion_m=distance, preintegration_error_m=error,
                gain_step_max_diff=estimate(), pose_jacobian_max_diff=pose_jacobians(),
                retained_corrections_m=marginalization())


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
