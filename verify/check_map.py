"""§6.2 与 §14.2 几何算例。运行 python3 -B verify/check_map.py，数据均为合成值。"""
import json
import numpy as np

if __package__:
    from .verify_vol1 import exp_so3
else:
    from verify_vol1 import exp_so3


def _check_moments():
    """长度单位 cm。前两帧等权重，随后两组输入均采用 y=z=1。"""
    rows = []
    for x0, x1 in ((0., 30.), (-15., 15.), (0., 0.)):
        points, moment = [], np.zeros((4, 4))
        for dx, dy in [(0., x0), (2.5, x1)]:
            x, z = np.meshgrid(2.5 + dx + np.arange(8)*5, [-15., 0., 15.])
            raw = np.c_[x.ravel(), np.zeros(x.size), z.ravel(), np.ones(x.size)]
            T = np.eye(4)
            T[1, 3] = dy
            points.append(raw @ T.T)
            moment += T @ (raw.T @ raw) @ T.T
        P = np.vstack(points)
        np.testing.assert_allclose(moment, P.T @ P)
        mean = moment[1, 3] / moment[3, 3]
        std = np.sqrt(moment[1, 1] / moment[3, 3] - mean**2)
        rows.append([float(mean), float(std)])
    np.testing.assert_allclose(rows, [[15, 15], [0, 15], [0, 0]])

    A, B = (np.c_[x, np.ones((4, 3))] for x in ([0, 3, 5, 6], [1, 2, 4, 7]))
    np.testing.assert_array_equal(A.T @ A, B.T @ B)
    T = np.eye(4)
    T[0, 3] = 3.5
    counts = []
    for P in [A, B]:
        moved = P @ T.T
        np.testing.assert_allclose(moved.T @ moved, T @ (A.T @ A) @ T.T)
        counts.append(int(np.count_nonzero((moved[:, 0] >= 0) & (moved[:, 0] < 10))))
    assert counts == [4, 3]
    return {"wall_mean_std_cm": rows, "remaining_in_voxel": counts}


def _skew(x):
    a, b, c = x
    return np.array([[0., -c, b], [c, 0., -a], [-b, a, 0.]])


def _moment_blocks(R, t, count, v, S, n, mu, w):
    """式 (14.16)-(14.17)。冻结当前平面，旋转右乘，平移在世界系相加。"""
    a = R.T @ n
    c = n @ (t - mu)
    B = -_skew(a)
    g = w * np.r_[B @ (S @ a + c * v), (a @ v + count * c) * n]
    Hrt = np.outer(B @ v, n)
    H = w * np.block([[B @ S @ B.T, Hrt], [Hrt.T, count * np.outer(n, n)]])
    return g, H


def _check_blocks():
    rng = np.random.default_rng(1417)
    P = rng.normal(size=(57, 3))
    R, t = exp_so3(np.array([.3, -.2, .07])), np.array([.05, .01, -.3])
    n = np.array([2., -1., 3.]) / np.sqrt(14.)
    mu, w = np.array([1., .3, -.15]), 2.5
    # 独立路径。直接从原始点构造每一行，再合成正规方程。
    J = np.array([np.r_[-n @ R @ _skew(p), n] for p in P])
    r = (P @ R.T + t - mu) @ n
    g, H = _moment_blocks(R, t, len(P), P.sum(axis=0), P.T @ P, n, mu, w)
    np.testing.assert_allclose(g, w * J.T @ r, atol=1e-11, rtol=0)
    np.testing.assert_allclose(H, w * J.T @ J, atol=1e-11, rtol=0)
    assert np.linalg.eigvalsh(H)[0] >= -1e-11
    return float(np.max(np.abs(H - w * J.T @ J)))


def _check_mixed_partial():
    """两帧沿法向各自平移。令两帧的切向采样完全一致，以隔离质心效应。"""
    xy = np.array([[-1., -2.], [-1., 2.], [1., -2.], [1., 2.]])
    def objective(u, v):
        P = np.c_[np.vstack((xy, xy)), np.repeat([u, v], len(xy))]
        D = P - P.mean(axis=0)
        A = D.T @ D / len(D)
        eig, U = np.linalg.eigh(A)
        np.testing.assert_allclose(abs(U[-1, 0]), 1., atol=1e-12)
        np.testing.assert_allclose(eig[0], .25 * (u-v)**2, atol=1e-13)
        return eig[0]
    h = 1e-3
    mixed = (objective(h, h) - objective(h, -h)
             - objective(-h, h) + objective(-h, -h)) / (4*h*h)
    np.testing.assert_allclose(mixed, -.5, atol=1e-10)
    return float(mixed)


def _thin_wall_cases():
    """同一合成场景只改薄墙分组。仅 x 平移可动，法向沿 x，0 帧固定。"""
    # 每一帧各看到一片墙和同一个背景。几何控制实验，不生成雷达光束。
    x_true = np.array([0., .5, 3.5, 4.])
    offsets = np.array([0., .02, -.03, .01])
    y, z = np.meshgrid((np.arange(20)+.5)/40, 1. + (np.arange(10)+.5)/20)
    def patch(x, y_shift):
        return np.c_[np.full(y.size, x), y.ravel()+y_shift, z.ravel()]
    wall = [patch(x, 0.) for x in [2., 2., 2.12, 2.12]]
    background = [patch(5., 1.5) for _ in range(4)]
    def measure(planes):
        return [Q - [x, 0., 1.] for Q, x in zip(planes, x_true)]
    wall_local, bg_local = measure(wall), measure(background)
    # 两种候选分组均在试验前冻结。法向符号由各帧局部点与传感器原点决定。
    directions = []
    for Q in wall_local:
        D = Q - Q.mean(axis=0)
        n = np.linalg.eigh(D.T @ D)[1][:, 0]
        directions.append(-n if n @ (-Q.mean(axis=0)) < 0 else n)
    signs = np.array(directions) @ directions[0]
    np.testing.assert_allclose(signs, [1., 1., -1., -1.], atol=1e-10)
    side = (signs < np.cos(np.deg2rad(20))).astype(int)
    def smallest(P):
        D = P - P.mean(axis=0)
        return np.linalg.eigvalsh(D.T @ D / len(P))[0]
    rms0 = float(np.sqrt(smallest(np.vstack(wall))))
    np.testing.assert_allclose(rms0, .06, atol=1e-11)
    outcomes = {}
    for name, groups in [('merged', np.zeros(4, dtype=int)), ('separate', side)]:
        # 每行测量：x 平移改变量 + 局部 x + 初始位置 - 平面 x 截距 = 0。
        # 未知量为第 1..3 帧修正、共享背景截距、各薄墙簇截距。
        all_rows, rhs = [], []
        for i in range(4):
            for P, group in [(bg_local[i], 0), (wall_local[i], 1+groups[i])]:
                A = np.zeros((len(P), 3 + 2 + int(groups.max())))
                if i:
                    A[:, i-1] = 1.
                A[:, 3+group] = -1.
                all_rows.append(A)
                rhs.append(-(P[:, 0]+x_true[i]+offsets[i]))
        A = np.vstack(all_rows)
        solution, _, rank, _ = np.linalg.lstsq(A, np.concatenate(rhs), rcond=None)
        assert rank == A.shape[1]
        err = offsets + np.r_[0., solution[:3]]
        # 即使算法把正反面合并，评测仍按生成时的来源分别测两侧中心。
        reconstructed = np.array([P[:, 0].mean()+x for P, x in zip(wall_local, x_true+err)])
        thickness = reconstructed[2:].mean() - reconstructed[:2].mean()
        expected = .06 if name == 'merged' else .12
        np.testing.assert_allclose(thickness, expected, atol=1e-11)
        np.testing.assert_allclose(err, [0., 0., expected-.12, expected-.12], atol=1e-11)
        outcomes[name] = {'x_err_mm': np.round(1000*err, 6).tolist(),
                          'thickness_mm': round(1000*float(thickness), 6),
                          'max_abs_x_err_mm': round(1000*float(np.max(np.abs(err))), 6)}
    return float(signs[-1]), rms0, outcomes


def _check_rotating_normal():
    """式 (14.18) 的两项都非零时，与重新拟合平面的混合有限差分作比较。"""
    # 两帧的局部覆盖沿 x 错开，所以相对抬升也会改变最优法向。
    P = np.array([[x + offset, y, 0.] for offset in (-.5, .5)
                  for x in (-1., 1.) for y in (-2., 2.)])
    D = P - P.mean(axis=0)
    A = D.T @ D / len(P)
    vals, U = np.linalg.eigh(A)
    u = U[:, 0]
    def dA(start):
        delta = np.zeros_like(P)
        delta[start:start+4, 2] = 1.
        delta -= delta.mean(axis=0)
        return delta, (delta.T @ D + D.T @ delta) / len(P)
    du, Au = dA(0)
    dv, Av = dA(4)
    Auv = (du.T @ dv + dv.T @ du) / len(P)
    center_term = u @ Auv @ u
    normal_term = 2 * np.sum(((U[:, 1:].T @ Au @ u) * (U[:, 1:].T @ Av @ u))
                             / (vals[0] - vals[1:]))
    def smallest(a, b):
        Q = D + a*du + b*dv
        return np.linalg.eigvalsh(Q.T @ Q / len(P))[0]
    h = 1e-4
    fd = (smallest(h,h)-smallest(h,-h)-smallest(-h,h)+smallest(-h,-h))/(4*h*h)
    np.testing.assert_allclose([center_term, normal_term], [-.5, .1], atol=1e-11)
    np.testing.assert_allclose(fd, center_term + normal_term, atol=1e-7)
    return {"centroid": float(center_term), "normal": float(normal_term),
            "finite_difference": float(fd)}


def run() -> dict:
    dot, rms, wall = _thin_wall_cases()
    return {**_check_moments(), "max_block_diff": _check_blocks(),
            "mixed_partial": _check_mixed_partial(),
            "rotating_normal": _check_rotating_normal(),
            "oriented_normal_dot": dot, "rms_at_true_pose_mm": round(1000*rms, 6),
            "thin_wall": wall}


if __name__ == "__main__":
    print(json.dumps(run(), ensure_ascii=False, indent=2))
