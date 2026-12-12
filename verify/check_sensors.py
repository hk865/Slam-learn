"""§2.5 观测函数的小实验。长度用米，时间用秒，角度用弧度。仅需 NumPy。"""
import json
import numpy as np


def Rz(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s, 0.], [s, c, 0.], [0., 0., 1.]])


def drive(left, right, track):
    """无滑移、恒曲率时的轮轴中心弧长、转角和在初始车体系的位移。"""
    s, yaw = (left + right) / 2., (right - left) / track
    # sinc 用于连续通过直行极限
    chord = s * np.sinc(yaw / (2. * np.pi))
    return s, yaw, chord * np.array([np.cos(yaw/2), np.sin(yaw/2)])


def double_diff(a):
    """行对应流动站 u、基站 b，列对应卫星 s、参考星 q。"""
    return (a[0, 0]-a[1, 0])-(a[0, 1]-a[1, 1])


def run():
    eq = np.testing.assert_allclose
    p, arm = np.array([10., 5., 0.]), np.array([.6, 0., 0.])
    ant0, ant1 = p+arm, p+Rz(np.pi/2)@arm
    eq(ant1, [10., 5.6, 0.])
    eq(np.linalg.norm(ant1-ant0), .6*np.sqrt(2))
    eq(ant1-Rz(np.pi/2)@arm, p)
    # 在 90° 处核对天线位置对小偏航扰动的响应。
    h=1.e-6
    jac=(Rz(np.pi/2+h)@arm-Rz(np.pi/2-h)@arm)/(2*h)
    eq(jac, [-.6,0.,0.], atol=1e-9)
    # 同一标量创新，两种假设的独立 GNSS 精度。两种结果互为替代。
    v=.20**2
    post=[.10*v/(v+s**2) for s in [1.,.02]]
    eq(post,[.00384615384615,.0990099009901])
    # 理想化的短基线单频相位模型，演示差分消钟差，几何距离为示例值。
    rho=np.array([[21000010.,21200003.],[21000000.,21200000.]])
    receiver=np.array([40.,-3.])[:,None]
    satellite=np.array([11.,-9.])[None,:]
    lam=.19
    N=np.array([[130,99],[120,96]])
    L=rho+receiver-satellite+lam*N
    eq(double_diff(L),double_diff(rho)+lam*double_diff(N),atol=1e-8,rtol=0)
    eq(double_diff(N),7)
    eq(double_diff(L),8.33,atol=1e-8,rtol=0)
    # 两个双差共享参考星。独立单路相位的方差均为 1。
    D=np.array([[1,0,-1,-1,0,1],[0,1,-1,0,-1,1]])
    eq(D@D.T,[[4,2],[2,4]])
    # 轮速。轮半径、轮距、采样时间分别为 0.1 m、0.5 m、0.2 s。
    s,a,xy=drive(.1*1.,.1*1.4,.5)
    eq([s,a,s/.2,a/.2],[.12,.08,.6,.4])
    eq(xy,1.5*np.array([np.sin(.08),1-np.cos(.08)]))
    eq(drive(.12,.12,.5)[2],[.12,0.])
    eq(drive(-.25*np.pi/2,.25*np.pi/2,.5)[2],[0.,0.])
    # 中点速度投到两轮，恢复各自的线速度。
    eq([s/.2-a/.2*.25,s/.2+a/.2*.25],[.5,.7])
    C=np.diag([.002**2,.003**2])
    A=np.array([[.5,.5],[-2.,2.]])
    eq(A@C@A.T,[[3.25e-6,5e-6],[5e-6,52e-6]])
    return dict(antenna_chord_mm=round(np.linalg.norm(ant1-ant0)*1000,3),
                separate_updates_mm=np.round(np.array(post)*1000,3).tolist(),
                dd_phase_m=round(float(double_diff(L)),5),
                dd_cycles=int(double_diff(N)), wheel_xy_mm=np.round(xy*1000,3).tolist(),
                wheel_yaw_rad=round(a,6))


if __name__ == '__main__':
    print(json.dumps(run(),ensure_ascii=False,indent=2))
