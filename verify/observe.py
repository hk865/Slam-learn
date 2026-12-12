"""§2.5 同一份几何数据，看 ICP、双目、VIO 分别约束什么。
运行 python3 verify/observe.py 。数据说明位于 data/SOURCE.txt。
真实视差来自 Middlebury 2014。第二时刻、惯性和特征对应均为控制实验。
"""
from pathlib import Path
import numpy as np

F, CX, CY, OFFSET, B = 994.978, 311.193, 254.877, 31.086, .193001
FILE = Path(__file__).resolve().parents[1] / 'data' / 'motorcycle_disp.npz'
if not FILE.exists():  # 从离线读本单独下载时，可把脚本和数据放在一起
    FILE = Path(__file__).with_name('motorcycle_disp.npz')
def near(a,b,tol=1e-8):
    np.testing.assert_allclose(a,b,rtol=0,atol=tol)

def scene():
    with np.load(FILE) as s:
        D=s['arr_0'].astype(float)
    ok=np.isfinite(D) & (D+OFFSET>0)
    v,u=np.nonzero(ok)
    d=D[v,u]
    z=B*F/(d+OFFSET)
    points=np.column_stack(((u-CX)*z/F,(v-CY)*z/F,z))
    return u,v,d,points

def project(points,right=False):
    x,y,z=np.asarray(points).T
    u=F*(x-B*right)/z+CX+OFFSET*right
    return np.stack((u,F*y/z+CY),axis=-1)

def align(p,q):
    a,b=p.mean(0),q.mean(0)
    U,s,Vt=np.linalg.svd((p-a).T@(q-b))
    assert s[1]>1.e-8
    R=Vt.T@np.diag([1.,1.,np.sign(np.linalg.det(Vt.T@U.T))])@U.T
    return R,b-R@a

def icp(Q,dx,x0):
    # 以首帧左相机为参考，构造第二时刻点。估计器只收到点集和初值。
    P=Q-[dx,0,0]
    R,t=np.eye(3),np.array([x0,0,0])
    trace=[]
    for it in range(60):
        s=P@R.T+t
        dist2=((s[:,None,:]-Q[None,:,:])**2).sum(axis=-1)
        j=dist2.argmin(axis=1)
        rms=np.sqrt(dist2.min(axis=1).mean())
        trace.append((it,rms,t[0],np.mean(j==np.arange(len(P)))))
        R_next,t_next=align(P,Q[j])
        if np.linalg.norm(t_next-t)+np.linalg.norm(R_next-R)<1.e-11:
            break
        R,t=R_next,t_next
    assert np.max(np.diff(np.array(trace)[:,1]))<1.e-10
    near(R,np.eye(3));near(t,[dx,0,0])
    return trace

def verify_entry():
    u,v,d,points=scene()
    assert len(u)==343274
    # 复投影检验的是坐标与符号约定，不能据此评估匹配质量。
    near(project(points),np.column_stack((u,v)))
    near(project(points,True),np.column_stack((u-d,v)))
    i=np.flatnonzero((u==380)&(v==250))[0]
    q=points[i]
    near(q[2],2.39023353442)
    # 两个时刻间仅沿相机 x 方向做匀加速平移
    dt,v0,ax=.20,.50,1.
    dx=v0*dt+.5*ax*dt**2
    take=(u%35==0)&(v%35==0)
    cloud=np.vstack((points[take],q))
    tr=icp(cloud,dx,.08)
    assert len(cloud)==312 and len(tr)==3
    near([z[1]*1000 for z in tr],[39.821,7.492,0.],.00051)
    near([z[2]*1000 for z in tr],[80.,104.039,120.],.00051)
    near([z[3] for z in tr],[289/312,1.,1.])
    # 以下只估计一个方向的位移。固定初速、转动、深度与零偏，不运行完整 VIO。
    u0=project(q)[0];u1=project(q-[dx,0,0])[0]
    obs=u1+1.0
    a_meas=ax+.2
    x_imu=v0*dt+.5*a_meas*dt**2
    x_vis=(u0-obs)*q[2]/F
    sv=q[2]/F  # 水平像素噪声 1 px
    si=.004
    xhat=(x_vis/sv**2+x_imu/si**2)/(1/sv**2+1/si**2)
    # 独立路径，直接从像素投影的线性残差和位置残差求解
    J=np.array([[-F/q[2]],[1/si]])
    r0=np.array([u0-obs,-x_imu/si])
    near(xhat,np.linalg.lstsq(J,-r0,rcond=None)[0][0])
    assert x_vis < xhat < x_imu
    near(1000*np.array([x_vis,x_imu,xhat]),[117.5977,124.,119.2948],.000051)
    report={'valid_depths':len(points),'d_px':round(float(d[i]),5),'Q_m':q.round(6).tolist(),
      'Z_without_offset_m':round(F*B/d[i],6),'icp_points':len(cloud),
      'icp_trace_it_rmse_mm_tx_mm_inlier_pct':[[a,round(b*1000,3),round(c*1000,3),round(e*100,2)] for a,b,c,e in tr],
      'u1_px':round(u1,6),'x_mm_visual_inertial_joint':np.round(np.array([x_vis,x_imu,xhat])*1000,4).tolist()}
    print('[§2.5 PASS]',report)
    return report

if __name__=='__main__':
    verify_entry()
