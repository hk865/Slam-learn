"""§2.5 由 312 个三维点的配对轨迹画出同一个点的最近邻变化。"""
import sys
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, font_manager
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'verify'))
from observe import scene, align, icp

font=next(f for f in ('Noto Sans CJK SC','Noto Sans CJK JP','Microsoft YaHei','PingFang SC','SimHei') if f in {x.name for x in font_manager.fontManager.ttflist})
ink,teal,warm,grey,light='#143449','#00776c','#bc4b25','#4d6974','#cee0e3'
plt.rcParams.update({'font.family':font,'font.size':12,'text.color':ink,'figure.facecolor':'white','axes.unicode_minus':False})
u,v,_,q=scene()
Q=np.vstack([q[(u%35==0)&(v%35==0)],q[(u==380)&(v==250)]])
trace=icp(Q,.12,.08)
k=116
T=np.eye(3)
t=np.array([.08,0.,0.])
A=Q-[.12,0.,0.]
fig=plt.figure(figsize=(13,5.16))
fig.text(.023,.904,'同一个源点，最近邻在哪一轮换了？',weight='bold',fontsize=17)
fig.text(.023,.828,'第 116 号源点在三维空间搜索。图中只投影到 x–z 平面，坐标原点是它的真实目标点。',fontsize=12,color=grey)
for i,name in enumerate(['初始查询','重新配对','再次更新']):
    B=A@T.T+t
    j=((B[:,None,:]-Q[None,:,:])**2).sum(-1).argmin(1)
    m=j[k]
    assert m==[115,116,116][i]
    np.testing.assert_allclose(t[0],trace[i][2],atol=1e-10)
    p=(B[k]-Q[k])*1000
    a=(Q[k-1]-Q[k])*1000
    scale=1000*np.linalg.norm(B[k]-Q[m])
    offset=.025+.331*i
    ax=fig.add_axes([offset,.235,.30,.43])
    ax.set(xlim=(-91,16),ylim=(-29,32),aspect='equal')
    ax.axis('off')
    ax.axhline(0,color=light,lw=1)
    ax.axvline(0,ymin=.19,ymax=.77,color=light,lw=1)
    ax.text(a[0],a[2]+9,'115',ha='center',color=grey,fontsize=12)
    ax.text(0,10,'116',ha='center',weight='bold',color=teal,fontsize=12)
    c=teal if m==k else warm
    if i<2:
        ax.plot([p[0],(Q[m]-Q[k])[0]*1000],[p[2],(Q[m]-Q[k])[2]*1000],color=c,lw=2.2)
    ax.scatter([a[0],0],[a[2],0],s=96,c=[grey,teal],marker='s',zorder=3)
    ax.scatter([p[0]],[p[2]],s=250,facecolor='none',edgecolor=warm,lw=2.2,zorder=4)
    ax.annotate('源点',xy=(p[0],p[2]-4),xytext=(p[0]-6,-16),color=warm,fontsize=11,ha='center',
                arrowprops={'arrowstyle':'-','color':warm,'lw':1})
    fig.text(offset,.704,f'{i}    {name}',fontsize=14,weight='bold',color=ink)
    fig.text(offset,.19,f'最近邻  {m}     ·     距离  {scale:.2f} mm',fontsize=13,color=c,weight='bold')
    fig.text(offset,.112,f'整帧平移估计    {1000*t[0]:.3f} mm',fontsize=11.8,color=grey)
    if i:
        fig.add_artist(plt.Line2D([offset-.019]*2,[.088,.754],transform=fig.transFigure,color=light,lw=1))
    T,t=align(A,Q[j])
fig.text(.023,.023,'方块表示地图点，橙色空心圆表示变换后的源点。距离按三维坐标计算。点编号从 0 起。',fontsize=10.6,color=grey)
fig.savefig(P/'icp_step.png',dpi=175)
