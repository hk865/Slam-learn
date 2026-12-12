"""天线与轮轴的两个独立平面运动算例。用 NumPy、Matplotlib 与中文字体重绘。"""
from pathlib import Path
import sys
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager
from matplotlib.patches import FancyArrowPatch
P=Path(__file__).resolve().parent
sys.path.insert(0,str(P.parent/'verify'))
from check_sensors import Rz, drive, run

font=next(f for f in ('Noto Sans CJK SC','Noto Sans CJK JP','Microsoft YaHei','PingFang SC','SimHei') if f in {x.name for x in font_manager.fontManager.ttflist})
ink,teal,warm,grey,light='#143449','#00776c','#bb4a25','#486574','#c7dadd'
plt.rcParams.update({'font.family':font,'font.size':12,'text.color':ink,'figure.facecolor':'white','axes.unicode_minus':False})
fig=plt.figure(figsize=(13.6,6.68))
def lab(ax,x,y,t,c=ink,n=12,b=False,a='left',**kw):
    return ax.text(x,y,t,color=c,fontsize=n,ha=a,va='center',weight='bold' if b else 'normal',**kw)
def arrow(ax,xy,end,c,lw=1.8):
    ax.add_patch(FancyArrowPatch(xy,end,arrowstyle='-|>',color=c,lw=lw,mutation_scale=14,shrinkA=0,shrinkB=0))
def plot(x0,w,xlim,ylim):
    a=fig.add_axes([x0,.146,w,.646])
    a.set(xlim=xlim,ylim=ylim,aspect='equal')
    a.axis('off')
    return a
fig.text(.03,.92,'A    原地左转 90°',size=17,weight='bold')
fig.text(.03,.861,'轮轴中心不动，天线在车头方向前伸 0.60 m。',size=12.4,color=grey)
fig.text(.533,.92,'B    右轮多走 40 mm',size=17,weight='bold')
fig.text(.533,.861,'车头起初向右。轮距 500 mm，三条弧线共用一个转心。',size=12.4,color=grey)
fig.add_artist(plt.Line2D([.505,.505],[.06,.953],transform=fig.transFigure,color=light,lw=1))
a=plot(.018,.474,(-.29,.99),(-.19,.79))
ts=np.linspace(0,np.pi/2,141)
for d in np.arange(0,.601,.2):
    a.plot([-.055,.7],[d,d],color='#e7f1ee',lw=.9)
    a.plot([d,d],[-.05,.7],color='#e7f1ee',lw=.9)
pts=np.array([(Rz(t)@np.array([.60,0.,0.]))[:2] for t in ts])
a.plot(*pts.T,color=warm,lw=2.55)
arrow(a,pts[67],pts[72],warm)
for x,y in [pts[0],pts[-1]]:
    a.plot([0,x],[0,y],color=teal,lw=2.6)
    a.scatter([x],[y],s=102,c=warm,zorder=5,edgecolors='white')
a.plot(*pts[[0,-1]].T,ls=(0,(4,3)),color=ink,lw=1.55)
a.scatter([0],[0],s=140,c=ink,zorder=6)
lab(a,.3,.305,' 84.85 cm ',ink,12.7,True,'center',rotation=-45,bbox={'fc':'white','ec':'none','pad':1})
lab(a,-.025,.705,'终点  (10, 5.6) m',warm,12.5,True)
lab(a,.6,-.089,'起点  (10.6, 5) m',warm,12.5,True,'center')
lab(a,-.02,-.087,'IMU  (10, 5) m',ink,12.2,True,'center')
lab(a,.30,-.035,'0.60 m',teal,11.8,True,'center')
lab(a,.521,.504,'天线轨迹',warm,12)
arrow(a,(-.2,.245),(-.2,.42),grey,1.25)
lab(a,-.2,.477,'北',grey,11,False,'center')
arrow(a,(-.2,.245),(-.085,.245),grey,1.25)
lab(a,-.125,.195,'东',grey,11,False,'center')
b=plot(.519,.467,(-329,557),(-311,311))
s,yaw,xy=drive(100.,140.,500.)
start=np.array([[0,250],[0,0],[0,-250.]])
u=np.linspace(0,yaw,241)
Q=[]
for k,((x0,y0),title,L,c) in enumerate(zip(start,['左轮','中点','右轮'],[100,120,140],[teal,ink,warm])):
    r=L/yaw
    q=np.stack((r*np.sin(u),y0+r*(1-np.cos(u))),axis=1)
    Q.append(q[-1])
    b.plot(*q.T,c=c,lw=3)
    b.scatter(*q[0],s=40,c=c,zorder=5)
    b.scatter(*q[-1],s=52,c=c,zorder=5)
    lab(b,-136,y0,title,c,13,True,'center')
    lab(b,201,q[-1,1],f'{L} mm',c,13,True)
    if k!=1:
        for t,alpha in [(q[0],0),(q[-1],yaw)]:
            f=t+np.array([[-24,0],[24,0]])@Rz(alpha)[:2,:2].T
            b.plot(*f.T,color=c,lw=9,solid_capstyle='round')
Q=np.array(Q)
np.testing.assert_allclose(Q[1],xy)
b.plot(*start.T,c=grey,ls=(0,(3,3)),zorder=0)
b.plot(*Q.T,c=ink,lw=1.65,zorder=0)
arrow(b,(0,114),(106,114),grey,1.4)
arrow(b,Q[1]+[-1,114],Q[1]+[105,114+106*np.tan(yaw)],teal,1.6)
lab(b,260,125,'转过 0.080 rad',teal,11.8,True)
lab(b,-70,-108,'起始轮轴',grey,11.5,False,'right')
lab(b,175,-108,'终止轮轴',ink,11.5)
b.plot([-62,0],[-108,-108],c=light,lw=1.2)
b.plot([129,166],[-108,-108],c=light,lw=1.2)
fig.text(.03,.055,'虚线连接两个天线位置，表示位移的长度。',color=grey,size=12.2)
fig.text(.533,.055,'中点前移 119.872 mm，同时向左偏移 4.797 mm。',color=grey,size=12.2)
run()
fig.savefig(P/'antenna_wheels.png',dpi=185)
