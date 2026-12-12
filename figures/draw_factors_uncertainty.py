"""重绘 §9.2–9.3 的误差椭圆。

依赖 NumPy、Matplotlib 和中文字体。在任意目录运行
python3 draw_factors_uncertainty.py，图片写入本脚本所在目录。
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Circle, FancyBboxPatch, Ellipse, FancyArrowPatch

ROOT = Path(__file__).resolve().parent
NAVY, SLATE, TEAL, RUST = '#142f48', '#455f71', '#00776e', '#b94c20'
RULE, LIGHT, MUTED = '#c7d5dc', '#e5eeef', '#688295'
FONT = next((f for f in ['Noto Sans CJK SC','Noto Sans CJK JP','Microsoft YaHei',
                         'PingFang SC','WenQuanYi Zen Hei','SimHei']
             if f in {a.name for a in font_manager.fontManager.ttflist}), None)
if not FONT:
    raise RuntimeError('重绘前请安装 Noto Sans CJK 字体')
plt.rcParams.update({'font.family': FONT, 'mathtext.fontset': 'dejavusans',
                     'axes.unicode_minus': False, 'text.color': NAVY,
                     'axes.labelcolor': NAVY, 'savefig.facecolor':'white'})

def sheet(height):
    fig = plt.figure(figsize=(12, height/10), facecolor='white')
    ax = fig.add_axes([0,0,1,1], xlim=(0,120), ylim=(0,height))
    ax.set_aspect('equal')
    ax.set_axis_off()
    return fig, ax

def txt(ax, x,y,s,size=15,color=NAVY,weight='normal',ha='center',**kwargs):
    return ax.text(x,y,s,ha=ha,va='center',color=color,fontsize=size,weight=weight,**kwargs)

def rule(ax,x1,y1,x2,y2,color=RULE,width=1.,**kwargs):
    ax.plot([x1,x2],[y1,y2],color=color,lw=width,**kwargs)

def draw_uncertainty():
    # 单位 mm，轴向估计假设 9 点属于同一静止平面，单点噪声独立且共享截距误差。
    px=200.**2
    s2=20.**2/9+10.**2
    k=px/(px+s2)
    post=np.sqrt((1-k)*px)
    delta=-k*200.
    np.testing.assert_allclose([post,delta],[12.,-199.28],atol=0.005)
    sy=20. # 假设 y 向独立，始终不更新。没有把它当作另一项实验测量。
    fig,ax=sheet(69)
    txt(ax,3,64.8,'同样的误差椭圆，为什么位置会偏？',20.5,NAVY,'bold','left')
    txt(ax,117,64.8,'机器人静止    ·    位移真值为 0',13.3,SLATE,ha='right')
    rule(ax,3,60.5,117,60.5)
    txt(ax,3,56.5,'横板状态',13,SLATE,ha='left')
    txt(ax,59.5,56.5,'沿走廊的估计位移    $x$（mm）',13.4,SLATE)
    txt(ax,116.7,56.5,r'模型给出的 $\sigma_x$',13,SLATE,ha='right')
    # 三行同一比例，每行都是一个以 y=0 为中心的独立二维坐标系。
    origin=59.5
    scale=.167
    def x(t):return origin+t*scale
    for v in (-200,-100,0,100,200):
        rule(ax,x(v),18.1,x(v),52.5,SLATE if v==0 else LIGHT,
             1.23 if v==0 else 1,ls=(0,(3,3)) if v==0 else '-')
        txt(ax,x(v),15.5,'0' if v==0 else f'{v:+d}'.replace('-','−'),12.8,SLATE)
    for y0,mode,location,mu,sig,c in [
        (47.1,'未加入横板','预测中心 0 mm',0,200.,MUTED),
        (35.3,'横板静止','估计中心 0 mm',0,post,TEAL),
        (23.5,'横板前移 200 mm','估计偏差 −199.28 mm',delta,post,RUST)]:
        rule(ax,x(-229),y0,x(229),y0,RULE,0.92)
        txt(ax,3,y0+2.0,mode,14.3,c if c!=MUTED else NAVY,'bold','left')
        txt(ax,3,y0-2.2,location,11.35,SLATE,ha='left')
        txt(ax,116.7,y0,f'{sig:.0f} mm',17,c if c!=MUTED else NAVY,'bold','right')
        ax.add_patch(Ellipse((x(mu),y0),width=2*sig*scale,height=2*sy*scale,
                              facecolor=c+'2b',edgecolor=c,lw=2.0))
        ax.scatter([x(mu)],[y0],s=62,color=c,ec='white',lw=.9,zorder=4)
    ax.add_patch(FancyArrowPatch((x(-4),23.5),(x(delta+17),23.5),arrowstyle='-|>',
                                mutation_scale=16,lw=1.7,color=RUST,zorder=3))
    txt(ax,x(-90),26.0,'误把板的运动归给了机器人',11.5,RUST)
    rule(ax,3,12.2,117,12.2)
    txt(ax,3,8.3,r'虚线标出真值。色点是估计中心，椭圆半轴为模型报告的 $\sigma_x$ 和 $\sigma_y$。',13.4,NAVY,ha='left')
    txt(ax,3,4.1,r'三行均按相同比例绘制。为展示二维截面，假设横向与轴向独立，横向 $\sigma_y$ 固定为 20 mm。',12.4,SLATE,ha='left')
    fig.savefig(ROOT/'ch09_uncertainty.png',dpi=200)
    plt.close(fig)

if __name__=='__main__':
    draw_uncertainty()
