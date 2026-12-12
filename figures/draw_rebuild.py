"""重绘 §6.2 的同墙两帧剖面。运行 python3 draw_rebuild.py，需要 NumPy、Matplotlib 与中文字体。"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D

NAVY, TEAL, RUST, SLATE = '#142f48','#00776e','#b94c20','#455f71'
font = next((f for f in ['Noto Sans CJK SC','Noto Sans CJK JP','Microsoft YaHei',
                         'PingFang SC','WenQuanYi Zen Hei','SimHei']
             if f in {q.name for q in font_manager.fontManager.ttflist}), None)
if not font:
    raise RuntimeError('重绘前请安装 Noto Sans CJK 字体')
plt.rcParams.update({'font.family':font,'mathtext.fontset':'dejavusans',
                     'text.color':NAVY,'axes.labelcolor':SLATE,'axes.unicode_minus':False})

def ty(cm):
    T=np.eye(4)
    T[1,3]=cm
    return T

def profiles():
    # 剖面只画 x,y，点在 z 方向也铺开，统计量用完整的 3D 齐次坐标求得。
    strips=[]
    for offset in (0,2.5):
        x,z=np.meshgrid(2.5+offset+np.arange(8)*5,[-15,0,15])
        strips.append(np.column_stack([x.ravel(),np.zeros(x.size),z.ravel(),np.ones(x.size)]))
    moments=[p.T@p for p in strips]
    # 两种修正均从初始状态出发，点集归属与观测权重不变。
    for transform,target in [((ty(0),ty(30)),[15,15]),((ty(-15),ty(15)),[0,15]),
                             ((ty(0),ty(0)),[0,0])]:
        points=[p@T.T for p,T in zip(strips,transform)]
        mixed=sum(T@M@T.T for T,M in zip(transform,moments))
        stacked=np.vstack(points)
        np.testing.assert_allclose(stacked.T@stacked,mixed)
        mean=mixed[1,3]/mixed[3,3]
        std=np.sqrt(max(mixed[1,1]/mixed[3,3]-mean**2,0))
        np.testing.assert_allclose([mean,std],target)
        np.testing.assert_allclose([mean,std],[stacked[:,1].mean(),stacked[:,1].std()])
        yield points,mean,std

def render():
    fig=plt.figure(figsize=(12,6.8),facecolor='white')
    def line(y):
        fig.add_artist(Line2D([.03,.97],[y,y],transform=fig.transFigure,color='#c7d5dc',lw=1))
    def note(x,y,s,sz=14,c=NAVY,w='normal',ha='left'):
        fig.text(x,y,s,size=sz,color=c,weight=w,va='center',ha=ha)
    note(.03,.937,'墙的中心回到原位，重影就消失了吗？',20.6,w='bold')
    note(.97,.937,'墙面剖面   ·   法向位置 $y$（cm）',13,SLATE,ha='right')
    line(.881)
    keys=[Line2D([],[],marker='o',color=TEAL,linestyle='none',markersize=8,label='第 10 帧'),
          Line2D([],[],marker='D',color=RUST,linestyle='none',markersize=7.5,label='第 200 帧'),
          Line2D([],[],color=NAVY,linestyle='--',lw=1.6,label='真实墙面  $y=0$')]
    fig.legend(handles=keys,bbox_to_anchor=(.5,.828),loc='center',ncol=3,frameon=False,
               columnspacing=3.0,handletextpad=.5,fontsize=13.7)
    titles=['A   两次扫描叠加','B   整体平移 −15 cm','C   只移第 200 帧 −30 cm']
    captions=['两层相差 30 cm','均值复原，层间距没变','两层都回到真实墙面']
    for j,(points,mean,std) in enumerate(profiles()):
        left=.066+j*.312
        center=left+.135
        note(center,.728,titles[j],15.1,NAVY,'bold','center')
        ax=fig.add_axes([left,.313,.270,.363],xlim=(-1,47),ylim=(-20,35))
        for k in ['left','right','top','bottom']:
            ax.spines[k].set_visible(False)
        ax.set_xticks([])
        ax.set_yticks([-15,0,15,30],['−15','0','15','30'])
        ax.tick_params(axis='y',colors=SLATE,labelsize=11.5,length=0,pad=4)
        ax.set_facecolor('#f5f8f9')
        for q in [-15,15,30]:
            ax.axhline(q,color='#dce6eb',lw=.9,zorder=0)
        ax.axhline(0,color=NAVY,lw=1.5,dashes=(5,3),zorder=1)
        for i,xy in enumerate(points):
            ax.scatter(xy[:8,0],xy[:8,1],s=73 if i==0 else 55,color=(TEAL,RUST)[i],
                       edgecolors='white',linewidth=.8,marker=('o','D')[i],zorder=3)
        if j:
            for before,after,c in ([(0,-15,TEAL),(30,15,RUST)] if j==1 else [(30,0,RUST)]):
                x=43.8
                ax.annotate('',xy=(x,after),xytext=(x,before),
                            arrowprops=dict(arrowstyle='-|>',lw=1.75,color=c,mutation_scale=15))
        note(center,.261,captions[j],14,TEAL if j==2 else NAVY,'bold','center')
        note(center,.194,rf'$\mu_y = {mean:.0f}$ cm     $\sigma_y = {std:.0f}$ cm',14,SLATE,ha='center')
    line(.139)
    note(.03,.075,'两帧等点数、等权重，忽略测量噪声。B 和 C 各自从 A 出发。图中只计算两帧错位带来的法向标准差。',12.95,SLATE)
    fig.savefig(Path(__file__).with_name('06_rebuild.png'),dpi=200)
    plt.close(fig)

if __name__=='__main__':
    render()
