"""重绘 §2.5 的停车场点云与水平位移分解。

数据来自 Xiangcheng Hu 等人的 DCReg，固定版本
https://github.com/JokerJohn/DCReg/tree/8ce8451b15491a4bbe17cf85ab02a8bed6696861/DCReg/data/Parking-Lot-example
将上述目录中的 parkinglot_raw_1976_frame.pcd 和 parkinglot_raw_1976_info.txt
保存到同一文件夹。安装 NumPy、Matplotlib 和中文字体后执行
python3 figures/draw_parking.py /path/to/Parking-Lot-example

只用文件中两组已给定的 4×4 矩阵投影同一批点。没有使用先验地图或位姿真值。
"""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt, font_manager, patheffects
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrowPatch
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent
IDS = [6762, 6554]  # 从 PCD 文本数据区的第 0 行开始编号
EXPECTED = {
    "parkinglot_raw_1976_frame.pcd": "306fb65b6b61a3823c304d90dfb5dff582db09e266a8c7869efdfc892d0000fe",
    "parkinglot_raw_1976_info.txt": "af5ebbf6bc53141b5cbd18bfc2d6bd94ac628fed7765819fbac56a443b9e34b5",
}
INK, TXT, RULE = '#13334b', '#426072', '#d6e2e5'
A, B, T = '#ba4620', '#00736d', '#253f57'


def data(folder):
    for name, sha in EXPECTED.items():
        source = (folder / name).read_bytes().replace(b'\r\n', b'\n')
        if hashlib.sha256(source).hexdigest() != sha:
            raise ValueError(f"{name} 与图示版本不符，请下载脚本说明中的固定版本。")
    cloud, info = ((folder / n).read_text().splitlines() for n in EXPECTED)
    raw = np.loadtxt(cloud[cloud.index('DATA ascii')+1:])[:, :3]
    assert raw.shape == (7046, 3)
    def pose(which):
        start = info.index(which + ' Pose Matrix (4x4):') + 1
        matrix = np.loadtxt(info[start:start+4])
        np.testing.assert_allclose(matrix[3], [0, 0, 0, 1])
        return matrix[:3, :3], matrix[:3, 3]
    R0, t0 = pose('Initial')
    R1, t1 = pose('Final')
    # 先在三维中变换，再取地图的 x、y 两个分量。原点平移只用于显示。
    q0 = raw @ R0.T + t0
    q1 = raw @ R1.T + t1
    xy = (q0 - t0)[:, :2]                  # m
    translation = (t1 - t0)[:2] * 100      # cm
    rotation = (raw @ (R1 - R0).T)[:, :2] * 100
    delta = (q1 - q0)[:, :2] * 100
    np.testing.assert_allclose(delta, translation + rotation, atol=1e-10)
    np.testing.assert_allclose(np.linalg.norm(delta[IDS], axis=1), [30.57274249, 7.46181677], atol=1e-6)
    for i in IDS:
        print(f'{i}:  p(m)={raw[i]}, q0(m)={q0[i]}, q1(m)={q1[i]}, '
              f'dT_xy(cm)={translation}, dR_xy(cm)={rotation[i]}, Δq_xy(cm)={delta[i]}')
    return xy, translation, delta


def plot(folder):
    xy, dt, delta = data(folder)
    norms = np.linalg.norm(delta, axis=1)
    fonts = {x.name for x in font_manager.fontManager.ttflist}
    family = next((f for f in ['Noto Sans CJK SC', 'Noto Sans CJK JP', 'Microsoft YaHei',
                              'PingFang SC', 'WenQuanYi Zen Hei', 'SimHei'] if f in fonts), None)
    if not family:
        raise RuntimeError('请先安装 Noto Sans CJK 等中文字体')
    plt.rcParams.update({'font.family':family, 'font.size':12, 'text.color':INK,
                         'axes.edgecolor':RULE,'axes.labelcolor':TXT,
                         'axes.unicode_minus':False,'xtick.color':TXT,'ytick.color':TXT})
    fig = plt.figure(figsize=(13.2, 7.8), facecolor='white')
    def text(x,y,s,c=INK,sz=13,weight='normal',ha='left'):
        fig.text(x,y,s,ha=ha,va='center',color=c,fontsize=sz,fontweight=weight)
    text(.035,.945,'同一次位姿修正，距离相近的两个点为何移动了不同的距离？',sz=19,weight='bold')
    text(.035,.887,'DCReg  停车场第 1976 帧    /    7,046 个激光点    /    固定点云，分别代入给定的初始位姿与优化后位姿',TXT,12)
    text(.065,.798,'初始位置俯视图   ·   颜色表示水平位移',sz=14,weight='bold')
    text(.546,.798,'位移分解   ·   将两点的起点重合',sz=14,weight='bold')
    def setup(ax):
        ax.set_aspect('equal')
        ax.set_axisbelow(True)
        ax.grid(True, color='#e5edef', linewidth=.8)
        ax.tick_params(length=0, pad=5, labelsize=10)
        ax.set_facecolor('#fafcfc')
        for spine in ax.spines.values():
            spine.set_linewidth(.8)
    left = fig.add_axes([.047,.143,.400,.605])
    setup(left)
    left.set(xlim=(-21,21),ylim=(-21,21),xticks=[-20,-10,0,10,20],yticks=[-20,-10,0,10,20])
    left.set_ylabel('y  /  m',labelpad=1,fontsize=11)
    left.set_xlabel('x  /  m',labelpad=1,fontsize=11)
    colors=LinearSegmentedColormap.from_list('shift',['#21466e','#00847b','#6a9c75','#dda043','#c94422','#8c322b'])
    m=left.scatter(*xy.T, c=norms,cmap=colors,vmin=0,vmax=36,s=4.3,lw=0,alpha=.88)
    halo=[patheffects.withStroke(linewidth=4,foreground='white')]
    for i,tag,c,shift in zip(IDS,'AB',[A,B],[(2.4,.4),(-2.25,-1.9)]):
        x,y = xy[i]
        left.plot([0,x],[0,y],color=INK,lw=1.1,ls=(0,(4,4)),alpha=.65)
        left.scatter(x,y,c=c,s=77,edgecolors='white',linewidths=1.9,zorder=4)
        left.scatter(x,y,s=139,facecolors='none',edgecolors=c,linewidths=1.4,zorder=4)
        left.text(x+shift[0],y+shift[1],tag,ha='center',va='center',color=c,fontsize=15,
                  fontweight='bold',path_effects=halo,zorder=6)
    left.scatter([0],[0],c=T,marker='s',s=62,edgecolors='white',linewidths=1.2,zorder=4)
    left.text(1.2,-.35,'雷达原点',ha='left',va='center',fontsize=11,fontweight='bold',
              path_effects=halo,zorder=6)
    bar=fig.add_axes([.080,.041,.27,.015])
    cbar=fig.colorbar(m,cax=bar,orientation='horizontal',ticks=[0,9,18,27,36])
    cbar.outline.set_visible(False)
    cbar.ax.tick_params(labelsize=9.2,length=0,pad=2)
    text(.364,.048,'厘米',TXT,10.4)
    right = fig.add_axes([.524,.324,.443,.424])
    setup(right)
    right.set(xlim=(-5,35),ylim=(-13,9.5),xticks=[0,10,20,30],yticks=[-10,-5,0,5])
    right.set_ylabel('Δy  /  cm',fontsize=11,labelpad=1)
    right.text(34.8,-15.4,'Δx  /  cm',fontsize=10.6,ha='right',va='center',color=TXT)
    def arrow(a,b,c,dashed=False):
        right.add_patch(FancyArrowPatch(a,b,arrowstyle='-|>',mutation_scale=14,
                         linewidth=1.9 if dashed else 2.3,linestyle=(0,(3,2)) if dashed else '-',
                         color=c,shrinkA=3.5,shrinkB=2,zorder=3))
    def point(a,c):
        right.scatter(*a,c=c,s=31,edgecolors='white',lw=.7,zorder=5)
    zero=np.zeros(2)
    arrow(zero,dt,T)
    for i,c in zip(IDS,[A,B]):
        arrow(dt,delta[i],c)
        arrow(zero,delta[i],c,True)
        point(delta[i],c)
    point(zero,T)
    point(dt,T)
    def label(x,y,s,c=T,ha='center'):
        right.text(x,y,s,fontsize=11.5,color=c,fontweight='bold',va='center',ha=ha,
                   path_effects=halo,zorder=6)
    label(-.5,1.5,'起点',ha='right')
    label(dt[0],dt[1]-1.73,f'共同平移  {np.linalg.norm(dt):.2f} cm')
    label(22.1,-7.65,'A 的旋转项',A)
    label(10.0,2.85,'B 的旋转项',B)
    label(31.3,.25,'A',A)
    label(4.0,7.08,'B',B)
    text(.527,.235,'虚线为合位移，实线为平移与旋转各自的贡献。',TXT,11.9)
    for x,s in [(.527,'点号（从 0 起）'),(.782,'初始水平距离'),(.954,'水平位移')]:
        text(x,.166,s,TXT,11.2,ha='left' if x==.527 else 'right')
    fig.add_artist(Line2D([.527,.954],[.141,.141],color=RULE,lw=1))
    for i,c,tag,y in zip(IDS,[A,B],'AB',[.108,.05]):
        text(.527,y,f'{tag}     {i}',c,13,'bold')
        text(.782,y,f'{np.linalg.norm(xy[i]):.3f} m',INK,13,ha='right')
        text(.954,y,f'{norms[i]:.2f} cm',c,13.8,'bold',ha='right')
    fig.savefig(ROOT/'parking_icp.png',dpi=180,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder',type=Path,help='DCReg 的 Parking-Lot-example 目录')
    plot(parser.parse_args().folder)
