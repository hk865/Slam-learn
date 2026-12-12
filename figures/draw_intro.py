"""在教材根目录运行 python3 figures/draw_intro.py。需 NumPy、Matplotlib 和中文字体。"""
from pathlib import Path
import sys
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, font_manager
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'verify'))
from observe import scene, F, B, CX, CY, OFFSET, project
font=next(f for f in ['Noto Sans CJK SC','Noto Sans CJK JP','Microsoft YaHei','PingFang SC','WenQuanYi Zen Hei'] if f in [m.name for m in font_manager.fontManager.ttflist])
ink='#16354b';slate='#456374';green='#00766e';clay='#bc4e23';mist='#ecf5f2';line='#cfdfdf'
plt.rcParams.update({'font.family':font,'font.size':12,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':line,'xtick.color':slate,'ytick.color':slate,'axes.unicode_minus':False,'figure.facecolor':'white'})
def save(f,name):
    f.savefig(HERE/(name+'.png'),dpi=170,bbox_inches='tight',pad_inches=.16)
    plt.close(f)
def plain(w=11,h=5):
    fig=plt.figure(figsize=(w,h))
    ax=fig.add_axes([0,0,1,1]);ax.set(xlim=(0,w),ylim=(0,h));ax.axis('off')
    return fig,ax
def txt(ax,x,y,s,c=ink,size=13,b=False,ha='left'):
    ax.text(x,y,s,fontsize=size,color=c,fontweight=('bold' if b else 'normal'),ha=ha,va='center')
def cloudviews():
    u,v,d,Q=scene();z=Q[:,2];i=np.flatnonzero((u==380)&(v==250))[0]
    cmap=LinearSegmentedColormap.from_list('depth',['#cb5926','#edb45f','#96ceb0','#379697','#244769','#132942'])
    colors=cmap(np.clip((z-2.1)/2.9,0,1))
    fig=plt.figure(figsize=(12,5.28))
    fig.text(.005,.960,'从同一对相机恢复车库中的三维点',fontsize=17,fontweight='bold')
    for j,title in enumerate(('左相机视角','绕竖直轴换一个视角')):
        ax=fig.add_axes([.004+j*.502,.19,.488,.64])
        ax.set_title(title,loc='left',fontsize=13,color=ink,pad=7)
        if j==0:
            A=u;V=v
        else:
            th=np.deg2rad(25)
            R=np.array([[np.cos(th),0,np.sin(th)],[0,1,0],[-np.sin(th),0,np.cos(th)]])
            view=(Q-[.15,0,2.85])@R.T+[0,0,3.52]
            A=900*view[:,0]/view[:,2]+370; V=900*view[:,1]/view[:,2]+249
        # 以投影深度由远向近渲染，未观测到的位置留白
        order=np.argsort((view[:,2] if j else z))[::-1]
        ax.set_facecolor('#f4f7f9')
        ax.scatter(A[order],V[order],s=(.9 if j else .95),c=colors[order],lw=0,edgecolors='none',marker='s',rasterized=True)
        ax.scatter(A[i],V[i],s=170,lw=3.8,edgecolors='white',facecolors='none')
        ax.scatter(A[i],V[i],s=173,lw=1.5,edgecolors=ink,facecolors='none')
        ax.annotate('Q',xy=(A[i]+6,V[i]-8),xytext=(A[i]+60,V[i]-83),ha='center',va='center',fontsize=13,fontweight='bold',bbox=dict(boxstyle='round,pad=.22',fc='white',ec='none'),arrowprops=dict(arrowstyle='-',color=ink,lw=1.5))
        ax.set(xlim=(0,740),ylim=(499,0),xticks=[],yticks=[])
    cax=fig.add_axes([.007,.085,.36,.034])
    col=mpl.colorbar.ColorbarBase(cax,cmap=cmap,norm=mpl.colors.Normalize(2.1,5),orientation='horizontal')
    col.set_ticks([2.1,3,4,5]);col.ax.tick_params(labelsize=10)
    fig.text(.397,.085,'颜色表示原视角深度（米）     圆圈标出同一个三维点 Q',color=slate,fontsize=11.4)
    fig.text(.397,.023,'Middlebury 2014   /   Motorcycle     ·     343,274 个有效样本',color=slate,fontsize=10.6)
    save(fig,'01_scene')
def optics():
    f,ax=plain(11,4.62)
    txt(ax,.1,4.35,'同一时刻与不同时间，三条视线各自告诉了我们什么？',size=16,b=True)
    txt(ax,.12,3.85,'俯视相机沿 x 轴的位置。为看清基线，图中横向放大。',slate,11)
    x=lambda a: .92+44*a
    q=.16529490984;Y=3.32
    entries=[(0,'左相机  0 s','x = 0','380.00 px',green),(.12,'左相机  0.20 s','x = 120 mm','330.05 px',clay),(B,'右相机  0 s','x = 193 mm','330.75 px',ink)]
    for xx,title,pos,col,c in entries:
        t=x(xx)
        ax.plot([t,x(q)],[1.52,Y],color=c,lw=2.2,zorder=2)
        ax.scatter(t,1.52,marker='s',s=82,c=c,zorder=3)
        txt(ax,t,1.14,title,c,12.3,True,'center')
        txt(ax,t,.8,pos,slate,11.4,False,'center')
        txt(ax,t,.39,col,c,14,True,'center')
    ax.plot([.36,10.4],[1.52,1.52],lw=1,color=line);ax.scatter(x(q),Y,c=ink,s=68,zorder=4)
    txt(ax,x(q)+.2,Y+.04,'Q   深度 2.390 m',ink,12.4,True)
    txt(ax,.2,2.83,'同一相机的横移',clay,11,True)
    txt(ax,.2,2.52,'像素改变 49.95',clay,11)
    txt(ax,.2,2.03,'同一时刻的双目',green,11,True)
    txt(ax,.2,1.74,'视差 49.25 px',green,11)
    save(f,'01_rays')
def bins():
    f,ax=plain(11,5.13)
    txt(ax,.03,4.88,'保存十个数以后，还能把越界的点找回来吗？',size=16,b=True)
    txt(ax,.04,4.4,'只画 x 坐标（厘米）。两组各有 4 个点，坐标和为 14，平方和为 70，y、z 都相同。',slate,12)
    scale=lambda x:1.95+x*.74
    border=scale(10)
    ax.add_patch(Rectangle((border,.85),10.9-border,3.03,fc='#fff1e6',ec='none'))
    ax.plot([border,border],[.81,3.91],c=clay,lw=1.45,ls='--')
    txt(ax,border,4.05,'10 cm 边界',clay,11,True,'center')
    for y,s,off,col in [(3.56,'A   原位置',0,green),(2.93,'B   原位置',0,ink),(1.97,'A   移动后',3.5,green),(1.34,'B   移动后',3.5,ink)]:
        A=[0,3,5,6] if s[0]=='A' else [1,2,4,7]
        txt(ax,.07,y,s,col,12.5,True)
        ax.plot([scale(0),scale(11.8)],[y,y],lw=1,c=line)
        for x in np.array(A)+off:
            ax.scatter(scale(x),y,s=102,c=col if x<10 else clay,zorder=3,edgecolors='white',lw=1)
    for x in range(12):txt(ax,scale(x),.77,str(x),slate,10,False,'center')
    txt(ax,.07,.27,'两组都向右平移 3.5 cm。A 仍有 4 点留在原格，B 有 1 点进入右侧相邻格。',ink,12,True)
    txt(ax,scale(10.5)+.18,1.34,'10.5',clay,11.4,True)
    save(f,'06_bins')

if __name__=='__main__':
    cloudviews();optics();bins()
