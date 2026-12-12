"""Run python3 -B figures/draw_ch14_wall.py with NumPy, Matplotlib and a Chinese font."""
from pathlib import Path
import sys
from matplotlib import use
use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FormatStrFormatter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'verify'))
from check_map import _thin_wall_cases


def main():
    _, _, cases = _thin_wall_cases()
    fonts = {f.name for f in font_manager.fontManager.ttflist}
    plt.rcParams.update({
        'font.family': next(f for f in ('Noto Sans CJK SC', 'Noto Sans CJK JP',
                                         'Microsoft YaHei', 'SimHei', 'PingFang SC') if f in fonts),
        'axes.unicode_minus': False, 'font.size': 12
    })
    navy, teal, orange = '#173246', '#00776f', '#bc5125'
    fig, ax = plt.subplots(figsize=(9,3.8))
    fig.subplots_adjust(left=.235, right=.96, top=.78, bottom=.24)
    fig.text(.045,.9,'同一组观测，改变分桶规则',color=navy, weight='bold',fontsize=17)
    fig.text(.045,.81,'深色竖线是正面点，虚线标出背面真值。仅允许沿 x 轴修正位姿。',color=navy,fontsize=11.5)
    ax.set(xlim=(1.975,2.15), ylim=(-.45,1.48), xticks=[2.,2.03,2.06,2.09,2.12,2.15],yticks=[])
    ax.xaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    for s in ('top','left','right'):
        ax.spines[s].set_visible(False)
    ax.spines['bottom'].set_color('#adc0c1')
    ax.tick_params(axis='x', colors=navy)
    ax.set_xlabel('重投影点的位置 x（m）', color=navy)
    ax.axvline(2.12, color='#7d97a3', ls=(0,(3,2)), lw=1.7,zorder=1)
    for y,k,label,c in [(1,'merged','合并两侧',orange),(0,'separate','按朝向分面',teal)]:
        w = cases[k]['thickness_mm']
        end = 2. + w / 1000
        ax.text(-.035,y,label,transform=ax.get_yaxis_transform(),ha='right',va='center',
                weight='bold',color=c,fontsize=14)
        ax.fill_between([2,end], y-.32,y+.32,color=c,alpha=.09)
        ax.vlines([2.,end],y-.33,y+.33,colors=[navy,c],lw=4,zorder=3)
        ax.annotate('',(end,y-.16),(2.,y-.16),
                    arrowprops=dict(arrowstyle='<->',lw=1.5,color=c,mutation_scale=13))
        ax.text((end+2)/2,y+.10,f'{w:.0f} mm',ha='center',va='center',color=c,weight='bold',fontsize=15)
    ax.annotate('偏移 60 mm',(2.09,1),ha='center',va='center',color=orange)
    fig.savefig(ROOT / 'figures' / 'ch14_wall.png',dpi=175,bbox_inches='tight',pad_inches=.2)
    plt.close(fig)


if __name__=='__main__':
    main()
