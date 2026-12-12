"""离线教材。解压后在根目录运行 python3 render.py
依赖 Python 3.10+、markdown-it-py 3、Node.js、Graphviz dot 和中文字体。
读本的数学渲染库与字体来自原有读本，随附许可见 reader/LICENSE。
"""
from pathlib import Path
import io,zipfile
import os,re,sys,json,base64,html,subprocess,collections,mimetypes
from urllib.parse import unquote
try:
    from markdown_it import MarkdownIt
except ModuleNotFoundError:
    sys.path.append('/usr/lib/python3/dist-packages')
    from markdown_it import MarkdownIt
from mermaid_render import render as draw_mermaid
import tempfile
HOME=Path(__file__).resolve().parent
work=Path(sys.argv[1] if len(sys.argv)>1 else HOME).resolve()
out=Path(sys.argv[2]) if len(sys.argv)>2 else HOME/'Slam-learn-observations.html'
k=HOME/'reader'
def uri(f,typ=None):
    return 'data:'+(typ or mimetypes.guess_type(f.name)[0] or 'application/octet-stream')+';base64,'+base64.b64encode(f.read_bytes()).decode()
def experiments():
    # run_all.py needs sibling modules, and observe.py reads the stereo disparity file.
    files=sorted((work/'verify').glob('*.py'))+sorted((work/'data').glob('*.txt'))+sorted((work/'data').glob('*.npz'))
    if not files:return ''
    fp=io.BytesIO()
    with zipfile.ZipFile(fp,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for f in files:
            if f.is_file():z.writestr(zipfile.ZipInfo(f.relative_to(work).as_posix()),f.read_bytes(),compress_type=zipfile.ZIP_DEFLATED)
    blob=base64.b64encode(fp.getvalue()).decode()
    return '<p class="bundle"><a href="data:application/zip;base64,'+blob+'" download="LiDAR-SLAM-Experiments.zip">下载数值实验包</a>　含验证脚本与配套数据。解压后在含有 <code>verify</code> 的目录运行书中的命令。</p>'
mathcss=(k/'katex.css').read_text()
nfont=mathcss.count('data:font/woff2;')
assert not re.search('url\\((?!data:)',mathcss)
parser=MarkdownIt('commonmark',{'html':True}).enable('table').enable('strikethrough')
topic={1:'SLAM 全貌',2:'刚体运动与统一观测',3:'非线性最小二乘',4:'卡尔曼滤波',5:'因子图',6:'地图的存储与修改',7:'地图表示',8:'几何匹配',9:'选点与退化诊断',10:'运动与地形先验',11:'视觉与惯性',12:'耦合与时间窗口',13:'重访与位姿图',14:'地图重优化',15:'动态与半静态',16:'语义与场景图',17:'表面与外观',18:'标定与评测'}
vols=['','数学与估计','地图','多模态前端','后端与地图优化','扩展与评测']
cn='〇一二三四五'
intro={'README.md':('home','阅读导览'),'appendix_a_math_and_symbols.md':('symbols','符号与数学约定'),'appendix_b_backbone_papers.md':('papers','骨架论文与延伸')}
sections=sorted(work.glob('vol*/ch*/*.md'))
extra=sorted([f for f in work.glob('*.md') if f.name not in intro])
start=[work/name for name in list(intro)[:1] if (work/name).exists()]+extra
end=[work/name for name in list(intro)[1:] if (work/name).exists()]
files=start+sections+end
assert len(files)==len(set(files))
esc=html.escape
srcs={};ids={};meta={};titles={};vkeys=collections.defaultdict(list)
titles_full={};math=[];where=[];bodies={};headings={};idx={};imgs=set();warnings=[]
for f in files:
    src=f.read_text()
    title=re.search(r'^#\s+([^\n]+)',src,re.M)[1]
    pretty=re.sub(r'[\x60*$]','',title)
    if f in sections:
        v=int(f.parent.parent.name[3:4]); c=int(f.parent.name[2:4]); n=int(f.name[:2])
        num=f'{c}.{n}'; key='s'+num
        titles[key]=re.sub(r'^[\d.]+\s+','',pretty)
        meta[key]=(v,c,num); vkeys[v].append(key)
    else:
        key,label=intro.get(f.name,('front'+str(len(ids)),pretty))
        titles[key]=label
        meta[key]=(0,0,'')
    ids[f]=key; titles_full[key]=pretty
    srcs[key]=src
assert len(set(ids.values()))==len(ids)
mark=r'MATHBLOCK(\d+)Z'
def hide(m):
    s=m[0]
    if not s.startswith('$'):return s
    flag=s.startswith('$$');w=2 if flag else 1
    tex=s[w:-w].strip()
    math.append([tex,flag])
    where.append((f.name,src[:m.start()].count('\n')+1))
    return 'MATHBLOCK'+str(len(math)-1)+'Z'
def slug(s):
    return re.sub(r'[^\w\s-]','',s.strip().lower()).replace(' ','-')
def unmath(s):
    return re.sub(mark,lambda m:math[int(m[1])][0],s)
def head(m):
    h,inner=m[1],m[2]
    raw=unmath(html.unescape(re.sub(r'<[^>]+>','',inner))).strip()
    label=re.sub(r'\s+',' ',raw)
    i=len(headings[key])+1
    uid=key+'-h'+str(i)
    headings[key].append((h,label,uid))
    for t in (uid,raw,label,slug(label),slug(raw),slug(raw).replace('-','')):
        idx.setdefault((key,t),uid)
    if h=='1' and meta[key][0]:
        inner=re.sub(r'^[0-9]+\.[0-9]+\s*','',inner)
    anchor='<a class="self" href="#'+uid+'" aria-label="定位此段">#</a>' if h=='2' else ''
    return '<h'+h+' id="'+uid+'" data-head="'+esc(label)+'">'+inner+anchor+'</h'+h+'>'
for f,key in ids.items():
    src=srcs[key]
    marked=re.sub(r'\x60\x60\x60[\s\S]*?\x60\x60\x60|~~~[\s\S]*?~~~|\x60[^\x60\n]*?\x60|\$\$[\s\S]*?\$\$|\$[^\n$]+?\$',hide,src)
    for l in marked.splitlines():
        if '$' in l and '\x60' not in l: warnings.append((key,'dollar '+l[:65]))
    # Printed Markdown has its own top and bottom one-line navigation.
    marked=re.sub(r'^> *导航[：:].*$', '',marked,flags=re.M)
    headings[key]=[]
    content=parser.render(marked)
    def chart(m):
        source=html.unescape(m[1])
        label='三帧位姿与观测因子' if key=='s5.1' else '一帧观测与地图更新'
        with tempfile.TemporaryDirectory() as folder:
            svg=Path(folder)/'diagram.svg'
            draw_mermaid(source,svg)
            encoded=uri(svg,'image/svg+xml')
        return '<figure><img alt="'+label+'" data-svg="'+encoded+'"></figure>'
    content=re.sub(r'<pre><code class="language-mermaid">([\s\S]*?)</code></pre>',chart,content)
    # CommonMark leaves **术语（English）** in plain text when followed by CJK.
    content=re.sub(r'<code\b[^>]*>[\s\S]*?</code>|\*\*([^*\n]+?)\*\*',lambda m:'<strong>'+m[1]+'</strong>' if m[1] else m[0],content)
    bodies[key]=re.sub(r'<h([1-5])>(.*?)</h\1>',head,content)
    for at in re.findall(r'\bid="([^"]+)"',bodies[key]):idx[key,at]=at
tags=collections.Counter(a for tex,block in math if block for a in re.findall(r'\\tag\{([^{}]+)\}',tex))
eqs={a for a in tags if tags[a]==1}
if len(tags)>len(eqs): warnings.append(('duplicate tags',sorted(set(tags)-eqs)))
# Validate all inline and display expressions before exporting.
js=r"""
const fs=require('fs'),all=JSON.parse(fs.readFileSync(0,'utf8'));
var src=fs.readFileSync(process.argv[1]+'/katex.js','utf8')
const F=require('vm').runInNewContext(src+';this.katex;',{});
let errors=[];
for(let i=0;i<all.length;i++){
    let [tex,displayMode]=all[i]
    try {F.renderToString(tex,{displayMode,strict:'ignore',throwOnError:true,trust:false})}
    catch(e){errors.push([i,e.message])}
}
process.stdout.write(JSON.stringify([src,errors]));
"""
katexjs,errs=json.loads(subprocess.check_output(['node','-e',js,str(k)],input=json.dumps(math).encode()))
for i,e in errs[:15]:print('Invalid math',*where[i],math[i],e)
if errs:raise RuntimeError(f'{len(errs)} invalid formulas')
def mathfill(m):
    i=int(m[1]);tex,block=math[i]
    tag=re.search(r'\\tag\{([^{}]+)\}',tex)
    anchor=' id="eq'+esc(tag[1])+'"' if tag and tag[1] in eqs else ''
    css='equation' if block else 'inline'
    return '<span class="'+css+'"'+anchor+' data-math="1">'+esc(tex)+'</span>'
def rel(m):
    prop,target=m[1],html.unescape(m[2])
    if target.startswith(('https://','http://','mailto:')):
        if prop=='src':raise RuntimeError('External image: '+target)
        return 'href="'+esc(target)+'" target="_blank" rel="noopener noreferrer"'
    raw,_,anchor=unquote(target).partition('#')
    p=(f.parent/raw).resolve() if raw else f
    if not p.is_relative_to(work): raise RuntimeError('Out of scope: '+str(p))
    if p.is_dir() and (p/'README.md').is_file():p=p/'README.md'
    if prop=='src':
        if not p.exists():warnings.append((key,'missing figure '+target));return 'alt="missing"'
        imgs.add(p)
        return 'src="'+uri(p)+'" loading="eager"'
    if p not in ids and p.is_file():
        return 'href="'+uri(p,'text/plain' if p.suffix=='.py' else None)+'" download="'+esc(p.name)+'"'
    nxt=ids.get(p,'home')
    if p not in ids:warnings.append((key,'missing link '+target))
    if anchor:
        if (nxt,anchor) in idx:nxt=idx[nxt,anchor]
        elif (nxt,slug(anchor)) in idx:nxt=idx[nxt,slug(anchor)]
        elif anchor.startswith('eq') and anchor[2:] in eqs:nxt=anchor
        else:warnings.append((key,'unknown anchor '+target))
    return 'href="#'+esc(nxt)+'"'
def eqlink(m):
    return '<a href="#eq'+m[1]+'">'+m[0]+'</a>' if m[1] in eqs else m[0]
def render(b):
    b=re.sub(r'(href|src)="([^"]+)"',rel,b)
    b=b.replace('<table>','<div tabindex="0" class="tscroll"><table>').replace('</table>','</table></div>')
    b=re.sub(r'<p>(<img [^>]+>)</p>',r'<figure>\1</figure>',b)
    toks=re.split(r'(<a\b[^>]*>.*?</a>|<code\b[^>]*>.*?</code>|<[^>]*>)',b,flags=re.S)
    for i in range(0,len(toks),2):
        toks[i]=re.sub(r'(?<=式)\s*[（(]([0-9AB]+\.\d+)[)）]',eqlink,toks[i])
    return re.sub(mark,mathfill,''.join(toks))
keys=list(ids.values())
def linkkey(key):
    v,c,num=meta[key]
    tag='<b>'+num+'</b>' if v else ''
    src=' '.join((num,titles[key],titles_full[key],topic.get(c,''),*(label for h,label,_ in headings[key] if h=='2')))
    return '<a href="#'+key+'" data-search="'+esc(src.lower())+'" title="'+esc(titles_full[key])+'">'+tag+'<span>'+esc(titles[key])+'</span></a>'
def route(v,c,num):
    return f'卷{cn[v]}　/　第 {c} 章　{topic[c]}' if v else 'LiDAR 与多模态 SLAM'
def pagebtn(key,text):
    num=meta[key][2]
    return '<a href="#'+key+'"><small>'+esc(text)+' '+num+'</small><span>'+esc(titles[key])+'</span></a>'
def pagers(key):
    i=keys.index(key)
    prev=keys[i-1] if i else None
    nxt=keys[i+1] if i+1<len(keys) else 'home'
    return '<div class="pager">'+(pagebtn(prev,'← 上一节') if prev else '<span></span>')+pagebtn(nxt,'下一节 →' if nxt!='home' else '返回导览 ↑')+'</div>'
articles=[]
for f,key in ids.items():
    v,c,num=meta[key]
    label=route(v,c,num)
    eyebrow=('第 '+num+' 节' if v else ('附录' if f in end else titles[key]))
    if key=='home':eyebrow='阅读导览'
    b=render(bodies[key]).replace('data-svg=','src=')
    if key=='home':b+=experiments()
    articles.append('<article id="'+key+'" data-vol="'+str(v)+'" data-title="'+esc(titles_full[key])+'" data-topic="'+esc(label)+'" tabindex="-1"><div class="eyebrow">'+esc(eyebrow)+'</div>'+b+pagers(key)+'</article>')
side=['<nav id="toc" aria-label="全书目录"><div class="links front">'+''.join(linkkey(ids[f]) for f in start)+'</div>']
for v,items in vkeys.items():
    body='';prev=None
    for key in items:
        _,c,num=meta[key]
        if c!=prev:
            body+='<h4>第 '+str(c)+' 章　'+esc(topic[c])+'</h4>'
            prev=c
        body+=linkkey(key)
    side.append('<section id="v'+str(v)+'"><button type="button" class="fold" aria-expanded="false" aria-controls="vbody'+str(v)+'"><b>卷'+cn[v]+'</b>'+esc(vols[v])+'</button><div class="links" id="vbody'+str(v)+'">'+body+'</div></section>')
side.append('<div class="links back">'+''.join(linkkey(ids[f]) for f in end)+'</div><p id="empty" hidden>没有匹配的标题</p></nav>')
sidebar='''<aside id="sidebar"><div class="brandbox">
<a class="brand" href="#home"><svg width="33" height="33" viewBox="0 0 32 32" fill="none" aria-hidden="true">
<circle cx="16" cy="16" r="14" stroke="#9bbcb2"/><circle cx="16" cy="16" r="8.5" stroke="#70a99a"/>
<path d="M16 16L16 2A14 14 0 0 1 29 11Z" fill="#d7e7db"/><path d="M16 16L29 11" stroke="#066457" stroke-width="1.5"/>
<g fill="#0a655a"><circle cx="16" cy="16" r="2.4"/><circle cx="23" cy="10" r="2"/><circle cx="9" cy="21" r="1.8"/></g>
</svg>LiDAR 与多模态 SLAM</a><button id="close" class="mobile" aria-label="收起目录">×</button></div>
<div class="searchbox"><input type="search" id="find" aria-label="按节号或标题搜索" placeholder="搜索节号或标题" autocomplete="off"></div>
'''+''.join(side)+'''</aside>'''
toolbar='''<header id="toolbar"><div class="row">
<button id="menu" class="mobile" aria-expanded="false" aria-controls="sidebar">目录</button>
<div id="breadcrumb"></div><div class="tools"><button type="button" id="decr" aria-label="缩小字号">A−</button><button type="button" id="incr" aria-label="放大字号">A+</button>
<button type="button" id="jump" aria-controls="outline" aria-expanded="false">本节提纲</button></div>
<div id="outline" hidden></div></div><div id="progress"></div></header>'''
overlay='''<button id="scrim" type="button" tabindex="-1" aria-label="收起目录"></button>
<div id="preview" role="dialog" aria-modal="true" aria-label="放大插图" hidden><button id="dismiss" aria-label="关闭大图">×</button><div id="pan"><img id="photo" alt=""></div></div>'''
css=r"""
:root{--side:284px;--head:65px;--accent:#026557;--ink:#183439;--muted:#546966;--line:#dae3df;--bg:#fcfdfb}
*{box-sizing:border-box}html{scroll-padding-top:calc(var(--head) + 16px);font-family:-apple-system,BlinkMacSystemFont,"Segoe UI","PingFang SC","Microsoft YaHei","Noto Sans CJK SC","WenQuanYi Zen Hei",sans-serif;color:var(--ink);background:var(--bg)}
body{margin:0;font-size:17px;line-height:1.96}
[hidden],.mobile,#scrim,#toolbar,#preview[hidden]{display:none!important}
button,input,select{font:inherit;color:inherit}
button{background:none;border:0;cursor:pointer;padding:0}
button:hover,a:hover{color:#a54c2b}
a{color:var(--accent);text-decoration:underline;text-decoration-color:#9abfb5;text-underline-offset:4px;text-decoration-thickness:1px;overflow-wrap:anywhere}
button:focus-visible,a:focus-visible,input:focus,.tscroll:focus-visible,img:focus-visible{outline:2px solid #a54c2b;outline-offset:1px}
#sidebar{background:#f1f5f2;position:fixed;top:0;bottom:0;left:0;width:var(--side);border-right:1px solid var(--line);display:flex;flex-direction:column;z-index:30;font-size:14px;line-height:1.58}
.brandbox{display:flex;align-items:center;padding:24px 20px 13px;justify-content:space-between}
.brand{font-weight:700;color:#0e403d;display:flex;align-items:center;white-space:nowrap;font-size:17px;letter-spacing:-.02em;text-decoration:none}
.brand svg{margin-right:10px;flex-shrink:0}
#close,#dismiss{font-size:25px;line-height:32px;width:32px;text-align:center}
.searchbox{margin:8px 20px 12px}
#find{width:100%;border-radius:5px;color:var(--ink);padding:8px 11px;font:inherit;background:#fff;border:1px solid #cedad6;line-height:1.5}
#toc{overflow-y:auto;min-height:0;flex:1;scrollbar-width:thin;padding:0 12px 20px;overscroll-behavior:contain}
#toc a,.fold{display:flex;width:100%;text-decoration:none;align-items:baseline;line-height:1.6;color:#405853;padding:7px 9px;text-align:left;border-radius:4px}
#toc b{color:var(--accent);font-weight:500;min-width:3.15em;font-size:.92em;font-variant-numeric:tabular-nums}
#toc a:hover,.fold:hover{background:#e7eeeb;color:#1e443c}
#toc a[aria-current=page]{color:#005746;background:#dcebe4;font-weight:650}
#toc a span{display:block;min-width:0}
#toc section,.back{border-top:1px solid #d8e1dc;margin-top:5px;padding-top:5px}
.fold{font-weight:650;position:relative;padding-top:10px;padding-bottom:10px}
.fold:after{content:'+';position:absolute;right:10px;color:#638278;font-weight:400;font-size:17px;line-height:1.35}
.fold[aria-expanded=true]:after{content:'−'}
#toc h4{margin:14px 10px 5px;font-size:.88em;color:#65827b;font-weight:600}
#toc section .links{padding-bottom:8px}
#empty{padding:1em;text-align:center;color:#71807d}
body.js #toolbar{display:block!important;position:fixed;z-index:20;left:var(--side);top:0;right:0;height:var(--head);background:#fcfdfb;border-bottom:1px solid var(--line);font-size:14px;color:var(--muted);line-height:1.5}
#toolbar .row{display:flex;align-items:center;max-width:868px;padding:0 24px;justify-content:space-between;margin:0 auto;height:100%;position:relative}
#breadcrumb{white-space:nowrap;overflow:hidden;text-overflow:ellipsis;min-width:0}
.tools{display:flex;align-items:center;flex-shrink:0;margin-left:8px}
.tools button{padding:8px 9px;line-height:1.5;font-variant-numeric:tabular-nums;border-radius:4px}
.tools button:hover{background:#eff4f1}
.tools #jump{margin-left:14px;background:#e6f0ea;color:#0f5142;padding:7px 13px}
#jump:after{content:' ▾'}
#outline{position:absolute;top:calc(100% - 4px);right:20px;max-height:68vh;overflow-y:auto;max-width:435px;width:95%;width:min(92%,435px);padding:10px 12px;background:#fff;border:1px solid var(--line);border-radius:6px;box-shadow:0 8px 25px #11312b17}
#outline a{display:block;padding:8px 11px;line-height:1.65;color:var(--ink);text-decoration:none;border-radius:4px}
#outline a:hover{background:#eef4f0;color:var(--accent)}#outline .minor{padding-left:27px;font-size:.92em;color:var(--muted)}
#progress{height:2px;background:var(--accent);width:0}
main{margin-left:var(--side);padding:0 30px}
body.js main{padding-top:var(--head)}
article,footer{max-width:820px;margin:0 auto;min-width:0}
article{padding:3rem 0 1rem;outline:none;overflow-wrap:break-word;word-break:normal}
article+article{border-top:1px solid var(--line)}body.js article+article{border-top:0}
footer{padding:1em 0 5em;font-size:13px;color:#73837e}
footer pre{white-space:pre-wrap}
.eyebrow{font-size:.82em;line-height:1.45;font-weight:600;color:var(--accent);letter-spacing:.08em;margin-bottom:.85rem}
h1,h2,h3,h4{color:#102f35;letter-spacing:-.015em;font-weight:700;line-height:1.55;text-wrap:pretty}
h1{font-size:1.97em;line-height:1.45;margin:0 0 1.45rem;letter-spacing:-.03em}
h2{font-size:1.38em;margin:2.3rem 0 1rem;line-height:1.55}
h3{font-size:1.15em;margin:1.8rem 0 .8rem}
h4{font-size:1.04em;margin:1.4rem 0 .65rem}
a.self{display:inline-block;margin-left:.48em;color:#8ea8a1;opacity:.42;text-decoration:none;font-size:.73em}
h2:hover a.self{opacity:1;color:var(--accent)}
strong{color:#102d30;font-weight:675}
hr{border:none;height:1px;background:var(--line);margin-top:2.3rem}
p{margin:1.05em 0;overflow-wrap:anywhere}
.bundle{background:#edf4f0;padding:.82em 1.15em;font-size:.92em}.bundle a{font-weight:650}
ul,ol{padding-left:1.65em;margin:1.05em 0}
li{padding-left:.14em}li+li{margin-top:.55em}li::marker{color:var(--accent)}
li ul,li ol{margin:.55em 0}
blockquote{margin:1.55em 0;padding:.9em 1.2em;background:#edf4f0;border-left:3px solid var(--accent);font-size:.97em;color:#244940}
blockquote p{margin:0}blockquote p+p{margin-top:.7em}
pre,code{font-family:ui-monospace,"SFMono-Regular",Consolas,"Liberation Mono",monospace;font-size:.91em}
code{background:#eff4f1;color:#155a50;overflow-wrap:anywhere;padding:.1em .3em;border-radius:3px}
pre{padding:1.06em;line-height:1.76;background:#edf3ef;border:1px solid #e1eae5;overflow:auto;border-radius:5px;tab-size:4}
pre code{background:transparent;color:var(--ink);font-size:1em;padding:0}
figure{margin:1.8em 0}figure img[src^="data:image/svg"]{max-height:540px;width:auto}article img{display:block;max-width:100%;height:auto;margin:1.7rem auto .7rem;cursor:zoom-in}
caption,figcaption{font-size:.9em;color:var(--muted)}
details{margin:1.2em 0}summary{cursor:pointer;font-weight:600;color:var(--accent)}
.tscroll,.equation{display:block;max-width:100%;overflow-x:auto;overscroll-behavior-inline:contain;scrollbar-width:thin;scrollbar-color:#9bb2aa transparent}
.tscroll{margin:1.55rem auto;line-height:1.69}
table{width:100%;border-collapse:collapse;font-size:.92em;color:#213d3a}
td,th{border-bottom:1px solid var(--line);padding:.68em .85em;text-align:left;vertical-align:top;min-width:5.75em}
th{background:#e5efe9;font-weight:650;color:#245349}
td:not(:first-child){min-width:7.8em}
tr:nth-child(even) td{background:#f5f8f6}
td p,th p{margin:0}
.inline,.equation{position:relative;overflow-wrap:normal;word-break:normal;overscroll-behavior:contain}
.inline{display:inline-block;max-width:100%;vertical-align:middle;line-height:1.25;overflow-x:auto;overflow-y:hidden;scrollbar-width:thin;padding:.16em 0}
.inline.short{display:inline;vertical-align:baseline;overflow:visible;white-space:nowrap;padding:0}
.equation{margin:.48em 0}
.katex{font-size:1.055em;position:relative}
.katex .katex-mathml{left:0;top:0;max-width:1px;max-height:1px}
.equation>.katex-display{margin:0;min-width:max-content;padding:.86em .4em}
.equation>.katex-display>.katex{font-size:1.15em}
.equation .katex-display>.katex>.katex-html>.tag{position:relative;display:inline-block;margin-left:1.1em;font-size:.9em;color:#4d6760;vertical-align:middle}
.equation:target{background:#edf5ee}
.pager{display:flex;flex-wrap:nowrap;justify-content:space-between;margin-top:2.7em;border-top:1px solid var(--line);padding:1.4em 0 .6em;line-height:1.6;align-items:flex-start}
.pager a{text-decoration:none;max-width:46%;display:block}.pager a:last-child{text-align:right}
.pager small{color:var(--muted);font-size:.84em;display:block;margin-bottom:.4rem}
.pager span{display:block;font-size:.94em}
#preview{position:fixed;top:0;left:0;right:0;bottom:0;z-index:60;background:#0b1b1af5;background:rgba(11,27,26,.95);padding:60px 14px 14px;display:block}
#pan{height:100%;width:100%;overflow:auto;text-align:center;position:relative}
#photo{background:#fff;cursor:zoom-in;position:relative;max-width:100%;max-height:100%;vertical-align:middle}
#pan:before{content:"";display:inline-block;vertical-align:middle;height:100%}
#pan.wide #photo{cursor:zoom-out;max-width:none;max-height:none;display:block;margin:auto}
#pan.wide:before{display:none}
#dismiss{font-size:32px;color:#fff;position:absolute;right:15px;top:12px}
@media (max-width:900px){
 :root{--side:0px;--head:56px}
 body{font-size:16px}
 #sidebar{position:relative;width:100%;padding:12px}
 body.js #sidebar{display:none;position:fixed;top:0;left:0;bottom:0;width:310px;max-width:90%;padding:0}
 body.menu #sidebar{display:flex}
 body.menu #scrim{display:block!important;background:rgba(12,33,32,.34);position:fixed;top:0;left:0;width:100%;height:100%;z-index:29}
 .mobile{display:block!important}
 #toolbar .row{padding:0 16px}#menu{padding:8px 0;white-space:nowrap;flex-shrink:0;color:var(--accent);font-weight:650}
 #breadcrumb{margin-left:18px;font-size:.94em}
 #outline{right:4%}
 .tools #jump{margin-left:4px;padding:7px 9px}.tools button{padding:8px}
 main{padding:0 20px;max-width:100%}
 article{padding-top:2rem}
 h1{font-size:1.62em}h2{font-size:1.26em}h3{font-size:1.1em}
 .inline>.katex{font-size:1.02em}
 table{font-size:.9em}td,th{padding:.58em .76em}
}
@media(max-width:510px){
 #breadcrumb{font-size:.88em;margin-left:14px}
 .tools button{padding:7px 6px}
 main{padding:0 17px}
 .equation>.katex-display>.katex{font-size:1.07em}
 .eyebrow{font-size:.85em}
 h1{font-size:1.53em}
 .pager span{font-size:.89em}
 #find{font-size:16px}
}
@media(max-width:355px){#breadcrumb{display:none}main{padding:0 14px}}
@media print{#sidebar,#toolbar,#preview,.pager,footer,a.self{display:none!important}body.js main{padding:0}article{padding:0}body{font-size:10pt;background:white}.equation,figure,blockquote,tr,h2,h3{break-inside:avoid}}
"""
logic=r"""
(function(){
 var doc=document,body=doc.body,by=function(id){return doc.getElementById(id)},q=function(s){return doc.querySelector(s)};
 var pages=doc.querySelectorAll('article'),links=doc.querySelectorAll('#toc a'),folds=doc.querySelectorAll('.fold'),toc=by('toc'),search=by('find'),menu=by('menu'),jump=by('jump'),outline=by('outline'),bar=by('toolbar'),preview=by('preview'),photo=by('photo'),pan=by('pan');
 var current='',targetID='',pending=false,changing=false,photoFrom=null,readerFont=0,cache={},homeTitle=doc.title;
 var narrow=function(){return window.innerWidth<=900};
 function each(nodes,fn){for(var i=0;i<nodes.length;i++)fn(nodes[i],i)}
 function ancestor(el,tag){while(el&&el.nodeName!==tag)el=el.parentNode;return el}
 function focus(el){if(el&&el.focus){var y=window.pageYOffset;el.focus({preventScroll:true});if(y!==window.pageYOffset)window.scrollTo(0,y)}}
 function hash(){try{return decodeURIComponent(location.hash.slice(1))||'s2.5'}catch(e){return 'home'}}
 function fold(btn,on){btn.setAttribute('aria-expanded',on?'true':'false');by(btn.getAttribute('aria-controls')).hidden=!on}
 function goList(){
    var a=q('#toc a[aria-current=page]');if(!a||!a.offsetHeight)return;
    var y=a.getBoundingClientRect(),box=toc.getBoundingClientRect();
    if(y.top<box.top||y.bottom>box.bottom)toc.scrollTop+=y.top-box.top-70;
 }
 function lock(){body.style.overflow=(!preview.hidden||body.classList.contains('menu'))?'hidden':''}
 function draw(on){
    if(on&&!narrow())return;
    body.classList[on?'add':'remove']('menu');menu.setAttribute('aria-expanded',on?'true':'false');lock();
    if(on){details(false);goList();focus(by('close'))}
 }
 function details(on){outline.hidden=!on;jump.setAttribute('aria-expanded',on?'true':'false')}
 function showImg(img){
    photoFrom=img;photo.src=img.src;photo.alt=img.alt;
    pan.className='';preview.hidden=false;lock();focus(by('dismiss'))
 }
 function closeImg(){preview.hidden=true;lock();if(photoFrom)focus(photoFrom);photoFrom=null}
 function filter(){
   var s=search.value.trim().toLowerCase(),terms=s.split(/\s+/),count=0;
   each(links,function(a){
      var match=true;each(terms,function(term){if(a.getAttribute('data-search').indexOf(term)<0)match=false});
      a.hidden=!match;if(match)count++;
   });
   each(folds,function(btn){
      btn.parentNode.hidden=!btn.parentNode.querySelector('a:not([hidden])');
      fold(btn,!!s||btn.parentNode.getAttribute('id')==='v'+by(current).getAttribute('data-vol'));
   });
   each(toc.querySelectorAll('h4'),function(h){h.hidden=!!s});
   by('empty').hidden=count>0;
   if(s)toc.scrollTop=0;else goList();
 }
 function math(page){
   if(page.getAttribute('data-done'))return;
   each(page.querySelectorAll('[data-math]'),function(el){
     var tex=el.textContent,block=el.classList.contains('equation'),id=(block?'B':'I')+tex;
     if(!block&&tex.length<=13)el.classList.add('short');
     if(!Object.prototype.hasOwnProperty.call(cache,id))cache[id]=katex.renderToString(tex,{displayMode:block,strict:'ignore',trust:false,throwOnError:false,output:'htmlAndMathml'});
     el.innerHTML=cache[id];
   });
   page.setAttribute('data-done','yes');
 }
 function refreshOutline(page){
   var hs=page.querySelectorAll('h2,h3');
   outline.innerHTML='<a href="#'+current+'">本节开头</a>';
   each(hs,function(h){
     var a=doc.createElement('a');a.href='#'+h.id;a.className=(h.nodeName==='H3'?'minor':'');
     a.textContent=h.getAttribute('data-head')||h.textContent.replace(/#$/,'');
     outline.appendChild(a);
   });
   jump.hidden=!hs.length;
 }
 function sync(){
   if(!current)return;
   var p=by(current),total=Math.max(1,p.offsetHeight+bar.offsetHeight-window.innerHeight);
   by('progress').style.width=Math.max(0,Math.min(100,window.pageYOffset*100/total))+'%';
   var trail=p.getAttribute('data-topic');
   by('breadcrumb').textContent=narrow()&&current.charAt(0)==='s'&&current.indexOf('.')>=0?'第 '+current.slice(1)+' 节':trail;
 }
 function url(id,replace,y){
   try {history[replace?'replaceState':'pushState']({y:y},'','#'+encodeURIComponent(id))}
   catch(e){if(hash()!==id)location.hash=id}
 }
 function move(id,y,from){
   var tgt=by(id),p=ancestor(tgt,'ARTICLE')||by('home');if(!tgt)tgt=p;
   changing=true;draw(false);details(false);if(!preview.hidden)closeImg();
   if(current!==p.id){
     each(pages,function(a){a.hidden=a!==p});current=p.id;
     refreshOutline(p);math(p);
     each(links,function(a){if(a.getAttribute('href')==='#'+current)a.setAttribute('aria-current','page');else a.removeAttribute('aria-current')});
     search.value='';filter();goList();
     doc.title=current==='home'?homeTitle:p.getAttribute('data-title')+' · LiDAR SLAM';
   }
   targetID=id;
   if(from)focus(p);
   var pos=typeof y==='number'?y:(tgt===p?0:tgt.getBoundingClientRect().top+window.pageYOffset-bar.offsetHeight-15);
   window.scrollTo(0,Math.max(pos,0));changing=false;sync();
 }
 function visit(id,from){
    var now=hash();
    if(!by(id))return;
    url(now,true,window.pageYOffset);url(id,now===id,null);move(id,null,from)
 }
 function font(dir){
    var p=by(current),fraction=window.pageYOffset/Math.max(1,p.offsetHeight);
    readerFont=Math.max(14,Math.min(23,(readerFont||parseFloat(getComputedStyle(body).fontSize))+dir));
    body.style.fontSize=readerFont+'px';window.scrollTo(0,fraction*p.offsetHeight);sync()
 }
 body.classList.add('js');
 each(folds,function(btn){
    btn.onclick=function(){fold(btn,btn.getAttribute('aria-expanded')!=='true')}
 });
 each(doc.querySelectorAll('article img'),function(im){im.tabIndex=0;im.setAttribute('role','button');im.setAttribute('title','放大查看')});
 doc.addEventListener('click',function(e){
    if(!outline.contains(e.target)&&!jump.contains(e.target))details(false);
    if(e.target.tagName==='IMG'&&e.target!==photo){e.preventDefault();showImg(e.target);return}
    var a=ancestor(e.target,'A');
    if(!a||e.ctrlKey||e.shiftKey||e.altKey||e.metaKey||e.defaultPrevented)return;
    var href=a.getAttribute('href')||'';
    if(href.charAt(0)==='#'&&by(href.slice(1))){e.preventDefault();visit(href.slice(1),a)}
 });
 search.oninput=search.onsearch=filter;
 search.onkeydown=function(e){
    if(e.keyCode===13){
      var first=q('#toc a:not([hidden])');if(first){e.preventDefault();first.click()}
    }
 };
 menu.onclick=function(){draw(true)};
 by('close').onclick=by('scrim').onclick=function(){draw(false);focus(menu)};
 jump.onclick=function(){details(outline.hidden);if(!outline.hidden)outline.scrollTop=0};
 by('decr').onclick=function(){font(-1)};by('incr').onclick=function(){font(1)};
 preview.onclick=function(e){if(e.target===photo){pan.classList.toggle('wide');return}closeImg()};
 doc.addEventListener('keydown',function(e){
    var k=e.keyCode;
    if(k===27){
       if(!preview.hidden)closeImg();
       else if(!outline.hidden){details(false);focus(jump)}
       else if(search.value&&e.target===search){search.value='';filter()}
       else if(body.classList.contains('menu')){draw(false);focus(menu)}
       return;
    }
    if(!preview.hidden){if(k===9)e.preventDefault();return}
    if(body.classList.contains('menu')&&k===9){
       var tabbable=by('sidebar').querySelectorAll('input,button,a'),first=q('.brand'),last;
       each(tabbable,function(el){if(el.offsetHeight)last=el});
       if((e.target===last&&!e.shiftKey)||(e.target===first&&e.shiftKey)){e.preventDefault();focus(e.shiftKey?last:first)}
    }
    if(e.ctrlKey||e.metaKey||e.altKey||e.target===search)return;
    if((k===13||k===32)&&e.target.tagName==='IMG'){e.preventDefault();showImg(e.target)}
    if(k===191){e.preventDefault();draw(true);focus(search)}
 });
 if("scrollRestoration" in history)history.scrollRestoration="manual";
 window.addEventListener('scroll',function(){
   if(pending||changing)return;
   pending=true;(window.requestAnimationFrame||window.setTimeout)(function(){pending=false;sync()})
 });
 window.addEventListener('resize',function(){if(!narrow())draw(false);sync()});
 window.addEventListener('popstate',function(e){move(hash(),e.state&&typeof e.state.y==='number'?e.state.y:null,null)});
 window.addEventListener('hashchange',function(){if(hash()!==targetID)move(hash(),null,null)});
 move(hash(),history.state&&history.state.y,null);
 window.addEventListener('load',function(){if(location.hash)move(hash(),history.state&&history.state.y,null)});
})();
"""
# Avoid Raw Text element parser escapes in embedded runtime.
assert '</script' not in katexjs.lower()
page='''<!DOCTYPE html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>LiDAR 与多模态 SLAM</title><style>'''+mathcss+css+'''</style></head><body>'''+sidebar+toolbar+overlay+'<main>'+''.join(articles)+'''<footer><details><summary>数学排版 · KaTeX 授权说明</summary><pre>'''+esc((k/'LICENSE').read_text())+'''</pre></details></footer></main><script>'''+katexjs+'''</script><script>'''+logic+'''</script></body></html>'''
visible=page.split('<body>',1)[1].split('<script>',1)[0]
labels=re.findall(r' id="([^"]+)"',visible)
assert len(set(labels))==len(labels),collections.Counter(labels).most_common(3)
refs=re.findall('href="#([^"]+)"',visible)
assert all(t in set(labels) for t in refs),[t for t in refs if t not in labels]
assert 'MATHBLOCK' not in page
if warnings:print('Warnings',warnings[:25])
license_text=(k/'LICENSE').read_text().replace('--','- -')
page=page.replace('</head>','<!-- KaTeX\n'+license_text+'\n-->\n</head>',1)
out.write_text(page)
print(out,out.stat().st_size,'bytes;',len(ids),'chapters;',len(math),'formulas;',len(tags),'numbered;',len(refs),'internal links;',nfont,'fonts;',len(imgs),'images;',len(visible.split(' download="'))-1,'downloads.')
