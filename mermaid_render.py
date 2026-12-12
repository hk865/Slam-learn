"""Offline renderer for the small Mermaid flowchart subset in the SLAM book.

Usage: python3 mermaid_render.py input.mmd output.svg [--preview preview.png]
The Markdown originals stay in Mermaid. Graphviz (dot) lays out standalone SVGs
for the offline reader. Requires Graphviz and a Chinese font. No network access.
"""
import argparse
import html
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

SHAPES = (
    ('((', '))', 'circle'), ('([', '])', 'oval'), ('[[', ']]', 'component'),
    ('[(', ')]', 'cylinder'), ('[', ']', 'box'), ('(', ')', 'round'),
    ('{','}', 'diamond'),
)
EDGE = re.compile(r'(<-->|-->|---|-\.->|-\.-|==>|===)\s*(?:\|([^|]+)\|)?\s*')
NAMED = re.compile(r'--\s+(.+?)\s*-->\s*')
ID = re.compile(r'[A-Za-z_][A-Za-z0-9_]*')
FONT = 'Noto Sans CJK SC'


def label(s, indent=''):
    s = html.unescape(s.strip().strip('"'))
    return json.dumps(indent + re.sub(r'<br\s*/?>','\n',s),ensure_ascii=False)


def parse(source):
    source=re.sub(r'^\s*```(?:mermaid)?\s*$', '', source, flags=re.M)
    lines=[ln.strip().rstrip(';') for ln in source.splitlines() if ln.strip() and not ln.lstrip().startswith('%%')]
    if not lines or not (m:=re.fullmatch(r'(?:flowchart|graph)\s+(TD|TB|LR|RL|BT)',lines[0])):
        raise ValueError("Expected graph or flowchart with layout direction")
    rankdir = m[1].replace('TD','TB')
    nodes, edges = {}, []
    def read_node(s):
        m=ID.match(s)
        if not m:
            raise ValueError("Expected node ID, got "+s)
        name, rest=m[0],s[m.end():].lstrip()
        if name not in nodes:
            nodes[name]=(label(name),'box')
        for start,end,shape in SHAPES:
            if not rest.startswith(start):
                continue
            desc = rest[len(start):]
            offset = desc.find('"',1)+1 if desc.startswith('"') else 0
            pos = desc.find(end,offset)
            if pos<0: raise ValueError("Unclosed node "+s)
            nodes[name]=(label(desc[:pos]),shape)
            rest=desc[pos+len(end):].lstrip()
            break
        return name,rest
    for line in lines[1:]:
        u,rest=read_node(line)
        while rest:
            if em:=EDGE.match(rest):
                arrow,caption=em[1],em[2]
            elif em:=NAMED.match(rest):
                arrow,caption='-->',em[1]
            else:
                raise ValueError("Unrecognized edge in: "+line)
            v,rest=read_node(rest[em.end():])
            edges.append((u,v,arrow,caption))
            u=v
    return rankdir,nodes,edges


def to_dot(source):
    direction,nodes,edges=parse(source)
    yield 'digraph SLAM {'
    yield f'graph [rankdir={direction}, pad=0.18, bgcolor="white", nodesep=0.45, ranksep=0.44, splines=spline, outputorder=edgesfirst];'
    yield f'node [fontname="{FONT}", fontsize=16, penwidth=1.45, color="#14756d", fontcolor="#123d3b", style=filled, fillcolor="#e6f5f1", margin="0.20,0.105", height=0.52];'
    yield f'edge [fontname="{FONT}", fontsize=14, color="#476d78", fontcolor="#385c66", penwidth=1.45, arrowsize=0.72];'
    for node,(title,shape) in nodes.items():
        attr = {
            'circle': 'shape=circle, margin="0.06,0.06", width=0.63, fillcolor="#ffffff", color="#184963", fontcolor="#184963", fontsize=18',
            'diamond':'shape=diamond, fillcolor="#fff2df", color="#b96a37", fontcolor="#784221", margin="0.08,0.04"',
            'cylinder':'shape=cylinder, fillcolor="#e8f0f8", color="#446d85", fontcolor="#193951"',
            'round':'shape=box, style="rounded,filled"',
        }.get(shape,'shape='+shape)
        yield f'"{node}" [label={title}, {attr}];'
    for u,v,arrow,caption in edges:
        attrs=['dir='+('both' if arrow.startswith('<') else 'forward' if arrow.endswith('>') else 'none')]
        if caption:attrs.append('label='+label(caption, indent='   '))
        if '.' in arrow:attrs.append('style=dashed')
        if '=' in arrow:attrs.append('penwidth=2.5')
        yield f'"{u}" -> "{v}" [{", ".join(attrs)}];'
    yield '}'


def render(source, out_file, preview=None):
    dot='\n'.join(to_dot(source))
    def run(fmt):
        return subprocess.check_output(['dot','-T'+fmt],input=dot.encode('utf8'))
    svg=run('svg').decode('utf8')
    svg=svg[svg.index('<svg '):]
    svg=re.sub(r'<!--.*?-->\n?', '',svg,flags=re.S)
    svg=svg.replace(f'font-family="{FONT}"', f'font-family="{FONT}, Microsoft YaHei, Arial, sans-serif"')
    svg=re.sub(r'(width|height)="([0-9.]+)pt"',lambda m:f'{m[1]}="{round(float(m[2])*4/3)}"',svg)
    root=ET.fromstring(svg)
    assert not any('foreignObject' in n.tag or 'script' in n.tag for n in root.iter())
    Path(out_file).write_text(svg,encoding='utf8')
    if preview:
        Path(preview).write_bytes(run('png'))
    print(f'{out_file}   {root.attrib["width"]} × {root.attrib["height"]}')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--preview',type=Path)
    args=p.parse_args()
    render(args.input.read_text(encoding='utf8'), args.output, args.preview)
