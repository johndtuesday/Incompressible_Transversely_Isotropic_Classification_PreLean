"""Check actual edge placement and reading order after the last pdfLaTeX pass."""
from pathlib import Path
from collections import Counter
import re

job=Path(__file__).resolve().parents[1]/'Transverse_Isotropy'
def read(suffix):
    return job.with_suffix(suffix).read_text(errors='replace')

need,seen,boxes={},{},{}
for line in read('.readpos').splitlines():
    key,page,y=line.split()
    assert key not in need
    need[key]=int(page),-int(y)
for line in read('.figpos').splitlines():
    key,what,page,y=line.split()
    assert key not in seen and what=='start'
    seen[key]=int(page),-int(y)
for line in read('.boxes').splitlines():
    key,h,d=line.split()
    assert key not in boxes
    boxes[key]=int(h)+int(d)
log=read('.log')
aux=read('.aux')
labels=re.findall(r'\\newlabel\{((?:fig|tab):[^}]+)\}\{\{(\d+)\}\{(\d+)\}',aux)
assert len(labels)==len(seen)
assert need.keys()==seen.keys()==boxes.keys()=={k for k,_,_ in labels}
body='\n'.join(p.read_text() for p in (job.parent/'sections').glob('*.tex'))
body=re.sub(r'\\begin\{(?:table|figure)\}.*?\\end\{(?:table|figure)\}','',body,flags=re.S)
for key in seen:
    if key.startswith("fig:"):
        assert ('\\ref{'+key+'}') in body or ('\\fg{'+key[4:]+'}') in body,key
other='\n'.join(p.read_text() for p in (job.parent/'appendices').glob('*.tex'))
other=re.sub(r'\\begin\{(?:table|figure)\}.*?\\end\{(?:table|figure)\}','',other,flags=re.S)
for key in seen:
    if key.startswith("tab:"):
        assert ('\\ref{'+key+'}') in (body+'\n'+other),key
print("All figures are called out in the main text and all tables in the text or appendix, outside floats.")
zones={(int(p),k):z for z,k,p in re.findall(r'^PAPERFLOAT (\S+) (\S+) (\d+)',log,re.M)}
edges=Counter()
slots=set()
# Coordinates of boxes in PDF points, from the bottom of US Letter stock.
# The print area is 0.93 inch inside each edge. Allow 3 points for the
# printed rule, struts, and baseline rounding. Count the caption with the plate.
bp=72/(72.27*65536)
margin=.93*72
for key,number,page in labels:
    pg,ny=seen[key]
    assert int(page)==pg and need[key]<=seen[key],key
    assert pg-need[key][0]<=1,key
    edge=zones[pg,key]
    assert edge in ('top','bottom'),(key,edge)
    assert (pg,edge) not in slots,(pg,edge)
    slots.add((pg,edge))
    edges[edge]+=1
    ytop=-ny*bp
    ybottom=ytop-boxes[key]*bp
    dist=792-ytop if edge=='top' else ybottom
    assert abs(dist-margin)<3,(key,pg,edge,dist)
    assert ybottom>=margin-3 and ytop<=792-margin+3,(key,pg)
    if key=='fig:leads':
        assert 'Figure '+number+'<' in (job.parent/('offline/Helices.html')).read_text()
for group,kind in [('fig','lof'),('tab','lot')]:
    n=sum(k.startswith(group+':') for k in seen)
    assert n==aux.count(r'\@writefile{'+kind+r'}{\contentsline'),kind
for s in ['Overfull','Undefined control sequence','Missing character','LaTeX Warning:','multiply defined','Rerun to get','undefined references']:
    assert s not in log,s
for dirname in ('sections','appendices'):
    for p in (job.parent/dirname).glob('*.tex'):
        src=p.read_text()
        for s in re.findall(r'\\(?:part|section|subsection|subsubsection|lead|run)\{([^}]*)\}',src):
            assert '?' not in s,s
        for opt in re.findall(r'\\begin\{(?:figure|table)\}\[([^]]+)\]',src):
            assert set(opt)<=set('tb!'),(p,opt)
        # AtlasTable is an editable shared definition used inside two table floats.
        if p.name!='atlas_rows.tex':
            rest=re.sub(r'\\begin\{table\}.*?\\end\{table\}','',src,flags=re.S)
            assert not re.search(r'\\begin\{(?:longtable|tabularx?)\}',rest),p
print(sum(key.startswith('fig:') for key in seen),'figures and',sum(key.startswith('tab:') for key in seen),'tables. All follow their source marks on the same or next page.')
print(edges['top'],'at the top and',edges['bottom'],'at the bottom, checked against the printed box positions.')
print('No unresolved LaTeX references or overfull boxes.')
assert "Underfull" not in log, "Underfull box, review the page."
