"""Rebuild the source map and the public item/page crosswalk from the release."""
from pathlib import Path
from collections import Counter
import json, re, sys
import fitz

root = Path(__file__).resolve().parents[1]
paper = root/'paper'
doc = fitz.open(root/'release/Transverse_Isotropy.pdf')
reader = fitz.open(root/'research/One_Similarity.pdf')
index = json.loads((root/'research/source/items/index.json').read_text())
pages = {p.get_label():p.number+1 for p in doc}
assert len(pages)==len(doc)
write = '--write' in sys.argv
def output(path, parts):
    payload = '\n'.join(parts).rstrip()+'\n'
    if write:
        (root/path).write_text(payload, encoding='utf-8')
    elif (root/path).read_text(encoding='utf-8')!=payload:
        raise ValueError(f'Out of date: {path}')

def manuscript(label):
    return f'[{label}](../release/Transverse_Isotropy.pdf#page={pages[str(label)]})'

# The first two pages are navigation, followed by C1 through C4.
titles = {s.split()[0]:s.split(None,1)[1] for depth,s,p in reader.get_toc()
          if depth==2 and s.split()[0].isdigit()}
starts = {}
loc = {}
k=7
for item, rows in index.items():
    starts[item]=k
    for local,title in rows:
        loc[item,local]=k
        k+=1
assert k==len(reader)+1 and titles.keys()==starts.keys()
assert {link['page']+1 for link in reader[0].get_links()}=={2,3,*starts.values()}
for item, rows in index.items():
    f=fitz.open(root/f'research/source/items/{item}.pdf')
    assert len(f)==len(rows)
    assert all(p.get_text()==reader[starts[item]-1+p.number].get_text() for p in f)
    f.close()
def check_link(num):
    assert 1<=num<=4
    return f'[C{num}](One_Similarity.pdf#page={2+num})'
def address(item,start,end):
    nums=range(int(start.lstrip('R')),int((end or start).lstrip('R'))+1)
    keys=[('R' if start.startswith('R') else '')+str(n) for n in nums]
    targets=[loc[item,key] for key in keys]
    assert targets and targets==list(range(targets[0],targets[-1]+1))
    label=f"{item} · {start}"+(f"–{end}" if end else "")
    return f'[{label}](One_Similarity.pdf#page={targets[0]})'
info = [
'# One similarity', '',
'[Open the supporting calculations for Part VII](One_Similarity.pdf) · [Return to the manuscript](../release/Transverse_Isotropy.pdf) · [Review the proof](../docs/Review.md)', '',
'Reference [4] leads here. To follow a citation such as “143, pp. 9–14”, open the linked range below. In a downloaded PDF use bookmark **143** and the printed page number within that item. GitHub may open the first page even when a link specifies a later one.', '',
'The first two pages are an index and reading paths. The next four check the traces on the acoustic surface (C1), equal arc lengths (C2), matching the two readings (C3), and the obstruction to existence (C4). The rest are selected research pages in their original order. They keep local symbols, equation numbers, and the words “Research draft”. Later checks qualify earlier arguments.', '',
'## From the manuscript to a calculation','',
'The first column uses printed manuscript pages. Each link in the last column gives the item number and the original page or range. For example, the proof of the rate bound in Appendix K.4 uses both 142 and 143. The links open the first page of each cited range.', '',
'| Paper | Source | Supporting pages |','| --- | --- | --- |']
sources = []
for line in (paper/'Transverse_Isotropy.tex').read_text().splitlines():
    m=re.fullmatch(r'\\input\{((?:sections|appendices)/[^}]+)\}',line.strip())
    if m:
        file=paper/(m[1]+'.tex')
        sources.append(file)
        for nested in re.findall(r'\\input\{(sections/[^}]+)\}',file.read_text()):
            sources.append(paper/(nested+'.tex'))
# Compare citation order, page, and printed locator with the actual release PDF.
refs=[]
for p in doc:
    if any(l.get('nameddest')=='cite.Comp' for l in p.get_links()):
        matches=re.findall(r'\[4(?:,\s*([^]]+))?\]',p.get_text())
        assert matches
        refs.extend((p.get_label(),m) for m in matches)
def normalized(t):
    return re.sub(r'\s+','',t.replace('~',' ').replace('--','–'))
entries=[]
for src in sources:
    for line_no,line in enumerate(src.read_text().splitlines(),1):
        for hit in re.finditer(r'\\cite(?:\[([^]]+)\])?\{Comp\}',line):
            cited=hit[1] or ''
            page,visible=refs[len(entries)]
            assert normalized(visible)==normalized(cited),(cited,visible)
            links=[]
            for m in re.finditer(r'(\d{2,3}),\s*(?:pp?\.\s*)?(R?\d+)(?:–(R?\d+))?|check C(\d)',cited.replace('~',' ').replace('--','–')):
                item,lo,hi,check=m.groups()
                links.append(check_link(int(check)) if check else address(item,lo,hi))
            assert len(links)==len(re.findall(r'(?<![0-9.\-])(?:\d{2,3},\s*(?:pp?\.|R\d)|check C\d)',cited.replace('~',' '))),cited
            if not cited:links=['[Reading paths](One_Similarity.pdf#page=2)']
            assert links
            path=src.relative_to(root).as_posix()
            entries.append(f'| {manuscript(page)} | [{src.name} L{line_no}](../{path}#L{line_no}) | {" · ".join(links)} |')
assert len(entries)==len(refs)
info+=entries
info+=['','## All 24 items','',
'The short PDFs are useful on a slow connection. The last column gives the physical page in the 386-page collection. Gaps in the original page numbers reflect selection. Every page range cited in the manuscript is included.','',
'| Item | Question or calculation | Collection page |','| --- | --- | ---: |']
for item,start in starts.items():
    info.append(f'| [{item}](source/items/{item}.pdf) | {titles[item]} | [{start}](One_Similarity.pdf#page={start}) |')
info+=['','## Scope and reproduction','',
'The working papers record how the arguments developed. Historical references within them to old builds, programs, or explorers describe the calculations made then. This edition preserves the cited mathematical pages, the [page map](source/items/index.json), the [source for C1–C4](source/continuation.tex), and the [assembly program](source/reader.py). The [verification register](../verification/README.md) identifies the computations supplied for the current manuscript. Earlier development archives are outside this release.','',
'Run '+chr(96)+'make supplement'+chr(96)+' at the repository root to rebuild the collection. See [reproduction instructions](../RUN.md).']
output('research/README.md',info)
print(f'{len(entries)} citations to [4] checked against the manuscript, 24 items, 380 facsimile pages.')
if '--source' in sys.argv:
    labels={}
    for s in (root/'build/paper/Transverse_Isotropy.aux').read_text().splitlines():
        a=re.match(r'\\newlabel\{([^}]+)\}\{\{([^}]*)\}\{(\d+)\}',s)
        if a:labels[a[1]]=(a[2],a[3])
    records=[]
    for src in sources:
        kind=''
        for i,line in enumerate(src.read_text().splitlines(),1):
            m=re.search(r'\\begin\{(theorem|lemma|corollary|proposition|definition)\}',line)
            if m:kind=m[1].title()
            for key in re.findall(r'\\(?:label|readmark)\{([^}]+)\}',line):
                if key not in labels:continue
                typ=kind if m and not key.startswith(('eq:','fig:','tab:')) else {'fig':'Figure','tab':'Table','app':'Appendix','sec':'Section','eq':'Equation','part':'Part'}.get(key.split(':')[0],'Label')
                number,pg=labels[key]
                if key=='app:guide':number='guide'
                if key not in {r[1] for r in records}:
                    records.append((int(pg),key,typ+' '+number,src.relative_to(root).as_posix(),i))
    assert set(labels)=={r[1] for r in records},set(labels)-{r[1] for r in records}
    intro=['# Source index','','Each row joins a printed label to a PDF page and a source line. For a figure generated by a macro the link points to its placement in the text. The release PDF has three Roman-numbered pages between pages 7 and 8.','',
           '| Printed label | Page | LaTeX key | Source |','| --- | ---: | --- | --- |']
    for pg,key,typ,src,i in sorted(records,key=lambda r:r[0]):
        intro.append(f'| {typ} | {manuscript(pg)} | '+chr(96)+key+chr(96)+f' | [{Path(src).name} L{i}](../{src}#L{i}) |')
    output('docs/Source_index.md',intro)
    print('Mapped',len(records),'labels to source and printed page.')
