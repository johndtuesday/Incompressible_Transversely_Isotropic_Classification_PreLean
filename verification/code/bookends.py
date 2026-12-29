"""Check the title, page labels, navigation, and author's text of the compiled paper."""
from pathlib import Path
import re, unicodedata
import fitz
base=Path(__file__).resolve().parents[1]
doc=fitz.open(base/'Transverse_Isotropy.pdf')
title='Universal placement/material layout pairs for incompressible transversely isotropic solids'
assert doc.metadata['title']==title
first=' '.join(doc[0].get_text().split()).split('John A. Evans',1)[0].strip()
assert first==title,first
nav={label:page-1 for depth,label,page in doc.get_toc()}
pre='Preface from the Human Author'
end='Concluding Remarks from the Human Author'
intro='1 Introduction'
refs='References'
assert nav['Contents']<nav[pre]<nav[intro]<nav[end]<nav[refs]
assert doc[nav[pre]].get_label()=='i'
assert doc[nav[intro]].get_label()==str(nav[pre]+1)
for j,p in enumerate(doc):
    lab=p.get_label()
    assert p.get_text().strip().splitlines()[-1].strip()==lab,(j+1,lab)
    if j<nav[pre]:assert int(lab)==j+1
    if j>=nav[intro]:assert int(lab)==j+1-(nav[intro]-nav[pre])
    if nav[pre]<=j<nav[intro]:assert re.fullmatch('[ivxlcdm]+',lab)
    assert all(0<=a.get('page',-1)<len(doc) for a in p.get_links() if a.get('kind')==fitz.LINK_GOTO)
links={l['page'] for i in range(nav['Contents'],nav[pre]) for l in doc[i].get_links() if 'page' in l}
for key in [pre,intro,end,refs]:
    assert nav[key] in links,key
    print(key,doc[nav[key]].get_label())
def norm(s):
    s=unicodedata.normalize('NFKC',s).replace('’',"'")
    return re.sub(r'[\s-]+','',s)
for heading,after,src in [(pre,intro,'preface.tex'),(end,refs,'concluding-remarks.tex')]:
    words=(base/src).read_text().split('\n\n',1)[1]
    words=re.sub(r'\\emph\{([^{}]+)\}',r'\1',words)
    pages=[]
    for i in range(nav[heading],nav[after]):
        lines=doc[i].get_text().strip().splitlines()
        assert lines.pop(0)==heading
        if i==nav[heading]:assert lines.pop(0)==heading
        pages.append('\n'.join(lines[:-1]))
    assert norm(words)==norm(' '.join(pages)),src
    print(src,'agrees with the printed text after normalizing line breaks, hyphens, ligatures, and apostrophes.')
print('Checked the title, navigation, and printed page labels on',len(doc),'pages.')
