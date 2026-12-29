"""Check links in the release and confirm that the paper can find the supporting calculations."""
from pathlib import Path
import re
import fitz

if not __debug__:
    raise SystemExit("Run the checks with Python assertions enabled.")
root=Path(__file__).resolve().parents[1]
base='https://github.com/johndtuesday/'
project='Incompressible_Transversely_Isotropic_Classification_PreLean'
prefix=base+project+'/blob/main/'
pdf=fitz.open(root/'release/Transverse_Isotropy.pdf')
supp=fitz.open(root/'research/One_Similarity.pdf')
assert len(pdf)==215 and len(supp)==386
assert len(supp.get_toc())==413 and sum(len(p.get_links()) for p in supp)==35
assert pdf.metadata['title']==(root/'README.md').read_text(encoding='utf-8').splitlines()[0][2:]
urls=set()
for doc in [pdf,supp]:
    assert not doc.needs_pass and doc.embfile_count()==0
    for p in doc:
        for l in p.get_links():
            if l['kind']==fitz.LINK_GOTO:
                assert 0<=l['page']<len(doc)
            uri=l.get('uri','')
            if uri:
                urls.add(uri)
                if uri.startswith(prefix):
                    assert (root/uri[len(prefix):]).is_file(),uri
for path in ('Ericksen_Classification/blob/main/paper/Universal_Deformations.pdf',
             'Incompressible_Monoclinic_Classification/blob/main/release/Monoclinic.pdf'):
    assert base+path in urls,path
for path in ('research/One_Similarity.pdf','research/README.md','verification/code/sheet.py',
             'verification/checks/sheet.txt','verification/code/branches.py','verification/code/euler.py'):
    assert prefix+path in urls,path
# Check each rendered local link in the Markdown, including line and PDF offsets.
specs=[root/'README.md',root/'RUN.md',root/'LICENSE.md']
specs.extend(root.glob('*/**/*.md'))
checked=0
for path in specs:
    if 'build' in path.relative_to(root).parts or any(x.startswith('.') for x in path.relative_to(root).parts):
        continue
    text=path.read_text(encoding='utf-8')
    for link in re.findall(r'\]\(([^)\s]+)\)',text):
        if link.startswith(('https:','mailto:','#')):
            continue
        name,_,frag=link.partition('#')
        dst=(path.parent/name).resolve()
        assert dst.is_relative_to(root) and dst.exists(),(path,link)
        if frag.startswith('page='):
            doc=pdf if dst.name=='Transverse_Isotropy.pdf' else supp
            assert 1<=int(frag.split('=')[1])<=len(doc),link
        elif frag.startswith('L'):
            assert int(frag[1:])<=len(dst.read_text(encoding='utf-8').splitlines()),link
        checked+=1
print(f'{checked} local Markdown links resolved. Both PDFs and the citation targets passed.')
