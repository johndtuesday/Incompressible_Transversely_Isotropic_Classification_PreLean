"""Report large unfilled vertical intervals after the final LaTeX pass.
A review aid, not a proof of good typography. Requires PyMuPDF.
"""
from pathlib import Path
import fitz
job=Path(__file__).resolve().parents[1]/'Transverse_Isotropy'
pdf=fitz.open(job.with_suffix('.pdf'))
bp=72/(72.27*65536)
heights={}
floats={}
for row in job.with_suffix('.boxes').read_text().splitlines():
    k,h,d=row.split()
    heights[k]=bp*(int(h)+int(d))
for row in job.with_suffix('.figpos').read_text().splitlines():
    k,_,page,y=row.split()
    top=792-bp*int(y)
    floats.setdefault(int(page),[]).append((top,top+heights[k]))
gaps=[];tails=[]
# Physical PDF offsets include a separate Roman-numbered preface.
pages={label:num for level,label,num in pdf.get_toc()}
for num,page in enumerate(pdf,1):
    if not pages["1 Introduction"]<=num<pages["Concluding Remarks from the Human Author"]:continue
    i=int(page.get_label())
    occupied=floats.get(i,[])+[(b[1],b[3]) for b in page.get_text('blocks') if 57<b[1]<729]
    y=72*.93
    for top,base in sorted(occupied):
        if top>y:gaps.append((top-y,i,y))
        y=max(y,base)
    tails.append((792-.93*72-y,i,y))
for name,values,limit in [('Internal gap',gaps,50),('Page end',tails,70)]:
    v=max(values)
    print('%s maximum %.1f bp on p. %d at y = %.1f bp'%(name,*v))
    print('Review pages above %d bp'%limit,sorted(set(i for h,i,_ in values if h>limit)))
