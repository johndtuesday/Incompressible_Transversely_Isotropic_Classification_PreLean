"""Assemble a bookmarked reader from facsimiles. Python 3 and PyMuPDF."""
import fitz,json,sys
from pathlib import Path
base=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else base.parent/'One_Similarity.pdf'
items={int(k):v for k,v in json.loads((base/'items/index.json').read_text()).items()}
titles={
98:'Testing the disk and prescribing a motion at one point',
99:'Checking the exclusion of additional motions',
100:'Transport and flux on a small elliptic disk',
101:'Regularity at the rim',
102:'Closest approach, meridian ovals, and the winding ratio',
103:'Auditing the circular core and the count',
108:'A spiral sheet with different neighbors',
109:'What can be read from the starting disk',
133:'The obstruction at constant oblique inclination',
134:'Checking the obstruction and crossing along a normal arc',
135:'Resonance and smooth crossings',
136:'A guide in the surface and the helical example',
137:'Regularity along a guide and data at oblique incidence',
138:'An isolated normal mark',
139:'Data at an inward crossing',
140:'Restrictions on the marked curve',
141:'Analyticity along one fiber and the incidence function',
142:'Transfer of regularity and simple outward completion',
143:'Relative freedom at finite orders of contact',
144:'Auditing the rate of departure and the marked fiber',
145:'Testing for a reference completion',
146:'A smooth incoming material with no completion',
147:'Two independent readings, arbitrary outward flatness',
148:'Audit of the two readings and the obstruction'}
groups={98:'43-46    /    A motion on a disk and a fiber on an orbit',133:'45, 47    /    Constant inclination and the acoustic surface',138:'48    /    The marked fiber, incidence, and continuation'}
nav=[
(98,5,'Will the data copy?','The count comes from one linear system on a neighborhood of the mark. For the sharpened vertical-entry examples and the screw, use Sections 43 and 44 in the manuscript.'),
(100,18,'What data replace an initial curve?','Start with the reduced flux. Item 101 checks the endpoint, and item 102 revisits how to follow the closest point when the curve changes.'),
(102,9,'Can a fiber close around a core?','Compare meridian coordinates after one circuit. Item 103 recovers the advance independently. The new drawing uses the original two winding ratios.'),
(136,21,'What can remain fixed?','Start with the helical cylinder, then return to the analytic guide and smooth transverse data in item 136. Item 137 separates tangency from oblique crossing.'),
(141,3,'When can we prescribe the whole fiber?','Compare the incidence convention in Section 48 against the crossing parameter in each calculation. A negative simple derivative means inward contact.'),
(143,3,'What is free once one completion is known?','Read the additions on the marked fiber. Item 142 deals with simple contact. Item 143 treats finite higher orders and item 144 checks the loss of derivatives.'),
(147,11,'Does a completion exist at all?','The test uses exact data and a limit over shrinking regions. Item 146 gives an obstruction. Item 147 includes infinitely flat contact. Read item 148 with its proof.')]
d=fitz.open()
for k in range(2):d.new_page(width=612,height=792)
toc=[[1,'One similarity',1],[2,'Reading paths',2]]
note=fitz.open(base/'continuation.pdf')
assert len(note)==4
d.insert_pdf(note)
toc += [[1,"Continuation at the acoustic surface",3]]+[[2,"C%d   "%(i+1)+title,3+i] for i,title in enumerate(["Traces on the level","Comparison at equal arc lengths","The two graph readings","Failure of existence"])]
loc={};first={}
for n,pp in items.items():
 f=fitz.open(base/('items/%d.pdf'%n))
 assert len(pp)==len(f)
 first[n]=len(d)
 if n in groups:toc.append([1,groups[n],len(d)+1])
 toc.append([2,'%s   %s'%(n,titles[n]),len(d)+1])
 for j,(k,t) in enumerate(pp):
    loc[n,k]=len(d)+j
    if t:toc.append([3,'%d.%s   %s'%(n,k,t),len(d)+j+1])
 d.insert_pdf(f)
ink=(.08,.19,.29);teal=(.016,.39,.4);rust=(.66,.24,.11);gray=(.27,.35,.42)
def txt(x,y,s,size=10,font='helv',col=ink):
    assert x+fitz.get_text_length(s,fontname=font,fontsize=size)<581,(x,y,s)
    p.insert_text((x,y),s,fontsize=size,fontname=font,color=col)
def para(x,y,w,h,s):
    ret=p.insert_textbox(fitz.Rect(x,y,x+w,y+h),s,fontname='tiro',fontsize=11.7,lineheight=1.14,color=ink)
    assert ret>=0,(ret,s)
def bar(y):p.draw_line((47,y),(563,y),width=.65,color=(.67,.77,.79))
def link(top,bot,i):
    p.insert_link({'kind':fitz.LINK_GOTO,'from':fitz.Rect(44,top,566,bot),'page':i,'to':fitz.Point(0,0)})
for i in (0,1):
 p=d[i];txt(47,37,'TRANSVERSE ISOTROPY     /     PART VII                                      SUPPORTING CALCULATIONS      %d / 2'%(i+1),9,'hebo',teal)
 bar(47)
 txt(47,83,['One similarity','Reading paths'][i],27,'tibo')
 txt(47,104,['Supporting calculations for Part VII    /    John A. Evans','Choose a question to open the indicated calculation.'][i],12,'tiro',gray)
 bar(738)
 txt(47,758,'Select a row to open it. The bookmarks also lead to individual calculations.' if i==0 else 'Return to the index',9.5,'hebo',teal)
 link(740,765,1-i)
 if i==0:
    para(47,119,514,44,'Open pages C1-C4 for the check of Sections 47 and 48. The numbered items retain their original printed pagination. The right column gives the first page of each item in this collection.')
    link(118,154,2)
    y=168
    for n,name in titles.items():
        if n in groups:
            txt(47,y,groups[n],11,'hebo',rust);y+=20
        txt(48,y,str(n),10,'hebo',teal);txt(90,y,name,10.7,'tiro')
        txt(540,y,str(first[n]+1),9.6,'hebo',gray);link(y-12,y+4,first[n]);y+=19
 else:
    y=135
    for n,k,title,body in nav:
        dest=loc[n,str(k)]
        txt(47,y,'%d.%s'%(n,k),10,'hebo',rust);txt(109,y,title,13,'tibo',teal)
        para(109,y+7,452,46,body);link(y-14,y+52,dest);y+=71
    bar(624);txt(47,645,'Open the continuation audit     /     C1-C4',13,'tibo',teal);link(627,721,2)
    para(47,654,514,80,'C1 compares the traces on the level. C2 puts the rate test in terms of a physical distance. C3 follows the two readings through the matching argument. C4 separates the algebra of the obstruction from its analytic hypotheses. The original papers keep their own notation. In the crossing calculations m denotes the inclination derivative and A the turning rate. Later checks qualify earlier claims.')
d.set_toc(toc,collapse=2)
d.set_metadata(dict(title='One similarity. Supporting calculations for Part VII',subject='Working papers cited in Part VII',author='John A. Evans'))
d.save(out,garbage=4,deflate=True)
r=fitz.open(out)
assert len(r[0].get_links())==26 and len(r[1].get_links())==9
assert all(r[i].get_text().strip() for i in range(len(r)))
assert sorted(l['page'] for l in r[0].get_links())==[1,2]+list(first.values())
assert sorted(l['page'] for l in r[1].get_links())==sorted([0,2]+[loc[n,str(k)] for n,k,*_ in nav])
print(len(r),'pages,',len(r.get_toc()),'bookmarks, 35 index links.',out.name)
