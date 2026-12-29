"""Placement grid adapted from J. A. Evans, Monoclinic source, render_case_figures.py."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch
out=Path(__file__).resolve().parents[1]/'figures'
plt.rcParams.update({'pdf.fonttype':42, 'font.family':'DejaVu Sans','font.size':9,'mathtext.fontset':'stix'})
ref,cur,ink,gray='#12646d','#9b4629','#243540','#62767e'
def save(f,n):f.savefig(out/(n+'.pdf'),bbox_inches='tight',pad_inches=.055);plt.close(f)
def arrow(a,p,q,color=ink):a.annotate('',q,p,arrowprops=dict(arrowstyle='-|>',color=color,lw=1.25,shrinkA=0,shrinkB=0,mutation_scale=8))
def bare(a):a.set_aspect('equal');a.axis('off')
from placement import sample,D
# Use one set of curves for the overview and the six detailed plates.
titles=['Affine stretch','Plane to cylinder','Cylinder to plane','Cylinder to cylinder','Sphere to sphere','Logarithmic cylinder']
f,ax=plt.subplots(3,2,figsize=(7.6,5.25))
f.subplots_adjust(wspace=.04,hspace=.46,top=.945,bottom=.202,left=.012,right=.988)
def points(i,j,plan=False):
    x,o,paths,proj,*_=sample(i)
    if plan:
        assert i==5
        proj=np.eye(3)[:2]
    if i>=4:proj=np.array([[0,-1],[1,0]])@proj
    g=D['F'+str(i)][j]
    def view(Q):return np.array([g(*q) for q in Q])@proj.T
    pp=[(view(Q),k) for Q,k in paths if (k!='ghost' or not plan)]
    if plan:pp.append((np.array([[0,0],view([x])[0]]),'axis'))
    return pp,view([x,o])
def pair(i,a,dx,dy,sep,plan=False):
    vv=[points(i,j,plan) for j in (0,1)]
    bounds=[]
    for pp,_ in vv:
        allpts=np.vstack([q for q,k in pp])
        bounds.append((allpts.min(0),allpts.max(0)))
    w,h=np.max([b-a for a,b in bounds],axis=0)
    scale=min(dx/w,dy/h)
    for j,(pp,marks) in enumerate(vv):
        shift=np.array([(-sep,sep)[j],0])-.5*sum(bounds[j])*scale
        def draw(y):return scale*y+shift
        c=(ref,cur)[j]
        q=[p for p,k in pp if k=='edge']
        assert len(q)==4
        a.fill(*draw(np.vstack([q[0],q[3],q[1][::-1],q[2][::-1]])).T,color=c,alpha=.11,linewidth=0)
        for p,k in pp:
            if k=='fiber' and not plan:continue
            if k=='axis':
                a.plot(*draw(p).T,color=gray,lw=.56,ls=':')
                a.plot(*draw(p[0]),'o',ms=2.6,color=ink)
                continue
            lw,color={'ghost':(.36,'#cbd4d9'),'mesh':(.36,'#95a9b5'),'edge':(.65,c),
                      'central':(1.84,c),'fiber':(.68,c)}[k]
            a.plot(*draw(p).T,color=color,lw=lw,solid_capstyle='round')
        for pt,mark,ms,col in zip(draw(marks),['o','s'],[4.3,3.35],['#D38B00','#295599']):
            a.plot(*pt,mark,ms=ms,color=col,mec='white',mew=.48,zorder=10)
for i,a in enumerate(ax.flat):
    bare(a);a.set(xlim=(-2.26,2.26),ylim=(-.81,.82))
    a.set_title(r'$\mathsf{F}_{'+str(i)+'}$   '+titles[i],size=10.6,color=ink,pad=1)
    pair(i,a,1.62,1.50,1.12)
    arrow(a,(-.202,0),(.202,0))
inset=f.add_axes([.045,.011,.91,.166]);bare(inset)
inset.set(xlim=(-5.8,5.8),ylim=(-.76,.76))
pair(5,inset,1.75,1.34,1.33,True)
arrow(inset,(-.29,0),(.29,0))
for t,k in [(-2.55,'Material rays'),(2.55,'Current spirals')]:
    inset.text(t,0,k,ha='right' if t<0 else 'left',va='center',size=9.4,color=ink)
inset.text(0,.49,r'$\mathsf{F}_5$',ha='center',va='center',size=10.2,color=ink)
save(f,'case_atlas')
