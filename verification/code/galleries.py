"""Two galleries of spatial fibers. Projection is orthographic throughout.
Writes exact samples used by both sites with --export DIR. No image inputs.
"""
from pathlib import Path
import sys, json
import numpy as np
from numpy import pi, sin, cos
import solve
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import Rectangle
plt.rcParams.update({'font.family':'DejaVu Serif','mathtext.fontset':'cm','pdf.fonttype':42,
                     'lines.solid_capstyle':'round','path.simplify':False})
out=Path(__file__).resolve().parents[1]/'figures'
ink,teal,gold,light='#203751','#006f70','#ae5e06','#e3ebed'
def trace(case,n):
    h=2*pi/n
    x,y=np.meshgrid(np.arange(n)*h,np.arange(n)*h)
    if case=='normal':
        init=solve.data(x,y,0,.24,'normal')
    else:
        u=(0 if case=='one' else .16)*sin(y)
        w=np.sqrt(1-2*u*u)
        init=np.stack([u*w,u*w,w*w-.22*sin(x)])
    seeds=np.array(np.meshgrid([-.89,0,.89],[-1.03,-.51,0,.51,1.03])).reshape(2,-1)
    assert np.all(seeds[:,7]==0)
    runs=[];margin=1.
    for sign in [-1,1]:
        F,P=init.copy(),seeds.copy()
        seq=[]
        for j in range(n+1):
            t=sign*j*1.28/n
            seq.append(np.column_stack([P.T,np.full(P.shape[1],t)]))
            u,v,w,p=solve.physical(F)
            margin=min(margin,np.min(w)-1/np.sqrt(2))
            assert np.max(abs(u*u+v*v+w*w-1))<1.e-12
            if j<n:F,P=solve.step(F,P,h,sign*1.28/n)
        runs.append(seq)
    return np.array(runs[0][::-1]+runs[1][1:]).transpose(1,0,2), margin
def data():
    vals={}
    for case in ['normal','one','zero']:
        first,second,fin=[trace(case,n) for n in (32,64,128)]
        err=lambda a,b: np.linalg.norm(a[0]-b[0][:,::2],axis=-1).max()
        d1,d2=err(first,second),err(second,fin)
        print(case,'max changes %.3e %.3e, min sampled margin %.5f'%(d1,d2,min(a[1] for a in [first,second,fin])))
        assert d2<d1/6 and d2<1.e-5 and fin[1]>.04
        vals[case]=fin[0]
    return vals
def xyz(x,y,z):return np.array(np.broadcast_arrays(x,y,z)).T
def sheet(theta):
    t=np.linspace(-1.15,1.15,61)
    return [xyz(t*cos(a)-d*sin(a),t*sin(a)+d*cos(a),z) for z,a in theta for d in [-.76,-.38,0,.38,.76]]
def helices(power):
    t=np.linspace(-pi*.628,pi*.628,201)
    return [xyz(r*cos(t-.73+phase),r*sin(t-.73+phase),(.42*r**power if power<3 else .42*(1+.4*(r-1)))*t) for phase in [0.,pi] for r in (.68,1.,1.32)]
def catalog(vals):
    R=np.linspace(.22,1.35,101); t=np.linspace(0,2*pi,241)
    lev=[-.86,0,.86]
    G=np.arange(8)*pi/4-.67
    lines=[xyz(x,y,np.array([-1.22,0,1.22])) for x in [-1.,0.,1.] for y in [-.84,-.42,0.,.42,.84]]
    j=np.arange(26)
    col=np.arccos(1-2*(j+.5)/26)
    rays=[xyz(R*sin(u)*cos(v),R*sin(u)*sin(v),R*cos(u)) for u,v in zip(col,j*2.399963)]
    stacks=sheet([(z,.80+.91*z) for z in lev])
    axrays=[xyz(R*cos(b),R*sin(b),z) for z in lev for b in G]
    circs=[xyz(r*cos(t-.67),r*sin(t-.67),z) for z in lev for r in [.46,.89,1.32]]
    spirals=[xyz(R*cos(b+np.log(R)),R*sin(b+np.log(R)),z) for z in lev for b in G]
    assert all(np.array_equal(helices(k)[1],helices(0)[1]) for k in (2,3))
    return {'sixmeasures':[
      ('A   No bending','Turning layers',stacks,7,30),
      ('B   No bending','Rays from an axis',axrays,8,61),
      ('C   No spreading','Circular fibers',circs,4,0),
      ('D   No twist','Quadratic rise',helices(2),1,100),
      ('E   No shear','Equal rises',helices(0),1,100),
      ('F   No twist','Normal entries',vals['normal'],8,128)],
      'sixcounts':[
      ('5 independent similarities','Parallel lines',lines,7,1),
      ('4 independent similarities','Point rays',rays,6,59),
      ('3 independent similarities','Plane spirals',spirals,8,67),
      ('2 independent similarities','Variable-rise helices',helices(3),1,100),
      ('1 independent similarity','Translated slices',vals['one'],7,128),
      ('0 independent similarities','Tilted entries',vals['zero'],7,128)]}
def project(P):
    az=-1.13;el=.39
    right=np.array([-sin(az),cos(az),0])
    up=np.array([-sin(el)*cos(az),-sin(el)*sin(az),cos(el)])
    return .965*P@np.stack([right,up,np.cross(right,up)]).T
def render(name,gallery):
    fig=plt.figure(figsize=(7.26,6.12))
    for j,(title,tag,curves,gi,mi) in enumerate(gallery):
        ax=fig.add_axes([.003+.334*(j%3),.015+.519*(1-j//3),.326,.421])
        ax.set(xlim=(-1.75,1.75),ylim=(-1.79,1.79));ax.set_aspect('equal');ax.axis('off')
        ax.add_patch(Rectangle((-1.74,-1.78),3.48,3.56,fc='#f7fafb',ec='#d2dfe3',lw=.75))
        ax.text(0,2.31,title,color=ink,ha='center',va='bottom',fontsize=11.6 if name=='sixmeasures' else 10.35,fontweight='bold',clip_on=False)
        ax.text(0,1.89,tag,color=ink,ha='center',va='bottom',fontsize=10.9,fontweight='normal',clip_on=False)
        if name=='sixmeasures' and j in (1,2,3,4) or name=='sixcounts' and j in (2,3):
            ax.plot([0,0],[-1.53,1.53],'--',color='#88999f',lw=.8,dashes=(3,2.8))
        if name=='sixcounts' and j==1:ax.scatter([0],[0],s=13,ec=ink,fc='white',lw=.8)
        for k,c in enumerate(curves):
            if k==gi:continue
            for ii in np.array_split(np.arange(len(c)-1),min(len(c)-1,10)):
                X,Y,Z=project(c[ii[0]:ii[-1]+2]).T
                ax.plot(X,Y,c=teal,lw=1.18,alpha=.71+np.mean(Z)*.145)
        p=project(curves[gi]);ax.plot(*p[:,:2].T,c=gold,lw=2.18,path_effects=[pe.Stroke(linewidth=3.5,foreground='white'),pe.Normal()])
        ax.scatter(*p[mi,:2],s=23,ec='white',fc=gold,lw=.65,zorder=6)
        assert max(np.abs(project(c)[:,:2]).max() for c in curves)<1.739
    fig.savefig(out/(name+'.pdf'),bbox_inches='tight',pad_inches=.04,metadata={'CreationDate':None,'ModDate':None});plt.close(fig)
if __name__=='__main__':
    allsets=catalog(data())
    for name,blocks in allsets.items():
        render(name,blocks)
        if '--export' in sys.argv:
            folder=Path(sys.argv[sys.argv.index('--export')+1]);folder.mkdir(exist_ok=True,parents=True)
            (folder/(name+'.json')).write_text(json.dumps([dict(title=t,subtitle=s,selected=k,sample=m,curves=[np.asarray(line).round(8).tolist() for line in C]) for t,s,C,k,m in blocks],separators=(',',':')))
