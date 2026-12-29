"""Six one-director plates. Placement parametrizations and complex-step Jacobian
adapted from the supplied J. A. Evans Monoclinic draw_atlas.py."""
from pathlib import Path
import numpy as np
from numpy import cos,sin,pi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch,Polygon,Circle,Arc
out=Path(__file__).resolve().parents[1]/'figures'
plt.rcParams.update({'font.family':'serif','font.serif':['DejaVu Serif'],'mathtext.fontset':'cm','pdf.fonttype':42,'font.size':10,'axes.unicode_minus':False})
teal,rust,ink,slate,gold,shade='#006F70','#AD3C1E','#22384F','#8CA1AC','#986311','#E8EEF0'
def save(f,n):
    f.savefig(out/(n+'.pdf'),bbox_inches='tight',pad_inches=.045)
    plt.close(f)
def bare(a):a.axis('off');a.set_aspect('equal')
def stroke(a,p,q,c=ink,s=10,lw=1.35):
    a.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',shrinkA=0,shrinkB=0,mutation_scale=s,color=c,lw=lw,zorder=12))
from placement import sample, D, jac
def closeup(i,render):
    key='F'+str(i)
    f0,f1,*_=D[key]
    x,corner,pp,proj,h,ids,eta=sample(i)
    names=[('Unrolled cylinder','Unrolled cylinder'),('Plane','Unrolled cylinder'),
           ('Unrolled cylinder','Plane'),('Unrolled cylinder','Unrolled cylinder'),
           ('Meridian section','Meridian section'),('Axial view','Axial view')][i]
    views=[[],[]]
    for j,f in enumerate((f0,f1)):
        mat=ids[j]@h
        ref=f(*x)
        r=np.hypot(*ref[:2])
        angle=np.arctan2(ref[1],ref[0])
        kind=names[j]
        def develop(y):
            X,Y,Z=y.T
            if kind=='Plane':return y[:,1:]
            if i==4:return np.column_stack([np.hypot(X,Y),Z])
            if i==5:return y[:,:2]
            return np.column_stack([r*np.arctan2(Y,X),Z])
        def fold(z):
            U,V=z.T
            if kind=='Plane':return np.column_stack([0*U+ref[0],U,V])
            if i==4:return np.column_stack([U*cos(angle),U*sin(angle),V])
            if i==5:return np.column_stack([U,V,0*U+ref[2]])
            return np.column_stack([r*cos(U/r),r*sin(U/r),V])
        def formula(q):
            T,U,V=q.T
            if i==0:return np.array([1.22**j*T*U,V/1.22**(2*j)]).T
            if i==1:return np.array([np.sqrt(2.1)**j*(U+j*.15),V+.18*j*U]).T
            if i==2:return np.array([T**(1-j)*U,V+.25*j*U]).T
            if i==3:return np.array([T*(U+j*.52*V),V]).T
            if i==4:
                R=(T**3+1.25*j)**(1/3)
                return np.array([R*sin(V),R*cos(V)]).T
            a=V*(1+.16*j)+j*.85*np.log(U/1.3)
            return np.array([U*cos(a),U*sin(a)]).T
        def xyz(q):return np.array([f(*u) for u in q])
        xyz0=xyz(np.array([x,corner]))
        pts=[[],[]]
        for q,k in pp:
            y=xyz(q)
            pts[0].append((y@proj.T,k))
            if k=='ghost':continue
            z=develop(y)
            assert np.max(np.abs(fold(z)-y))<2e-13
            assert np.max(np.abs(z-formula(q)))<2e-13
            pts[1].append((z,k))
        dz=(formula(np.array([x+1e-6*h]))-formula(np.array([x-1e-6*h])))[0]/2e-6
        basis=np.array([[-sin(angle),cos(angle),0],[0,0,1]])
        if kind=='Plane':basis=np.eye(3)[1:]
        if i==4:basis=np.array([[cos(angle),sin(angle),0],[0,0,1]])
        if i==5:basis=np.eye(3)[:2]
        assert np.max(abs(dz-basis@mat))<1e-8
        assert abs(np.linalg.norm(mat)-np.linalg.norm(basis@mat))<1e-12
        if j and i in [1,2,3]:
            rect=formula(np.array([x,corner]))
            rect[1,0 if i==3 else 1]-=[0,.18*.6,.25*.6,.52*1.3*.6][i]
            assert np.linalg.norm(fold(rect)[1]-xyz0[1])>.09
        views[0].append((pts[0],xyz0@proj.T,proj@mat))
        views[1].append((pts[1],develop(xyz0),basis@mat))
    print(key,': paired section, 14 grid lines and 5 fibers, inverse views and both tangents passed.')
    if not render:return
    fig=plt.figure(figsize=(7.05,3.74))
    for row,(bottom,height) in enumerate([(.491,.422),(.012,.39)]):
        if i>=4:
            # Rotate the entire view, including the arrows, by a quarter turn.
            rot=np.array([[0,1],[-1,0]])
            views[row]=[([(q@rot,k) for q,k in pp],m@rot,w@rot) for pp,m,w in views[row]]
        bounds=[]
        for paths,marks,w in views[row]:
            points=np.vstack([q for q,_ in paths]+([np.zeros((1,2))] if row and i==5 else []))
            bounds.append(np.array([points.min(0),points.max(0)]))
        W,H=np.max([b[1]-b[0] for b in bounds],axis=0)
        ratio=(.452*7.05)/(height*3.74)
        W=max(W,H*ratio)*1.085
        for j,(paths,(p,o),w) in enumerate(views[row]):
            mid=.255+.49*j
            a=fig.add_axes([mid-.226,bottom,.452,height]);bare(a)
            x0,y0=bounds[j].mean(0)
            a.set(xlim=x0+W*np.array([-.5,.5]),ylim=y0+W/ratio*np.array([-.5,.5]))
            c=[teal,rust][j]
            for path,k in paths:
                co,lw,order={'ghost':('#D6DFE4',.48,1),'mesh':('#90A3AE',.56,2),
                  'edge':('#536D80',.82,3),'fiber':(c,1.55,5),'central':(gold,2.45,6)}[k]
                a.plot(*path.T,c=co,lw=lw,zorder=order,solid_capstyle='round')
            if row and i==5:
                a.plot([0,p[0]],[0,p[1]],color=slate,ls=':',lw=.9)
                a.plot(0,0,'o',c=ink,ms=3.3)
            a.plot(*o,marker='s',ms=4.5,color='#295599',mec='white',mew=.55,zorder=8)
            step=.20 if i>=4 else .32
            stroke(a,p,p+step*w,ink,9,1.65)
            a.plot(*p,'o',ms=5.8,color='#D38B00',mec='white',mew=.85,zorder=15)
            title=names[j] if row else ('Reference configuration','Current configuration')[j]
            fig.text(mid,.448 if row else .965,title,color=ink if row else c,
                     ha='center',va='center',size=10.4 if row else 11,weight='normal' if row else 'bold')
    save(fig,'atlas_'+key)
import sys
check='--check' in sys.argv
for i in range(6):closeup(i,not check)
if check:sys.exit(0)
def pt(r,t):return np.array([r*cos(t),r*sin(t)])
f,axes=plt.subplots(1,3,figsize=(7.35,2.03))
for j,a in enumerate(axes):
    bare(a)
    a.set(xlim=(-1,1),ylim=(-.8,.83))
    a.set_title([r'$\mathrm{P}$    Parallel planes',r'$\mathrm{R}$    Concentric shells',r'$\mathrm{Q}$    Polar lines'][j],color=ink,size=11)
    if j<2:
        for h,eta in zip([-.56,0,.56],([-.62,.05,.76] if not j else [.03,.67,1.1])):
            a.add_patch(Polygon([[-.96,h-.21],[.96,h-.21],[.96,h+.21],[-.96,h+.21]],closed=True,fc=shade,ec=slate,lw=.5))
            for x in np.linspace(-.75,.75,5):
                u=np.array([x,h]);v=pt(.174,eta);a.plot(*np.array([u-v,u+v]).T,c=teal,lw=1.7)
    else:
        for t in np.linspace(-pi,pi,12,endpoint=False):
            a.plot(*pt(np.array([0,.78]),t),c=slate,lw=.5)
            for r in [.31,.51,.73]:
                u=pt(r,t);v=pt(.096,t+pi/4);a.plot(*np.array([u-v,u+v]).T,c=teal,lw=1.25)
        r=np.linspace(.072,.81,120);a.plot(*pt(r,np.log(r)),c=gold,lw=2.4)
f.tight_layout(w_pad=1.35,pad=.15)
save(f,'freedom')
f,axes=plt.subplots(1,3,figsize=(7.4,2.45))
for j,a in enumerate(axes):
    bare(a);zeta=[0,pi/4,pi/2][j]
    a.set(xlim=(.1,1.98),ylim=(-.99,1.02))
    a.set_title([r'Radial lines',r'Logarithmic spirals',r'Circles'][j],color=ink,size=11.4)
    for t in [-.53,.53]:a.plot(*pt(np.array([.62,1.82]),t),c=slate,lw=.85)
    for r in [.62,1.82]:a.plot(*pt(r,np.linspace(-.53,.53,55)),c=slate,lw=.85)
    for h in range(-6,7):
        if j==0:
            if abs(h)>3:continue
            z=pt(np.array([.62,1.82]),.155*h)
        if j==1:
            r=np.linspace(.62,1.82,400);theta=.18*h+np.log(r/1.23);m=abs(theta)<.53
            z=pt(r[m],theta[m])
        if j==2:
            if abs(h)>3:continue
            z=pt(1.23+h*.163,np.linspace(-.53,.53,160))
        a.plot(*z,c=teal if h else gold,lw=1.05 if h else 2.3)
    for t in [-.29,.01,.31]:
        for r in [.90,1.46]:
            p=pt(r,t);q=p+pt(.235/r,t+2*zeta)
            stroke(a,p,q,'white',9,2.7);stroke(a,p,q,rust,7,1.25)
    a.text(1.05,-1.1,[r'$p=\log(R/R_*)$',r'$p=\Theta$',r'$p=-\log(R/R_*)$'][j],ha='center',color=ink,size=11)
f.tight_layout(w_pad=1.5,pad=.4);save(f,'rigid_three')
f,axes=plt.subplots(1,2,figsize=(7,2.26))
a,b=axes
for ax in axes:bare(ax)
def disk(x,y):return np.array([x+.34*y,.39*y])
t=np.linspace(0,2*pi,150)
a.fill(*disk(cos(t),sin(t)),fc=shade,ec=slate,lw=1.15)
for y in [-.62,0,.62]:
    for x in [-.61,0,.61]:
        p=disk(x,y);v=np.array([.32*x-.3*y,.78+.08*y])
        a.plot(*np.array([p-.57*v,p]).T,c=teal,lw=1.,ls='--')
        stroke(a,p,p+.61*v,teal,8)
        a.plot(*p,'o',ms=4,c=gold,zorder=14)
a.text(1.05,.39,'$N_0$',c=teal,size=12);a.text(-1.35,-.4,'$p_0$',c=gold,size=12)
a.set(xlim=(-1.49,1.49),ylim=(-.95,.97))
b.set(xlim=(-1.58,1.58),ylim=(-.65,1.28))
b.fill([0,1.02,-1.02],[0,1.02,1.02],color=shade)
for j in [-1,1]:b.plot([0,1.13*j],[0,1.13],ls=':',color=ink,lw=1.1)
b.plot([-1.38,1.38],[0,0],c=slate,lw=1.25)
stroke(b,(0,0),(0,1.17));stroke(b,(0,0),(.47,.94),teal,10,1.75)
b.text(.56,.83,'$N_0$',color=teal,size=12);b.text(-.2,1.1,r'$\nu$',color=ink,size=13)
b.text(.78,-.2,'disk',color=ink);b.text(-.69,.75,r'$\pi/4$',color=ink,size=11)
b.add_patch(Arc((0,0),1.21,1.21,theta1=90,theta2=135,lw=1,color=ink))
b.plot(0,0,'o',ms=4,c=gold,zorder=14)
f.tight_layout(w_pad=1.2,pad=.2);save(f,'disk')
print('Six Jacobian ratios and twelve pushforwards checked. Nine vector plates written.')
