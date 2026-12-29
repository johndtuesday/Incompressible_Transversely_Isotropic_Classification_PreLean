"""Rebuild the geometric plates. Only analytic maps, line fields and tensors are used."""
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import FancyArrowPatch,Polygon,Arc
from numpy import sin,cos,sqrt,pi
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'mathtext.fontset':'stix',
                     'text.color':'#142f3c','pdf.fonttype':42,'axes.linewidth':.6})
ink='#102d3c'; blue='#315b89';sea='#00776f'; gold='#cd780b';red='#a43d27'
slate='#567484';grey='#91a1a9';paper='#f1f5f7'; pale='#dcf0e9';sand='#fff0d8'
def plate(height):
    f=plt.figure(figsize=(7.3, height))
    a=f.add_axes([0,0,1,1]);a.axis('off');a.set_aspect('equal')
    a.set_xlim(0,7.3);a.set_ylim(0,height)
    return f,a
def done(f,title):
    f.savefig(Path('figures')/(title+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    plt.close(f)
def arrow(a,p,q,c=ink,w=1.15,style='-|>',scale=10,**kw):
    a.add_patch(FancyArrowPatch(p,q,color=c,arrowstyle=style,mutation_scale=scale,lw=w,
                          shrinkA=0,shrinkB=0,zorder=6,**kw))
def point(a,p,c=ink,s=20):
    a.scatter(*p,c=c,s=s,zorder=8,edgecolors='white',linewidths=.5)
def line(a,x,c=ink,w=1,ls='-',**kw):
    a.plot(*np.asarray(x).T,color=c,lw=w,ls=ls,solid_capstyle='round',**kw)
def poly(a,x,fc=paper,c=slate,lw=.65,**kw):
    a.add_patch(Polygon(x,closed=True,facecolor=fc,edgecolor=c,lw=lw,**kw))
def lab(a,p,word,c=ink,size=11,how='center',**kw):
    a.text(*p,word,color=c,fontsize=size,ha=how,va='center',**kw)
def head(a,x,y,t):lab(a,(x,y),t,ink,9.3,weight='bold')
def polar(r,t,o=(0,0)):
    return np.stack([r*cos(t),r*sin(t)],axis=-1)+o
# A material sector and the two placed images with their true common length scale.
f,ax=plate(2.46)
for k,o in enumerate([(.78,.39),(3.18,.19),(6.42,.51)]):
    head(ax,[1.24,3.66,6.05][k],2.30,['Original sector','Widen the hole','Turn the layers'][k])
    lo,hi=1.,2.25
    A,B=.47,1.87
    r=np.linspace(lo,hi,221)
    def image(r,t):
        return polar(.675*sqrt(r*r+(k==1)),t+(k==2)*np.log(r),o)
    contour=np.vstack([image(hi,np.linspace(A,B,100)), image(r[::-1],B), image(lo,np.linspace(B,A,100)),image(r,A)])
    poly(ax,contour,paper,'none')
    for rr in np.linspace(lo,hi,6):line(ax,image(rr,np.linspace(A,B,150)),grey,.52)
    for t in np.linspace(A,B,7):line(ax,image(r,t),grey,.55)
    for t0 in np.arange(-.39,1.9,.112):
        t=t0+np.log(r);u=(t>=A)&(t<=B);line(ax,image(r[u],t[u]),sea,.93)
    line(ax,contour,ink,.86)
    line(ax,image(r,.8+np.log(r)),gold,2.65)
    point(ax,image(1.64,.8+np.log(1.64)),ink,29)
    point(ax,o,slate,12)
done(f,'specimen')
# Differential as the tangent map. Nonlinear shear with det=1.
f,ax=plate(2.23)
for k in (0,1):
    o=np.array([1.53+4.02*k,.98])
    def place(x,y):
        x,y=np.broadcast_arrays(x,y)
        return np.stack([x+k*(.42*y+.25*y*y-.17),y],axis=-1)+o
    t=np.linspace(-1,1,140)
    poly(ax,np.vstack([place(-1.12,.8*t),place(1.12,-.8*t)]),paper,'none')
    for u in np.linspace(-1.12,1.12,9):line(ax,place(u,.8*t),slate,.55)
    for v in np.linspace(-.8,.8,7):line(ax,place(t*1.12,v),slate,.55)
    curve=place(.77*t-.14,t*.62+.18*t*t)
    line(ax,curve,sea,2)
    v0=place(-.14,0);U=np.array([.77+.42*.62*k,.62])
    arrow(ax,v0,v0+U,gold,1.85,scale=12)
    point(ax,v0)
    lab(ax,v0+[-.02,-.168],r'$\mathbf{x}$' if k else r'$\mathbf{X}$',ink,12)
    lab(ax,v0+U+[.19,-.155],r'$\mathbf{F}U$' if k else r'$U$',ink,12)
    head(ax,o[0],2.055,['Reference','Current'][k])
for y,word in [(1.39,r'$\chi$'),(.55,r'$\mathbf{F}$')]:
    lab(ax,[3.50,y+.19],word,ink,13)
    arrow(ax,[2.88,y],[4.12,y],gold if y<1 else ink,1.35)
done(f,'map')
# In-plane determinant-one map, unchanged third direction. Axis labels denote unit vectors.
f,ax=plate(2.59); t=np.linspace(0,2*pi,300)
for k,o in enumerate([np.array([1.63,1.14]),np.array([5.42,1.14])]):
    angle=.41 if k else 0
    R=np.array([[cos(angle),-sin(angle)],[sin(angle),cos(angle)]])
    M=R@np.diag([1.65,1/1.65] if k else [1,1]);D=.91*M
    head(ax,o[0],2.46,['Before stretching','After stretching and turning'][k])
    poly(ax,np.array([cos(t),sin(t)]).T@D.T+o,pale if k else paper,slate,1)
    for i in range(2):
        q=D[:,i];line(ax,[o-q,o],slate,.9,'--')
        arrow(ax,o,o+q,[blue,sea][i],1.7)
        lab(ax,o+q+([[.11,.17],[-.19,.11]] if k else [[.14,0],[0,.13]])[i],
            [r'$\lambda_1 e_1$',r'$\lambda_2 e_2$'][i] if k else [r'$E_1$',r'$E_2$'][i],ink,12)
    point(ax,o)
arrow(ax,[2.98,1.11],[3.79,1.11]);lab(ax,[3.38,1.3],r'$\mathbf{F}$',ink,13)
done(f,'stretch')
# Layered, circular and helical unit line fields. The curves are exact, no ODE approximation.
f=plt.figure(figsize=(7.3,2.42))
for k in range(3):
    ax=f.add_axes([.01+.33*k,-.015,.316,.90],projection='3d',proj_type='ortho')
    ax.set(xlim=(-1.18,1.18),ylim=(-1.18,1.18),zlim=(-1.16,1.16));ax.view_init(23,-52)
    ax.set_box_aspect([1,1,1],zoom=1.11);ax.set_axis_off()
    f.text(.17+.33*k,.94,['Turning layers','Circles','Helices'][k],ha='center',weight='bold',size=9.4)
    def curve(x,y,z,main=False):
        ax.plot(x,y,z,color=gold if main else sea,lw=2.5 if main else 1.05,alpha=1 if main else .81)
    if k==0:
        t=np.linspace(-1,1,31)
        for z in np.linspace(-1,1,7):
            a=1.36*z+.21
            for b in (-.55,0,.55):
                curve(t*cos(a)-b*sin(a),t*sin(a)+b*cos(a),t*0+z,abs(z)<.01 and b==0)
    elif k==1:
        t=np.linspace(0,2*pi,200)
        for z in [-.93,-.47,0,.47,.93]:
            for r in (.52,.78,1.04):curve(r*cos(t),r*sin(t),0*t+z,z==0 and r>1)
    else:
        t=np.linspace(-3.6,3.6,240)
        for r in [.45,1]:
            for b in np.arange(6)*pi/3:curve(r*cos(t+b),r*sin(t+b),.30*t,r==1 and b==0)
done(f,'fibers')
# Different second moment at the same first moment.
f,ax=plate(2.29)
for k,o in enumerate([np.array([1.2,1.04]),np.array([4.85,1.04])]):
    head(ax,o[0]+.53,2.14,['A principal line','A mixed line'][k])
    if not k:
        poly(ax,polar(.73,t:=np.linspace(0,2*pi,180),o),paper,grey)
        arrow(ax,o,o+[0,.73],gold,1.85)
        line(ax,[o-[0,.73],o],gold,1.85)
        lab(ax,o+[.19,.59],r'$E_2$',ink,12)
    else:
        poly(ax,polar(.73,t,o),paper,grey)
        v=.73*np.array([1.,2.])/sqrt(5)
        arrow(ax,o,o+[.93,0],blue,1)
        arrow(ax,o,o+[0,.94],sea,1)
        lab(ax,o+[1.11,0],r'$E_1$');lab(ax,o+[-.16,.86],r'$E_3$')
        line(ax,[o+[0,v[1]],o+v,o+[v[0],0]],slate,.9,'--')
        line(ax,[o-v,o],gold,1.85);arrow(ax,o,o+v,gold,1.85)
        lab(ax,o+v+[.16,.1],r'$N$',ink,12)
    point(ax,o)
    lab(ax,[o[0]+1.76,1.25],r'$s=1$',ink,13)
    lab(ax,[o[0]+1.76,.88],[r'$j=1$',r'$j=13/4$'][k],sea,13)
done(f,'moments')
# A rigid placement and a placement whose gradient is the identity on the middle plane.
f,ax=plate(2.01)
for k,o in enumerate([np.array([1.7,.875]),np.array([5.08,.875])]):
    head(ax,o[0]+.1,1.872,['A rigid neighborhood','Undeformed on one cut'][k])
    v=np.linspace(-.74,.74,110)
    def fcut(x,y):
        x,y=np.broadcast_arrays(x,y)
        return np.stack([x+k*.93*y*y,y],axis=-1)+o
    poly(ax,np.vstack([fcut(-1.1,v),fcut(1.1,v[::-1])]),paper,'none')
    for x in np.linspace(-1.1,1.1,9):line(ax,fcut(x,v),sea,.87)
    for y in np.linspace(-.74,.74,7):line(ax,fcut(np.array([-1.1,1.1]),y),grey,.8)
    line(ax,fcut(np.array([-1.1,1.1]),0),gold,2.2)
    for x in [-.55,0,.55]:point(ax,fcut(x,0))
done(f,'rigidity')


# Unit polar frame and its change over an angular increment.
f,ax=plate(2.53)
o=np.array([.45,.22]);A=.24;B=.85
poly(ax,np.vstack([o,polar(2,np.linspace(A,B,100),o)]),paper,'none')
line(ax,[o,o+[2.47,0]],grey,.8);lab(ax,o+[-.16,.02],r'$O$')
for ang in (A,B):
    p=polar(2,ang,o);line(ax,[o,p],slate,1)
    arrow(ax,p,polar(.62,ang,p),blue,1.5)
    arrow(ax,p,polar(.62,ang+pi/2,p),sea,1.5)
    point(ax,p)
    lab(ax,polar(.765,ang,p)+[.08,-.01],r'$e_r$',blue,12)
    lab(ax,polar(.765,ang+pi/2,p)+[-.11,.1],r'$e_\theta$',sea,12)
line(ax,polar(2,np.linspace(A,B,100),o),gold,2)
line(ax,polar(.7,np.linspace(A,B,100),o),ink,.7)
lab(ax,polar(.96,.52,o),r'$\Delta\theta$',ink,10)
lab(ax,polar(2.14,.56,o)+[.18,.08],r'$r\,\Delta\theta$',gold,11)
lab(ax,polar(1.27,A,o)+[0,-.15],r'$r$',ink,12)
o=np.array([4.72,.4]);w=2*(B-A);h=1.62
poly(ax,[o,o+[w,0],o+[w,h],o+[0,h]],paper,slate)
for i in np.linspace(0,1,5):
    line(ax,[o+[0,i*h],o+[w,i*h]],grey,.6)
    line(ax,[o+[w*i,0],o+[w*i,h]],grey,.6)
line(ax,[o,o+[w,0]],gold,2.55)
lab(ax,o+[w/2,-.21],r'$r\,\Delta\theta$',gold,12)
lab(ax,o+[-.22,h/2],r'$\Delta z$',ink,11)
arrow(ax,o,o+[0,.67],blue,1.4);arrow(ax,o,o+[.66,0],sea,1.4)
lab(ax,o+[-.16,.59],r'$e_z$',blue,11)
lab(ax,o+[.76,.16],r'$e_\theta$',sea,11)
for p in (o,o+[w,0]):point(ax,p)
lab(ax,o+[w/2,h+.25],'An unrolled cylinder',ink,9,weight='bold')
done(f,'polar')
# The same tangent in three physical frames. All three pictures have a common scale.
f,ax=plate(2.43)
t=np.linspace(0,2*pi,220)
for i,F in enumerate([np.eye(2),np.diag([1/sqrt(2),sqrt(2)]),np.array([[1,0],[1,1]])]):
    o=np.array([1.18+2.435*i,1.10])
    head(ax,o[0],2.29,['Reference','Wider hole','Layer turn'][i])
    U=.63*F;N=np.array([1.,1.])/sqrt(2)
    poly(ax,np.stack([cos(t),sin(t)],axis=-1)@U.T+o,paper,slate)
    for k in [0,1]:
        v=U[:,k];line(ax,[o-v,o],grey,.75,'--');arrow(ax,o,o+v,[blue,sea][k],1.25,scale=8)
    v=U@N;line(ax,[o-v,o+v],gold,2.3);arrow(ax,o,o+v,ink,1.15,scale=8)
    point(ax,o)
    lab(ax,o+v+[.108,.082],r'$N$' if not i else r'$a$',ink,12)
    lab(ax,o+U[:,0]+([.14,-.02] if i!=2 else [.21,0]),r'$E_R$' if not i else r'$\mathbf{F}E_R$',blue,10.3)
    lab(ax,o+U[:,1]+[-.23,.012],r'$E_\Theta$' if not i else r'$\mathbf{F}E_\Theta$',sea,10.3)
done(f,'steps')
# Opposite faces of an oblique cut and a vector sum on the positive face.
f,ax=plate(2.24)
o=np.array([1.40,1.12]);N=np.array([.85,.52678]);N=N/np.linalg.norm(N);d=np.array([-N[1],N[0]])
poly(ax,o+np.array([-.80*d,.80*d,.80*d+.78*N,-.80*d+.78*N]),pale,'none')
poly(ax,o+np.array([-.80*d,.80*d,.80*d-.78*N,-.80*d-.78*N]),paper,'none')
line(ax,[o-.8*d,o+.8*d],ink,1.5)
arrow(ax,o,o+.83*N,ink,1.2);lab(ax,o+.98*N,r'$\nu$',ink,13)
p=o;arrow(ax,p,p+np.array([1.1,-.12]),sea,1.65)
lab(ax,p+[1.31,-.15],r'$t(\nu)$',sea,12)
p=o;arrow(ax,p,p+np.array([-1.1,.12]),sea,1.65)
lab(ax,p+[-.68,.30],r'$t(-\nu)$',sea,12);point(ax,o)
o=np.array([4.33,1.78]);v=np.array([-.9,0])
t=np.array([1.1,-.12]);u=np.array([t@N,t@d])-v
arrow(ax,o,o+u,blue,1.8);arrow(ax,o+u,o+u+v,red,1.8)
arrow(ax,o,o+u+v,sea,1.8)
arrow(ax,o,o+[.83,0],ink,1)
lab(ax,o+[.91,.14],r'$\nu$',ink,12)
lab(ax,o+[1.44,-.30],r'$\Sigma_W\nu$',blue,12)
lab(ax,o+u+[-.44,-.19],r'$-\pi_W\nu$',red,12)
lab(ax,o+[.16,-.72],r'$t(\nu)$',sea,12);point(ax,o)
done(f,'traction')
# Conservative versus nonconservative angular forces compared by their r-weighted values.
f=plt.figure(figsize=(7.3,2.59))
ax=f.add_axes([.10,.22,.38,.66])
r=np.linspace(sqrt(2),sqrt(1+2.25**2),300)
x=3+1/(r*r*(r*r-1));rxp=-(4*r*r-2)/(r*r*(r*r-1)**2)
for val,c,txt in [(0*r+1,sea,r'$s$'),(x+rxp/2,red,r'$Xs$')]:
    ax.plot(r,val,color=c,lw=1.9)
    ax.text(r[-1]+.025,val[-1],txt,va='center',color=c,fontsize=12)
ax.set(xlim=(1.38,2.64),ylim=(.72,3.2),xticks=[1.5,2.,2.5],yticks=[1,2,3],xlabel=r'$r$',ylabel=r'$r f_\theta$')
ax.tick_params(labelsize=9,direction='out',length=3)
ax.spines[['top','right']].set_visible(False)
ax.set_title('Two energy laws',fontsize=9.5,weight='bold')
ax=f.add_axes([.54,.035,.44,.96]);ax.set_aspect('equal');ax.axis('off')
a=.30;b=1.18;L=1.5;H=2.35
t=np.linspace(a,b,150)
poly(ax,np.vstack((polar(L,t),polar(H,t[::-1]))),paper,ink,.9)
for c,A in [(L,sea),(H,red)]:
    line(ax,polar(c,t),A,2.5)
    for v in np.linspace(a+.14,b-.09,3):
        p=polar(c,v)
        arrow(ax,p,polar(.27,v+(pi/2 if c==H else -pi/2),p),A,1.45,scale=12)
for z in [a,b]:line(ax,[(0,0),polar(L,z)],grey,.8,'--')
point(ax,[0,0]);lab(ax,[0,-.14],r'$O$')
lab(ax,polar(L-.21,.68),r'$r_1$',sea,12);lab(ax,polar(H+.23,.68),r'$r_2$',red,12)
lab(ax,[2.07,2.31],'A closed path',ink,9.3,weight='bold')
ax.set_xlim(-.20,2.97);ax.set_ylim(-.29,2.53)
done(f,'circulation')
# Two neighboring directions in a section through a regular level.
f,ax=plate(2.04)
for k in range(2):
    o=np.array([1.70+3.70*k,.93])
    dx=np.array([1.22,0]);dy=np.array([.32,.35])
    head(ax,o[0],1.89,['Normal line','Tangent line'][k])
    for dz in (-.44,0,.44):
        p=o+[0,dz];poly(ax,[p-dx-dy,p+dx-dy,p+dx+dy,p-dx+dy],pale if dz==0 else paper,slate,.73)
    if not k:
        arrow(ax,o,o+[0,.82],gold,2)
        line(ax,[o,o-[0,.78]],gold,1.6,'--')
        lab(ax,o+[.25,.72],r'$a$',ink,12)
    else:
        v=np.array([.99,.21]);line(ax,[o-v,o+v],gold,2.5)
        arrow(ax,o,o+v,gold,2)
        lab(ax,o+v+[-.10,-.14],r'$a$',ink,12)
    arrow(ax,o+[-.83,0],o+[-.83,.73],blue,1.2)
    lab(ax,o+[-.60,.65],r'$\nabla X$',blue,11)
    point(ax,o)
done(f,'levels')


# A family of exact helical fibers in an inflated sector. Each outlined cylindrical
# sheet is a separate piece of the same specimen, shown at its true radius.
f,ax=plate(2.93)
for case in (0,1):
    x0=1.82+3.65*case
    head(ax,x0,2.765,['Reference','Wider hole'][case])
    for side,R0 in enumerate((1.12,1.91)):
        o=np.array([x0+(side-.5)*1.67-.14,1.22])
        rad=sqrt(R0*R0+case)
        psi=.36+.36*(R0-1.12)
        W=.87;H=1.70
        def view(t,z):
            t,z=np.broadcast_arrays(t,z)
            return o+.878*np.stack([rad*sin(t), z-.32*rad*(cos(t)-.96)],axis=-1)
        t=np.linspace(-W/2,W/2,190)
        poly(ax,np.vstack([view(t,-H/2),view(t[::-1],H/2)]),paper,slate)
        for v in np.linspace(-W/2,W/2,6):line(ax,[view(v,-H/2),view(v,H/2)],grey,.55)
        for z in np.linspace(-H/2,H/2,5):line(ax,view(t,z),grey,.45)
        for b in np.arange(-7,8)*.265:
            z=R0*t*np.tan(psi)+b;I=np.abs(z)<H/2
            line(ax,view(t[I],z[I]),gold if b==0 else sea,2.4 if b==0 else 1.12)
        point(ax,view(0,0))
        lab(ax,[o[0],.175],(r'$R=' if not case else r'$r=')+f'{rad:.2f}'+r'$',ink,11)
done(f,'redraw')


# In the independent-gradient argument, vectors in a nonorthogonal basis
# and the rank-one action obtained by orthogonal projection to the plane.
f,ax=plate(1.87)
o=np.array([.39,.22]);g=np.array([2.04,0]);h=np.array([.61,1.29])
poly(ax,[o,o+g,o+g+h,o+h],paper,grey)
for v,label,pos in [(g,r'$g$',[.14,0]),(h,r'$h$',[-.13,.02])]:
    arrow(ax,o,o+v,blue,1.45);lab(ax,o+v+pos,label,blue,12)
for xi in [.36,.67,1]:
    arrow(ax,o,o+g+xi*h,sea,1.15)
lab(ax,o+g+h+[.24,.12],r'$g+\xi h$',sea,11)
o=np.array([4.27,.22])
poly(ax,[o,o+g,o+g+h,o+h],paper,grey)
q0=o+[.54,.34];p=np.array([1.31,.58])
line(ax,[q0-.29*p,q0+1.27*p],gold,1.15,'--')
arrow(ax,q0,q0+p,gold,1.9);lab(ax,q0+p+[.15,.16],r'$a_{\parallel}$',gold,12)
arrow(ax,q0,q0+np.array([.25,.81]),ink,1.35);lab(ax,q0+np.array([.41,.79]),r'$v$',ink,12)
arrow(ax,q0,q0+(.25*1.31+.81*.58)*p,ink,1.1)
lab(ax,q0+.77*p+[.23,-.27],r'$(a_{\parallel}\!\cdot v)\,a_{\parallel}$',ink,10)
point(ax,q0);done(f,'plane')
