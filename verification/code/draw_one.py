"""Part VII. Rebuild all twelve plates with the supplied solvers."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
from draw_fibers import *
from scipy.integrate import cumulative_trapezoid
from matplotlib.collections import LineCollection
from matplotlib.ticker import MaxNLocator
from torus import Model,tune,brentq
import cylinder
from matplotlib.patches import FancyArrowPatch
def axgrid(n,h,cols=1,w=7.38):
    f,ax=plt.subplots(cols,n,figsize=(w,h),squeeze=False)
    f.subplots_adjust(left=.02,right=.98,bottom=.043,top=1-.32/h,wspace=.11,hspace=.075)
    return f,ax if cols>1 else ax[0]
def frame(a):
    a.spines[['top','right']].set_visible(False)
    for s in a.spines.values():s.set_color(slate)
    a.tick_params(color=slate,labelcolor=ink,labelsize=8.4,length=2)
def line(a,V,c=teal,lw=1.15,**kw):
    a.plot(*np.asarray(V).T,c=c,lw=lw,**kw)
def ar(a,P,Q,c=ink,lw=1.2,m=10):
    a.add_patch(FancyArrowPatch(P,Q,arrowstyle='-|>',shrinkA=0,shrinkB=0,mutation_scale=m,color=c,lw=lw,zorder=8))
def field(j,n):
    # Independent padded calculation, observation circle at radius 2.25.
    h=4*pi/n; x,y=np.meshgrid(np.arange(-n//2,n//2)*h,np.arange(-n//2,n//2)*h)
    r=np.hypot(x,y)
    p=.24*[1+cos(x),1+cos(r),cos(x)+cos(y)][j]
    if j==1:
        w=np.clip((r-4.3)/1.85,0,1)
        p*=1-w**4*(35-84*w+70*w*w-20*w**3)
    F=np.array([p*0,p*0,1-p])
    for i in range(n//4):F,_=step(F,None,h,3.2/n)
    u,v,w,_=physical(F)
    n0=n//32; C=np.arange(-5,6)*n0+n//2
    U,V=[f[C[:,None],C] for f in (u,v)]
    assert w.min()>.93
    return U,V
def disks():
    f,axes=axgrid(3,4.96,2)
    f.subplots_adjust(bottom=.115,top=.93,hspace=.12,wspace=.06)
    for j in range(3):
        a,b=axes[:,j]
        for ax in [a,b]:
            plain(ax);ax.set(xlim=(-2.37,2.37),ylim=(-2.37,2.37))
        title(a,['Stripes','Concentric circles','Two cosine waves'][j])
        x=np.linspace(-2.25,2.25,351);X,Y=np.meshgrid(x,x)
        p=.24*[1+cos(X),1+cos(np.hypot(X,Y)),cos(X)+cos(Y)][j]
        disk=Circle((0,0),2.25,fill=False,ec=slate,lw=.7)
        a.add_patch(disk)
        im=a.imshow(p,extent=(-2.25,2.25)*2,origin='lower',cmap=palette,vmin=-.02,vmax=.48)
        im.set_clip_path(disk)
        b.add_patch(Circle((0,0),2.25,fc=wash,ec=slate,lw=.6))
        for ax in (a,b): ax.plot([-2.25,2.25],[0,0],ls=':',c=slate,lw=.8)
        x=np.arange(-5,6)*pi/8;X,Y=np.meshgrid(x,x)
        m=np.hypot(X,Y)<2.18
        a.scatter(X[m],Y[m],s=11,fc='white',edgecolors=ink,linewidth=.5)
        a.scatter(X[m],Y[m],s=1.1,c=ink)
        u,v=field(j,160);U,V=field(j,256)
        err=np.hypot(U-u,V-v)[m].max()
        print('Disk',j,'max sampled difference %.4g'%err,'maximum horizontal length %.4f'%np.hypot(U,V)[m].max())
        assert err<2.e-5 and np.max(np.hypot(U,V)[m])<.27
        for x,y,a1,b1 in zip(X[m],Y[m],U[m],V[m]):
            if np.hypot(a1,b1)<.003:dot(b,(x,y),slate,1.45)
            else:ar(b,[x,y],[x+1.46*a1,y+1.46*b1],teal,.94,6.4)
        for ax in [a,b]:dot(ax,(pi/2,0),gold,5.8)
    scale(f.add_axes([.32,.038,.36,.019]),-.02,.48,[0,.12,.24,.36,.48],'$p_0$')
    save(f,'threecolors')
def screw():
    f,axes=axgrid(2,2.88)
    h=.75
    def proj(r,t,z=None):
        if z is None:z=h*t
        return np.stack([r*cos(t+.64),z*.86+r*sin(t+.64)*.51],axis=-1)
    for i,a in enumerate(axes):
        plain(a);title(a,['Meeting the orbits','Sweeping the radius'][i])
        a.set(xlim=(-.75,2.49),ylim=(-1.32,1.99))
        line(a,[(0,-1.2),(0,1.92)],slate,.7,ls='--')
        t=np.linspace(-1.05,1.09,170)
        if not i:
            q=np.array([[x,z] for x,z in [(.48,-.25),(2.17,-.25),(2.17,.25),(.48,.25)]])
            a.add_patch(Polygon(proj(q[:,0],q[:,1],q[:,1]*0),fc=wash,ec=slate,lw=.85))
        else:
            a.add_patch(Polygon(np.vstack((proj(.7,t),proj(1.95,t[::-1]))),fc=wash,ec=slate,lw=.6))
            for k in (-1.05,-.7,-.35,.35,.7,1.09):
                line(a,proj(np.array([.7,1.95]),k),slate,.6)
        for r in np.linspace(.7,1.95,4):
            line(a,proj(r,t))
            ar(a,proj(r,.70),proj(r,.87),teal,1.1,8)
            if i:
                k=-.35
                p=proj(r,k)
                end=p+np.array([h*sin(k+.64),r*.86-.51*h*cos(k+.64)])*.48/np.hypot(r,h)
                ar(a,p,end,ink,1.3,9);dot(a,p,ink,3.8)
            dot(a,proj(r,0),gold,4.6)
        line(a,proj(np.array([.7,1.95]),0),gold,1.95)
        tag(a,(0,1.72),'$z$',ink,dx=-9)
    save(f,'sweepone')
def angles():
    f,axes=axgrid(3,2.05)
    for a,b in zip(axes,[65,45,25]):
        plain(a);a.set(xlim=(-.27,1.19),ylim=(-.22,1.22))
        title(a,str(b)+r'$^\circ$')
        t=np.deg2rad(b);P=[sin(t),cos(t)]
        ar(a,(0,0),(0,1.1));tag(a,(0,1),'$k$',dx=-10)
        ar(a,(0,0),(1.07,0),slate);tag(a,(1.1,0),'$n$',dy=-8)
        line(a,[[2**(-.5),-.09],[2**(-.5),1.09]],rust,1,ls='--')
        line(a,[P,[P[0],0]],teal,1,ls=':')
        ar(a,(0,0),[P[0],0],gold,2);ar(a,(0,0),P,teal,2.1,11)
        tag(a,P,'$N$',teal,dx=9,dy=5);dot(a,(0,0),ink,3.6)
    save(f,'inclineone')
def rim():
    from draw_rim import diagram,design
    diagram();design()
if __name__=="__main__" and not os.environ.get("SKIPFIRST"):disks();screw();angles();rim()

def wind():
    f,axes=axgrid(3,2.4)
    f.subplots_adjust(wspace=.16)
    a=.065
    k=tune(2/3,a,28);m=Model(k,32)
    b=brentq(lambda s:m.loop(s)[-1]-np.sqrt(.4),.01,a)
    for ax,name in zip(axes,['Meridian','Three circuits','Twenty circuits']):
        plain(ax);title(ax,name)
    ax=axes[0]
    for amp,col in zip([.017,.032,b,.054,a],[slate,slate,teal,slate,rust]):
        x,y,p,r=m.loop(amp)
        line(ax,np.array([x,y]).T,col,1.7 if col!=slate else .8)
    dot(ax,[0,0],gold,5)
    tag(ax,(-.014,.003),'core',ink,-10,0)
    ax.set(xlim=(-.081,.108),ylim=(-.079,.079))
    for i,(amp,num,col) in enumerate([(a,3,rust),(b,20,teal)]):
        ax=axes[i+1];x,y,p,r=m.loop(amp,M=384)
        assert abs(r-[2/3,np.sqrt(.4)][i])<2.e-8
        e=m.sample(x,y)
        assert e[1]<1.e-9
        print('Core',k,amp,r,'force',e[1])
        t=np.hstack([p[:-1]+2*pi*r*j for j in range(num)]+[[2*pi*r*num]])
        r1=np.r_[np.tile(x[:-1]+1,num),x[-1]+1];z=-np.r_[np.tile(y[:-1],num),y[-1]]
        # The azimuthal and meridian scales are identical. Draw a break only
        # in the lower strand at an actual crossing of projected segments.
        t=t+.47;h=.665;g=np.sqrt(1-h*h)
        q=np.c_[r1*cos(t),r1*h*sin(t)+z*g]
        depth=-g*r1*sin(t)+z*h
        ax.plot(*q.T,c=col,lw=[1.52,.48][i])
        if i==0:
            dv=np.diff(q,axis=0);count=len(dv)
            def wedge(u,v):return u[...,0]*v[...,1]-u[...,1]*v[...,0]
            overs=[]
            for j in range(count):
                ix=np.arange(j+2,min(count,count+j-1))
                if not len(ix):continue
                det=wedge(dv[j],dv[ix])
                ix=ix[abs(det)>1.e-13]
                det=wedge(dv[j],dv[ix])
                gap=q[ix]-q[j]
                u=wedge(gap,dv[ix])/det
                v=wedge(gap,dv[j])/det
                for ic in np.where((u>=0)&(v>=0)&(u<1)&(v<1))[0]:
                    l=ix[ic]
                    nearer=j if depth[j]+u[ic]*(depth[j+1]-depth[j])>depth[l]+v[ic]*(depth[l+1]-depth[l]) else l
                    overs.append(nearer)
            assert len(overs)==3,overs
            for j in overs:
                path=q[np.arange(j-10,j+12)%count]
                ax.plot(*path.T,color='white',lw=3.5,solid_capstyle='butt')
                ax.plot(*path.T,color=col,lw=1.52)

        ax.set(xlim=(-1.12,1.12),ylim=(-.855,.855))
        for j in range(num):
            if j<3:dot(ax,q[384*j],gold,4.3)
    save(f,'oneturn')
def spiral():
    f,axes=axgrid(2,2.65)
    t=np.linspace(-1.6,.54,150)
    for a,lab in zip(axes,['Spirals on the sheet','Along the axis']):
        plain(a);title(a,lab)
    for x in np.linspace(-.36,.36,9):
        y=.5+np.exp(t)*(-.5*cos(t)+.5*sin(t))
        z=-.5+np.exp(t)*(.5*sin(t)+.5*cos(t))
        axes[0].plot(x*np.exp(t)*.91+y*.41,z*.9-y*.4+x*np.exp(t)*.18,c=teal,lw=1.)
    line(axes[0],np.c_[y*.41,z*.9-y*.4],gold,2.2)
    line(axes[0],np.c_[[-.36*.91,.36*.91],[-.36*.18,.36*.18]],slate,1,ls='--')
    dot(axes[0],(0,0));line(axes[1],np.c_[y,z],gold,2.2);dot(axes[1],(0,0))
    dot(axes[1],(.5,-.5),rust);tag(axes[1],(.5,-.5),'axis',ink,0,11)
    for i in [41,119]:
        ar(axes[1],[y[i],z[i]],[y[i+5],z[i+5]],gold,1.2,10)
    save(f,'alignedone')
def ways():
    f,axes=axgrid(3,3.27,2)
    f.subplots_adjust(hspace=.04)
    for i,name in enumerate(['Along the level','Oblique crossing','Normal crossing']):
        a,b=axes[:,i];title(a,name)
        t=[0,.69,pi/2][i]
        for ax in [a,b]:plain(ax)
        def proj(x,y,z):return np.array([.88*x+.47*y,.91*z+.37*y-.20*x])
        def Q(t,z):return proj(t*cos(.0),t*0,t*0+z)
        a.add_patch(Polygon([Q(x,z) for x,z in [(-1,-.64),(1,-.64),(1,.64),(-1,.64)]],fc=wash,ec=slate,lw=.6))
        line(a,[Q(-1,0),Q(1,0)],rust,1.1)
        for x in [-.66,0,.66]:ar(a,Q(x,-.64),Q(x,.64),teal,1.05,8)
        ar(a,[0,0],proj(.8*cos(t),.8*sin(t),.8),gold,2.1,10)
        dot(a,(0,0),ink)
        a.set(xlim=(-1.47,1.47),ylim=(-.86,1.23))
        line(b,[(-1,0),(1,0)],rust,1.6)
        ar(b,[0,0],[.8*cos(t),.8*sin(t)],gold,2.2)
        dot(b,(0,0),ink)
        b.set(xlim=(-1.47,1.47),ylim=(-.21,1.03))
    save(f,'threeways')
def inner():
    f,axes=axgrid(2,2.83);f.subplots_adjust(wspace=.28,left=.023,right=.98,bottom=.19,top=.83)
    run=cylinder.solve(14,1)
    arclength=np.linspace(-.14,.14,121);t=np.linspace(-.08,.08,161)
    F=run(arclength,t)
    r=np.linalg.norm(F[...,:2],axis=-1)
    gap=np.rad2deg(F[...,6]-np.arccos(cylinder.profile(r)[2]))
    print('Cylinder exterior %.3g, interior %.3g degrees'%(abs(gap[t<=0]).max(),abs(gap[t>0]).max()))
    assert abs(gap[t<=0]).max()<1.e-7 and abs(gap[t>0]).max()>.4
    a,b=axes;plain(a);frame(b)
    title(a,'Fibers through the patch');title(b,'Change in inclination')
    def proj(R):
        x=R[...,0]-1;y=R[...,1];z=R[...,2]
        return np.stack([.91*x+.414*y,.90*z-.18*x+.396*y],axis=-1)
    for i in range(0,161,10):
        line(a,proj(F[i]),teal if i>80 else slate,1.17)
    line(a,proj(F[80]),gold,2.1)
    dot(a,proj(F[80,60]),ink,4.9)
    for i in [20,140]:
        dot(a,proj(F[i,60]),ink,3)
    a.set(xlim=(-.188,.188),ylim=(-.20,.20))
    b.axvspan(-.08,0,color=wash);b.axvline(0,color=slate,lw=.8)
    for i,col in zip([0,60,120],[rust,ink,teal]):b.plot(t,gap[:,i],lw=1.55,c=col,label='$u=%g$'%arclength[i])
    b.set(xlim=(-.08,.082),ylim=(-.04,.94),xticks=[-.08,-.04,0,.04,.08])
    b.set_xlabel('Transverse distance  $v$',color=ink,fontsize=9)
    b.set_ylabel('Degrees',color=ink,fontsize=9)
    b.legend(loc='upper left',fontsize=8.6,frameon=False)
    save(f,'insidescrew')
def incidence():
    f,axes=axgrid(3,2.15)
    for ax,b,lab in zip(axes,[-1,1,3],['Inward','Outward','Cubic outward']):
        plain(ax);title(ax,lab)
        v=np.linspace(-.93,.93,125)
        def xx(v):return -.67*np.sign(b)*v**(abs(b)+1)
        line(ax,np.c_[xx(v),v],rust,1.75)
        for y in [-.78,-.39,0,.39,.78]:
            ar(ax,[-1.1,y],[1.1,y],teal if y else gold,1 if y else 1.9,8)
            dot(ax,(xx(y),y),ink,3.5)
        for sg in [-1,1]:
            ar(ax,[xx(sg*.47),sg*.47],[xx(sg*.47),sg*.47+sg*.23],ink,.9,8)
        ax.set(xlim=(-1.22,1.22),ylim=(-1.02,1.02))
    save(f,'incidenceone')
def leave():
    f,axes=axgrid(2,2.73)
    f.subplots_adjust(left=.094,bottom=.19,top=.83,right=.98,wspace=.33)
    l,r=axes;frame(l);frame(r)
    title(l,'Departure from the plane');title(r,'Test near the mark')
    h=.024;x=np.linspace(.00002,2.18,901);s=x*h
    m=-1/(3*np.sqrt(2)*np.sin(pi/4+s))
    for j,col in zip([1,2],[rust,teal]):
        A=2*np.exp(-x**(-j))
        p=cumulative_trapezoid(A/m,s,initial=0)
        y=cumulative_trapezoid(np.sin(p)/m,s,initial=0)
        l.plot(x,1000*y,c=col,lw=1.7,label='$i=%d$'%j)
        u=np.linspace(1,16,200)
        r.plot(u,u**(j-1),lw=1.65,c=col)
    l.set(xlim=(0,2.18),ylim=(-.2,7.9));l.set_ylabel(r'$10^3$  offset',fontsize=9,color=ink);l.set_xlabel('$s/h$',fontsize=10)
    l.legend(loc='upper left',fontsize=9,frameon=False)
    r.set(xlim=(1,16),ylim=(0,17));r.set_xlabel('$h/s$',fontsize=10)
    r.set_ylabel(r'$-(s/h)\log(A/2)$',fontsize=9)
    save(f,'turnout')
if __name__=='__main__':wind();spiral();ways();inner();incidence();leave()


def graphs():
    f,(l,r)=axgrid(2,2.31)
    f.subplots_adjust(left=.073,right=.98,bottom=.212,top=.84,wspace=.34)
    frame(l);frame(r)
    title(l,'Where to take the readings')
    title(r,'Leading ratio at flat contact')
    for v in np.linspace(-1,1,15):
        l.plot([v,v],[0,1.03],c=teal,lw=.74,alpha=.41)
    l.axvline(0,ls='--',c=gold,lw=1.8)
    for i in [-1,1]:
        v=i*np.linspace(0,1,180)
        l.plot(v,v**6,c=rust,lw=2)
        l.text(i*.69,.56,'$B_{%s}$'%('+' if i>0 else '-'),c=rust,fontsize=12,ha='center')
    l.set(xlim=(-1.04,1.04),ylim=(-.028,1.05),yticks=[0,.5,1],xticks=[-1,-.5,0,.5,1])
    l.set_xlabel('label / end label',fontsize=9)
    l.set_ylabel('inclination excess / end value',fontsize=8.7)
    t=np.geomspace(.02,.50,130)
    for i,col in zip((2,3,4),(teal,ink,rust)):
        r.loglog(t,2*t**(i-3),lw=1.65,c=col)
        r.text(.035,3.0*(.035)**(i-3),r'$\alpha=%d$'%i,color=col,fontsize=10)
    r.set(xlim=(.02,.5),ylim=(.024,180))
    r.set_xticks([.02,.05,.1,.2,.5],['0.02','0.05','0.1','0.2','0.5'])
    r.set_ylabel(r'$2t^{\alpha-3}$',fontsize=10)
    r.set_xlabel(r'$t=|v|$',fontsize=9)
    save(f,'twographs')
if __name__=='__main__':graphs()
