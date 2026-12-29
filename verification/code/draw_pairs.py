"""Vector figures for the two-comparison theorem. Units and labels agree across each panel."""
from draw_fibers import *
from scipy.integrate import solve_ivp,cumulative_trapezoid
def frame(ax):
    ax.spines[['top','right']].set_visible(False)
    for s in ax.spines.values():s.set_color(slate)
    ax.tick_params(color=slate,labelcolor=ink,labelsize=8.7,length=3)
def integrate(fun,y,t):
    result=solve_ivp(fun,[t[0],t[-1]],np.atleast_1d(y),t_eval=t,rtol=1e-11,atol=1e-13,method='DOP853')
    assert result.success and len(result.t)==len(t)
    return result.y
def planes():
    f,axes=plt.subplots(1,2,figsize=(7.3,2.42))
    f.subplots_adjust(left=.066,right=.967,bottom=.15,top=.83,wspace=.28)
    def angle(x):return .5*np.arcsin(.9*x)
    for j,ax in enumerate(axes):
        frame(ax);ax.set_aspect('equal');ax.set(xlim=(-1.01,1.01),ylim=(-.61,.61),xticks=[-1,-.5,0,.5,1],yticks=[-.5,0,.5])
        ax.text(1.036,-.63,'$x$',c=ink);ax.text(-1.082,.64,'$y$',c=ink)
        ax.axvline(0,c=slate,lw=1,ls=(0,(2,2)))
        if j==0:
            x=np.linspace(-1,1,321)
            q=cumulative_trapezoid(np.tan(angle(x)),x,initial=0)
            q-=q[160]
            base=[(x,q+i*.23) for i in range(-3,3)]
        else:
            def ode(y,x):return np.tan(angle(np.clip(x,-1.08,1.08)))
            t=np.linspace(0,.61,81);xx=np.arange(-4,5)*.235
            X=np.hstack((integrate(ode,xx,-t)[:,::-1],integrate(ode,xx,t)[:,1:]))
            base=[(x,np.r_[-t[::-1],t[1:]]) for x in X]
        for i,(u,v) in enumerate(base):
            center=i==3+j
            ax.plot(u,v,c=gold if center else teal,lw=2 if center else 1.08,zorder=4)
            coords=np.array([u,v])
            for b in [-.4,.4]:
                k=np.argmin(abs(coords[j]-b))
                p=coords[:,k]
                if abs(p[0])>.93 or abs(p[1])>.54:continue
                a=angle(p[0]);N=np.array([cos(a),sin(a)])[::(1-2*j)]
                assert abs(N[0]*N[1]-.45*p[0])<1e-12
                ax.annotate('',p+.057*N,p-.057*N,arrowprops=dict(arrowstyle='-|>',color=gold if center else teal,lw=.9,mutation_scale=10,shrinkA=0,shrinkB=0),zorder=8)
        dot(ax,(0,0),gold,5.7)
        title(ax,['Normal at the middle plane','Tangent at the middle plane'][j])
    save(f,'pairplanes')
def arrow(ax,x,y,c=ink,lw=1.45):
    ax.add_patch(FancyArrowPatch(x,y,arrowstyle='-|>',mutation_scale=11,lw=lw,color=c,shrinkA=0,shrinkB=0,zorder=7))
def sheets():
    f,axes=plt.subplots(1,3,figsize=(7.4,2.3))
    f.subplots_adjust(left=.012,right=.995,bottom=.025,top=.84,wspace=.055)
    for i,ax in enumerate(axes):
        plain(ax);title(ax,['Radial sheets   $k=0$','Turning sheets   $k=0.8$','At the gold mark'][i])
        if i<2:
            k=.8*i; ax.set(xlim=(-1.68,1.68),ylim=(-1.65,1.65))
            ax.add_patch(Circle((0,0),1,fc='none',ec=slate,ls=(0,(3,2)),lw=.95))
            r=np.geomspace(.22,1.62,100)
            for j in reversed(range(10)):
                eta=2*pi*j/10; a=eta+k*np.log(r)
                col=teal if j else gold
                ax.plot(r*cos(a),r*sin(a),color=col,lw=1.05 if j else 2.2)
                dot(ax,(cos(eta),sin(eta)),col,3.9 if j else 5.8)
            dot(ax,(0,0),ink,4);tag(ax,(1,0),'$P$',gold,dx=1 if i else 3,dy=-12)
        else:
            k=.8;t=np.array([1.,k])/np.sqrt(1+k*k);n=np.array([-t[1],t[0]])
            v,s=.68,.48; a=v*t;b=s*n
            ax.set(xlim=(-.54,.73),ylim=(-.21,1.02))
            r=np.linspace(.78,1.52,70);phi=k*np.log(r)
            ax.plot(r*cos(phi)-1,r*sin(phi),color=gold,lw=1.8)
            ax.plot(*np.stack((a,a+b,b)).T,c=slate,ls=(0,(3,2)),lw=.92)
            for p in (a,b):arrow(ax,(0,0),p,teal)
            arrow(ax,(0,0),a+b,ink,1.9)
            ax.plot(*np.stack((.053*t,.053*(t+n),.053*n)).T,color=slate,lw=.6)
            dot(ax,(0,0),gold,5.6)
            tag(ax,(0,0),'$P$',gold,10,-7);tag(ax,a,'$v$',teal,9,0);tag(ax,b,'$s$',teal,-10,1);tag(ax,a+b,'$N_h$',ink,3,11)
            assert abs(np.dot(a,b))<1e-12
    save(f,'pairsheets')
def rise():
    f,axes=plt.subplots(1,2,figsize=(7.35,2.41))
    f.subplots_adjust(left=.078,right=.958,bottom=.139,top=.842,wspace=.24)
    for ax,j,B in zip(axes,[1,2],[.8,4.]):
        frame(ax);title(ax,['Odd departure   $j=1$','Even departure   $j=2$'][j-1])
        def values(s):
            b=1-2*(j+1)*s*s;w=B*s**j*b**(-j/2);v=np.sqrt(1-s*s-w*w)
            return b,w,v
        def rhs(r,X):
            s=X[0];b,w,v=values(s)
            return [-s*b/((j+1)*(1-2*s*s)*r),w/v]
        ax.set(xlim=(1,2.38),ylim=(-.20,.25),xticks=[1,1.25,1.5,1.75,2],yticks=[-.2,-.1,0,.1,.2])
        ax.text(2.34,-.237,'$r$',color=ink);ax.text(.944,.26,'$z$',color=ink)
        t=np.linspace(1,2,81)
        for a in [-.22,.22,0]:
            s,z=integrate(rhs,[a,0],t);b,w,v=values(s)
            flux=t*s*w
            assert (abs(flux-flux[0])).max()<1e-9
            assert np.max(abs((z[2:]-z[:-2])/(t[2:]-t[:-2])-(w/v)[1:-1]))<3.e-5
            col=teal if a>0 else (rust if a<0 else gold)
            ax.plot(t,z,lw=1.85,c=col,ls=(0,(4,2)) if a<0 else '-',zorder=5 if a<0 else 4)
            if j==2 and a<0:zz=z.copy()
            if j==2 and a>0:assert abs(zz-z).max()<1e-12
            if j==2 and a<0:continue
            lab=(r'$\pm0.22$' if j==2 else ('$+0.22$' if a>0 else '$-0.22$')) if a else '$0$'
            ax.text(2.035,z[-1],lab,ha='left',va='center',c=col if j!=2 or not a else ink,size=10)
        dot(ax,(1,0),gold,4.5)
    save(f,'pairrise')
def cones():
    f,axes=plt.subplots(1,3,figsize=(7.25,2.42))
    f.subplots_adjust(left=.008,right=.994,top=.84,bottom=.016,wspace=.07)
    for ax,M in zip(axes,[-1.5,-1,0]):
        plain(ax);title(ax,'$M='+str(M)+'$'+('   (uniform)' if not M else ''))
        ax.set(xlim=(-.14,1.57),ylim=(-.76,.76))
        def ode(t,X):
            b,r=X
            return [(M+1-3*sin(b)**2+np.tan(t)*sin(b)*cos(b))/cos(2*b),r*np.tan(b)]
        t=np.linspace(0,.54,102)
        b,r=integrate(ode,[0,1],t); assert abs(b).max()<pi/4
        x,y=r*cos(t),r*sin(t)
        if M==-1:assert abs(r-1).max()<1.e-10
        if M==0:assert abs(x-1).max()<1.e-10
        for scale in [.4,.6,.8,1,1.2,1.4]:
            ax.plot(scale*np.r_[x[::-1],x[1:]],scale*np.r_[y[::-1],-y[1:]],color=gold if scale==1 else teal,lw=2 if scale==1 else 1.1)
        for a in [-.4,.4]:ax.plot([0,1.52],[0,1.52*np.tan(a)],color=slate,ls=(0,(3,2)),lw=.9)
        ax.plot([0,0],[-.69,.69],c=ink,lw=.95);ax.plot([0,1.5],[0,0],c=slate,lw=.72)
        dot(ax,(0,0),ink,3.9);dot(ax,(1,0),gold,5.4);arrow(ax,(1,.135),(1,-.135),ink,1.05)
        tag(ax,(0,0),'$O$',ink,-9,-7)
    save(f,'paircones')
if __name__=='__main__':
    planes();sheets();rise();cones()
    print('Plane traction, spiral sheet, height integrals and meridian controls passed.')
