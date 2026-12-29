"""Direct constructions of every type with three generators in Section 37."""
from draw_fibers import *
def stacks():
    f=plt.figure(figsize=(7.3,3.14))
    for j in range(2):
        ax=f.add_axes([.505*j+.004,.055,.485,.845]);plain(ax)
        s=np.arange(5)
        xx=2+s*2 if not j else 2*1.5**s
        t=np.deg2rad(-35+25*s)
        if j: assert np.allclose(np.diff(np.log(xx)),np.log(1.5))
        else: assert np.allclose(np.diff(xx),2)
        def proj(x,y,z):
            # Oblique projection, x displayed horizontally at true relative spacing.
            return np.array([x+.56*y,z+.46*y])
        for x,angle in zip(xx[::-1],t[::-1]):
            a=.72;b=1.7
            y=np.array([-a,a,a,-a]);z=np.array([-b,-b,b,b])
            ax.fill(*proj(x,y,z),ec='#8fa7b2',fc='#eaf3f4',lw=.77)
            v=np.array([-sin(angle),cos(angle)])
            w=np.array([cos(angle),sin(angle)])
            for d in [-.8,-.4,0,.4,.8]:
                base=d*w
                lo,hi=-100,100
                for k,B in enumerate([a,b]):
                    if abs(v[k])<1e-9:continue
                    l,h=sorted([(-B-base[k])/v[k],(B-base[k])/v[k]])
                    lo,hi=max(lo,l),min(hi,h)
                if hi<=lo:continue
                pts=base[:,None]+np.outer(v,[lo,hi])
                assert np.max(np.abs(pts)-np.array([[a],[b]]))<1e-9
                ax.plot(*proj(x,*pts),c=gold if d==0 else teal,lw=1.85 if d==0 else 1)
            dot(ax,proj(x,0,0),gold,3.8)
            ax.plot([x,x],[-2.27,-2.55],color=ink,lw=.88)
        ax.plot([1.12,10.75],[-2.41]*2,c=ink,lw=.7)
        for x,label in ([(2,'2'),(3,'3'),(4.5,'4.5'),(6.75,'6.75'),(10.125,'10.125')] if j else [(2,'2'),(4,'4'),(6,'6'),(8,'8'),(10,'10')]):
            ax.text(x,-2.75,label,ha='center',va='top',size=8.8,c=ink)
        ax.text(11.04,-2.46,'$x$',c=ink,ha='left',va='center',size=11)
        ax.set(xlim=(.95,11.45),ylim=(-3.35,2.29))
        title(ax,['Equal steps in distance','Equal steps in log distance'][j])
        f.text(.248+.505*j,.088,[r'$x\ \mapsto\ x+2$',r'$x\ \mapsto\ 1.5\,x$'][j],
               size=10.5,color=ink,ha='center')
    save(f,'turnstacks')
def axial():
    f=plt.figure(figsize=(7.33,2.92))
    for j in range(3):
        ax=f.add_axes([.333*j+.002,.01,.325,.887]);plain(ax)
        title(ax,['Constant angle to a radius','Circles','Constant angle to a circle'][j])
        ax.set(xlim=(-2.44,2.44),ylim=(-2.66,2.66))
        if j==0:
            u=np.linspace(-1.93,0,100)
            for k in range(11):
                w=u+2*pi*k/11
                R=2.06*np.exp(u)
                X,Y=R*cos(w),R*sin(w)
                ax.plot(X,Y,c=gold if k==2 else teal,lw=2.15 if k==2 else 1.1)
                if k==2:
                    i=74
                    e=np.array([cos(w[i]),sin(w[i])])
                    ax.plot(*np.outer(e,[0,2.24]),c=slate,lw=.85,ls='--')
                    point=np.array([X[i],Y[i]])
                    tan=np.array([e[0]-e[1],e[1]+e[0]])/np.sqrt(2)
                    ax.plot(*(point[:,None]+np.outer(tan,[-.55,.72])),c=ink,lw=1)
                    dot(ax,point,gold,4.9)
                    alpha=np.linspace(w[i],w[i]+pi/4,18)
                    ax.plot(*(point[:,None]+.36*np.array([cos(alpha),sin(alpha)])),color=ink,lw=.77)
            dot(ax,(0,0),ink,3.3)
            ax.text(0,-2.46,r'$b_0/a=1$',ha='center',size=10.4,c=ink)
        elif j==1:
            t=np.linspace(0,2*pi,120)
            for k,r in enumerate([.43,.84,1.25,1.66,2.07]):
                ax.plot(r*cos(t),r*sin(t),c=gold if k==2 else teal,lw=2.1 if k==2 else 1.12)
            dot(ax,(0,0),ink,3.3)
            ax.text(0,-2.46,r'$a=d=0$',ha='center',size=10.4,c=ink)
        else:
            u=np.linspace(0,2*pi,180)
            ax.plot([0,0],[-2.04,2.11],ls='-.',c=slate,lw=.84)
            for r,C in [(1.,gold),(2.,teal)]:
                t=u-.65
                x,y,z=r*cos(t),r*sin(t),.22*r*u-1.22
                assert np.isclose(z[-1]-z[0],.22*2*pi*r)
                v=lambda y,z:.344*y+np.sqrt(1-.344**2)*z
                for level in (z[0],z[-1]):
                    ax.plot(x,v(y,level),c=slate,lw=.77,ls=(0,(2,2)))
                ax.plot(x,v(y,z),c=C,lw=1.9)
                dot(ax,[x[0],v(y[0],z[0])],C,5.6)
                ax.plot([x[0],x[0]],[v(y[0],z[0]),v(y[-1],z[-1])],c=C,ls=':',lw=1.1)
            ax.text(0,-2.46,r'$d/b_0=0.22$',ha='center',size=10.4,c=ink)
    save(f,'threeaxis')
if __name__=='__main__':stacks();axial()
