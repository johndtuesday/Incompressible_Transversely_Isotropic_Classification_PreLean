"""Finite cuts in two ray fields and a screw. No arclength matching."""
from draw_fibers import *
def roundcuts():
    f,axes=plt.subplots(1,3,figsize=(7.15,2.40))
    f.subplots_adjust(left=.01,right=.99,bottom=.06,top=.82,wspace=.12)
    t=np.linspace(0,2*np.pi,401)
    for i,ax in enumerate(axes):
        plain(ax)
        ax.set(xlim=(-2.46,2.46),ylim=(-2.42,2.42))
        title(ax,['First cut,  $x=1$','Point rays,  $x=2$','Cylindrical rays,  $x=2$'][i])
        a,b=[(1,1),(2,2),(2,1)][i]
        ax.fill(a*cos(t),b*sin(t),fc='#e5f1f0',ec=ink,lw=1.05)
        for j,c in enumerate([gold,teal]):
            v=np.eye(2)[j]*[a,b]
            ax.plot(*np.outer([-1,1],v).T,lw=2.1,c=c)
            for k in [-1,1]:dot(ax,k*v,c,5.6)
        dot(ax,[0,0],ink,4)
        ax.text(a+.16,0,'$y$',va='center',color=gold,size=11)
        ax.text(0,b+.13,'$z$',ha='center',color=teal,size=11)
    save(f,'roundcuts')
def screw():
    f=plt.figure(figsize=(7.25,3.02))
    a=f.add_axes([.00,.025,.55,.90]);plain(a)
    r,h,R=1.4,.8,.42
    b=np.hypot(r,h)
    def pos(t,u,v):
        X=r+u;Y=-h*v/b
        return np.array([X*cos(t)-Y*sin(t),X*sin(t)+Y*cos(t),h*t+r*v/b])
    def proj(P):
        x,y,z=P
        return np.array([-.91*x+np.sqrt(1-.91**2)*y,.942*z-np.sqrt(1-.942**2)*(np.sqrt(1-.91**2)*x+.91*y)])
    T=2.65
    t=np.linspace(0,T,261)
    ang=np.linspace(0,np.pi*2,181)
    x,y=R*cos(ang),R*sin(ang)
    a.plot(*proj(np.array([[0,0],[0,0],[-.64,T*h+.71]])),ls='-.',c=slate,lw=.85)
    a.plot(*proj(pos(t,0,0)),lw=2.35,c=gold)
    for u,v,c in [(R,0,teal),(-R,0,rust),(0,R,ink),(0,-R,ink)]:
        P=pos(t,u,v)
        assert np.max(abs(np.linalg.norm(P-pos(t,0,0),axis=0)-R))<1e-12
        a.plot(*proj(P),lw=1.4 if u else .9,c=c)
    for j,s in enumerate([0,T]):
        rim=pos(s,x,y)
        center=pos(s,0,0)
        tangent=np.array([-r*sin(s),r*cos(s),h])
        assert np.max(abs(tangent@(rim-center[:,None])))<1e-13
        a.fill(*proj(rim),fc='#e4eeed',ec=ink,lw=.9,alpha=.95,zorder=5)
        ax=f.add_axes([.56+j*.225,.18,.21,.59]);plain(ax)
        ax.set(xlim=(-.49,.49),ylim=(-.49,.49))
        title(ax,['First cut','Second cut'][j])
        ax.fill(x,y,fc='#e4eeed',ec=ink,lw=1)
        for u,v in [(R,0),(0,R)]:
            a.plot(*proj(np.stack([pos(s,u,v),pos(s,-u,-v)]).T),c=slate,lw=.85,zorder=6)
            ax.plot([-u,u],[-v,v],c=slate,lw=.9)
        for u,v,c in [(0,0,gold),(R,0,teal),(-R,0,rust),(0,R,ink),(0,-R,ink)]:
            dot(a,proj(pos(s,u,v)),c,5.5 if u or v else 6)
            dot(ax,(u,v),c,6 if u or v else 7)
    a.margins(.095)
    f.text(.775,.145,'Views along the central tangent',ha='center',color=ink,size=9.4)
    save(f,'screwcaps')
if __name__=='__main__':roundcuts();screw()
