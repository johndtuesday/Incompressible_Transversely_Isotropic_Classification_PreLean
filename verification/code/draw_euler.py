"""Two exact helical bands and a numerical patch of a pressure sheet."""
from draw_fibers import *
from scipy.integrate import solve_ivp
def graph(a):
    for sp in ('right','top'):a.spines[sp].set_visible(False)
    for sp in ('bottom','left'):a.spines[sp].set_color(slate)
    a.tick_params(colors=ink,labelsize=9,length=2)
    a.grid(alpha=.24,lw=.5)
def view(x,y,z):
    return np.array([.903*x+.43*y, .937*z+.35*(.903*y-.43*x)])
f=plt.figure(figsize=(7.3,2.8))
a=f.add_axes([.0,.01,.41,.89]);plain(a);title(a,'Helical bands')
angle=np.arange(301)*np.pi/150
u=np.linspace(-3.2,3.2,340)
for j,(beta,eps) in enumerate([(0,3),(55*np.pi/180,6)]):
    def tube(t,r,h):
        return view(cos(beta)*t-sin(beta)*r*cos(h),sin(beta)*t+cos(beta)*r*cos(h),r*sin(h)+3.38*j)
    for e in [-3.2,3.2]:a.plot(*tube(e,1,angle),c=slate,lw=.65)
    for h in [0,np.pi/2,np.pi,3*np.pi/2]:a.plot(*tube(u,1,h),c=slate,lw=.5,ls=':')
    a.plot(*tube(u,0.,0.),c=ink,lw=.9,ls='--')
    ax=f.add_axes([.418,.055+.435*j,.147,.38]);plain(ax)
    ax.plot(cos(angle),sin(angle),c=slate,lw=.8)
    dot(ax,[0,0])
    for idx,r in enumerate([.32,.6,.84]):
        col=[ink,gold,teal][idx]
        phi=eps*np.exp(-r*r/(1-r*r))*(u-u[0])+2*idx
        a.plot(*tube(u,r,phi),lw=1.48 if idx==1 else .83,c=col)
        arc_end=np.linspace(phi[0],min(phi[-1],phi[0]+2*np.pi),350)
        ax.plot(r*cos(arc_end),r*sin(arc_end),c=col,lw=1.15)
        dot(ax,[r*cos(2*idx),r*sin(2*idx)],col,3.4)
    tag(ax,[1,0],r'$\epsilon='+str(eps)+'$',dx=15,dy=0)
a=f.add_axes([.692,.18,.276,.67]);graph(a);title(a,'Inclination')
r=np.linspace(0,1,400,endpoint=False)
for eps,c in [(3,teal),(6,rust)]:
    v=180/np.pi*np.arctan(eps*r*np.exp(-r*r/(1-r*r)))
    a.plot(np.r_[r,1],np.r_[v,0],color=c,lw=1.55)
    tag(a,[.47,v.max()],r'$\epsilon='+str(eps)+'$',c,dy=8 if eps==6 else -11)
a.set(xlim=(0,1),ylim=(0,80),xticks=[0,.5,1],yticks=np.arange(0,81,20),yticklabels=[r'$%d^\circ$'%h for h in range(0,81,20)],xlabel=r'$r/R$')
save(f,'bands')
def ode(s,u):
    k,q,m=u[:3];X,Y,n=u[3:12].reshape(3,3)
    return np.r_[k*q,-k*k/4-(1-2*m)*(m-1.25),(1-2*m)*q,k*n,m*n,-k*X-m*Y,X]
def arc(L):
    z=solve_ivp(ode,[0,L],np.r_[1.,0.,0.,np.eye(3).ravel(),np.zeros(3)],rtol=2e-12,atol=2e-14,method='DOP853',t_eval=np.linspace(0,L,201))
    assert z.success
    return z.t,z.y
s1,y1=arc(-1.56);s2,y2=arc(1.56)
s=np.r_[s1[:0:-1],s2];y=np.c_[y1[:,:0:-1],y2]
k,q,m=y[:3];assert max(abs(k*k*(m-.5)+.5))<1e-10
# Rotate the coordinates into the basis (1,1,0)/sqrt(2), (0,0,-1), (-1,1,0)/sqrt(2).
x0,y0,z0=y[-3:];x=(x0+y0)/np.sqrt(2);v=-z0;z=(y0-x0)/np.sqrt(2)
def sheet(h,indices=slice(None)):
    u=x[indices]*cos(h)-v[indices]*sin(h)
    w=x[indices]*sin(h)+v[indices]*cos(h)
    return np.array([u-.5*w,z[indices]+h+.21*w])
f=plt.figure(figsize=(7.2,3.04))
a=f.add_axes([.035,.02,.47,.88]);plain(a);title(a,'Screw copies')
a.plot([0,0],[-2.16,2.16],ls='--',c=ink,lw=.93)
h=np.linspace(-.76,.76,200)
for ix in range(0,len(s),40):
    if ix!=200:a.plot(*sheet(h,ix),c=slate,lw=.84)
for h0 in np.linspace(-.76,.76,9):
    if abs(h0)>1e-5:a.plot(*sheet(h0),c=teal,lw=1.02)
a.plot(*sheet(0),c=gold,lw=2.4);dot(a,[0,0],ink,5.6)
tag(a,[0,2.12],'axis',dx=17)
a=f.add_axes([.56,.17,.417,.69]);graph(a);title(a,'Along the marked fiber')
a.plot(s,k,c=teal,lw=1.72);a.plot(s,m,c=rust,lw=1.72)
a.set(xlabel='Arc length from the mark',xlim=(-1.61,1.61),ylim=(-.075,2.15),xticks=[-1.5,-.75,0,.75,1.5])
for h,t,c in [(1,r'curvature $k$',teal),(0,r'torsion $m$',rust)]:
    dot(a,[0,h],c);tag(a,[0,h],t,c,dy=15)
save(f,'turn')
print('Screw arc, maximum drift in delta', max(abs(k*k*(m-.5)+.5)))

from matplotlib.patches import Wedge
fig,axes=plt.subplots(1,3,figsize=(7.3,2.67))
fig.subplots_adjust(left=.015,right=.99,top=.85,bottom=.125,wspace=.2)
for a,gamma in zip(axes,[60,90,120]):
    plain(a)
    angle=gamma*np.pi/180
    twist=1+1/np.tan(angle)
    a.add_patch(Wedge((0,0),1.,0,360,fc='#deedef',ec='none'))
    for h in [0,180]:
        a.add_patch(Wedge((0,0),1,h-gamma/2,h+gamma/2,fc='#f9e1b0',ec='none'))
    for h in [-angle/2,angle/2]:
        d=np.array([-1.,1.])
        a.plot(d*cos(h),d*sin(h),lw=1.24,c=ink)
    theta=np.linspace(-angle/2,angle/2,101)
    a.plot(.54*cos(theta),.54*sin(theta),lw=1.2,c=gold)
    a.plot(cos(np.linspace(0,2*np.pi,360)),sin(np.linspace(0,2*np.pi,360)),lw=.69,c=slate)
    dot(a,[0,0])
    a.text(.29,0,r'$\gamma$',ha='center',va='center',c=ink,fontsize=14)
    a.text(.78,0,'+',ha='center',va='center',c=gold,fontsize=13)
    a.text(0,.77,r'$-$',ha='center',va='center',c=teal,fontsize=14)
    title(a,r'$\gamma=%d^\circ$'%gamma)
    a.text(0,-1.22,r'$t_0/a=%.3f$'%twist,ha='center',va='center',color=ink,fontsize=11.8)
    assert np.isclose(np.cos(angle),-(1-twist)/np.hypot(1-twist,1))
save(fig,'saddle')
