"""Exact constructions for the beginning of Part V and the similarity examples."""
from draw_fibers import *
def title(a,t):
    b=a.get_position(original=True)
    a.figure.text((b.x0+b.x1)/2, b.y1+.018,t,ha='center',va='bottom',color=ink,fontsize=10.4,fontweight='bold')

def proj(x,y,z):
    return np.array([.92*x+.40*y, .92*z+.37*(.92*y-.40*x)])
def stroke(a,x,y,z,c=teal,lw=1):
    a.plot(*proj(x,y,z),color=c,lw=lw)
def outline(a,q,c=slate):
    a.add_patch(Polygon(q.T,closed=True,ec=c,lw=.65,fc=wash,zorder=-2))
f,ax=plt.subplots(1,3,figsize=(7.2,2.46))
f.subplots_adjust(wspace=.15,left=0,right=.995,bottom=.015,top=.85)
for a,t in zip(ax,['Parallel rows','Rays from a line','Rays from a point']):
    plain(a);title(a,t)
a=ax[0]
for y in [-.75,0,.75]:
    z=np.array([0,1.55])
    for x in [-.8,-.4,0,.4,.8]:
        stroke(a,x+.32*y*z,y+0*z,z,gold if y==0 and x==0 else teal,2 if y==x==0 else 1)
    stroke(a,np.array([-.8,.8]),np.array([y,y]),np.zeros(2),slate,.68)
a=ax[1]
zs=np.linspace(-.64,.64,3)
a.plot(*proj(np.zeros(2),np.zeros(2),np.array([-.75,.78])),color=ink,lw=1.25,ls='--')
t=np.linspace(-.29,.97,7)
for z in zs:
    dot(a,proj(0,0,z),ink,3.2)
    for angle in t:
        r=np.array([.39,1.36])
        pt=proj(r*cos(angle),r*sin(angle),z+0*r)
        a.plot(*np.array([proj(0,0,z),pt[:,0]]).T,c=slate,lw=.48,ls=':')
        a.plot(*pt,color=gold if angle==t[3] else teal,lw=1.65 if angle==t[3] else .9)
    tt=np.linspace(t[0],t[-1],51)
    stroke(a,1.36*cos(tt),1.36*sin(tt),tt*0+z,slate,.6)
a=ax[2]
for v in np.linspace(.04,.94,4):
    for angle in t:
        r=np.array([.50,1.52])
        pt=proj(r*cos(v)*cos(angle),r*cos(v)*sin(angle),r*sin(v))
        a.plot(*np.array([proj(0,0,0),pt[:,0]]).T,c=slate,lw=.48,ls=':')
        a.plot(*pt,color=gold if angle==t[3] else teal,lw=1.65 if angle==t[3] else .9)
    stroke(a,1.52*cos(v)*cos(tt),1.52*cos(v)*sin(tt),0*tt+1.52*sin(v),slate,.6)
dot(a,proj(0,0,0))
save(f,'straightlist')

f,ax=plt.subplots(1,3,figsize=(7.25,2.53))
f.subplots_adjust(wspace=.17,left=.01,right=.99,bottom=.06,top=.84)
for a,t in zip(ax,['Chords in the cut','Slopes along the chords','Fibers through the cut']):
    plain(a);title(a,t)
ss=np.linspace(-.81,.81,7)
r=np.linspace(-.46,.46,2)
for j in [0,1]:
    a=ax[j]
    for s in ss:
        g=s*s
        def x(y):return s+y*g
        c=gold if abs(s-.54)<1.e-5 else teal
        a.plot(x(r),r,color=c if not j else slate,lw=1.7 if c==gold else .9)
        dot(a,[s,0],c,3.5)
        if j:
            for t in [-.36,.0,.36]:
                a.add_patch(FancyArrowPatch((x(t),t),(x(t)+.29*s**3/3,t+.29*s),
                             arrowstyle='-|>',mutation_scale=7,color=c,lw=1.1))
    a.axhline(0,xmin=.05,xmax=.95,lw=.65,c=ink,zorder=-2)
    a.set(xlim=(-1.16,1.16),ylim=(-.81,.81))
    if not j:
        tag(a,[.54,0],'$s$',gold,dx=-6,dy=6)
        axesmark(a,-1.08,-.69,.24,h=r'\xi',v=r'\eta')
a=ax[2]
for s in ss:
    c=gold if abs(s-.54)<1.e-5 else teal
    for y in np.linspace(-.46,.46,5):
        z=np.array([0,1.28])
        x=s+s*s*y+z*s**3/3
        stroke(a,x,y+s*z,z,c,1.45 if c==gold else .84)
    for h in [0,1.28]:
        stroke(a,s+s*s*r+h*s**3/3,r+s*h,h+0*r,slate if c==teal else gold,.72)
save(f,'chordconstruction')

# The planes swept out by the same chord at increasing height.
f,ax=plt.subplots(1,2,figsize=(7.25,2.84))
f.subplots_adjust(wspace=.13,left=.01,right=.99,top=.84,bottom=.03)
# Use a shallower rise and a view along the rows to separate the five strips.
def proj(x,y,z):
    return np.array([.96*x+.28*y,.88*z+.475*(.96*y-.28*x)])
for a,k in zip(ax,[1,2]):
    plain(a);title(a,['A common center','No common center'][k-1])
    for s in np.linspace(-.45,.45,5):
        d=2*s if k==1 else s*s
        V=s*s if k==1 else s**3/3
        c=gold if s==0 else teal
        Y=np.array([-.087,.087,.087,-.087])
        Z=np.array([0,0,.48,.48])
        outline(a,proj(s+d*Y+V*Z,Y+Z*s,Z))
        for y in np.linspace(-.087,.087,4):
            z=np.array([0,.48])
            stroke(a,s+d*y+V*z,y+s*z,z,c,1.05)
        yy=np.array([-.087,.087])
        stroke(a,s+d*yy,yy,yy*0,c,1.23)
        if k==1:
            yy=np.array([-.5,-.087])
            a.plot(*proj(s+d*yy,yy,yy*0),lw=.75,c=ink,ls=':')
    if k==1:
        dot(a,proj(0,-.5,0),ink);tag(a,proj(0,-.5,0),'$C$',dx=-5,dy=-8)
    a.margins(.05,.10)
save(f,'twocounts')

# Horizontal cuts of V=(-eta,xi). The same four labels are emphasized.
f,ax=plt.subplots(1,3,figsize=(7.25,1.91))
f.subplots_adjust(left=.01,right=.99,top=.88,bottom=.02,wspace=.075)
for a,z in zip(ax,[0,.5,1]):
    plain(a);title(a,[r'$z=0$',r'$z=1/2$',r'$z=1$'][int(2*z)])
    a.set(xlim=(-1.04,1.04),ylim=(-1.08,1.08))
    def turn(x,y):return np.array([x-z*y,y+z*x])
    c=np.array([-.5,.5,.5,-.5])
    d=np.array([-.5,-.5,.5,.5])
    a.plot([-.5,.5,.5,-.5,-.5],[-.5,-.5,.5,.5,-.5],lw=.8,ls='--',color=slate)
    outline(a,turn(c,d))
    w=np.array([-.50,.50])
    for v in np.linspace(-.5,.5,5):
        a.plot(*turn(w,w*0+v),c=teal,lw=.9)
        a.plot(*turn(w*0+v,w),c=teal,lw=.9)
    a.plot(*turn(w,w*0-.5),c=gold,lw=2)
    for i,q in enumerate(turn(c,d).T):dot(a,q,gold if i in [0,1] else ink)
save(f,'areacuts')
# Offset patches in Euclidean space, with the same spherical and cylindrical directions.
f,ax=plt.subplots(1,2,figsize=(7.25,2.25))
f.subplots_adjust(left=.025,right=.97,bottom=.07,top=.84,wspace=.10)
for j,a in enumerate(ax):
    plain(a)
    title(a,'One changing side' if j==0 else 'Two changing sides')
    def project(t,h,r):
        t,h,r=np.broadcast_arrays(t,h,r)
        if j:x,y,z=r*cos(t)*cos(h),r*sin(t)*cos(h),r*sin(h)
        else:x,y,z=r*cos(t),r*sin(t),h
        return np.array([.88*x-.48*y, .90*z+.42*(.48*x+.88*y)])
    t=np.linspace(-.43,.43,25);h=np.linspace(-.25,.25,15)
    for v in [t[0],t[-1]]:
        for w in [h[0],h[-1]]:
            a.plot(*project(v,w,np.array([1,1.86])),c=slate,lw=1.08,ls='--')
    for r in [1,1.86]:
        for v in t[::6]:
            a.plot(*project(v,h,r),c=teal,lw=1.1)
        for w in np.linspace(-.25,.25,4):
            a.plot(*project(t,w,r),c=ink,lw=.8)
        a.plot(*project(t,-.25,r),c=gold,lw=2.1)
        dot(a,project(t[-1],-.25,r))
    a.margins(.05,.095)
save(f,'offsetareas')
