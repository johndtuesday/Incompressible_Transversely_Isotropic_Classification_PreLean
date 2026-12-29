"""Single material grid for the overview, configurations and plane drawings."""
import numpy as np
from numpy import cos,sin,pi
def cyl(r,theta,z):return np.array([r*np.cos(theta),r*np.sin(theta),z])
def sphere(r,theta,phi):return np.array([r*np.sin(phi)*np.cos(theta),r*np.sin(phi)*np.sin(theta),r*np.cos(phi)])
D={
'F0':(lambda t,u,v:cyl(t,u,v),lambda t,u,v:cyl(1.22*t,u,v/1.22**2),(1.05,1.55),(-.60,.60),(-.55,.55),(1.3,.06,0),'cylindrical layers','tangent to the shell'),
'F1':(lambda t,u,v:np.array([t,u,v]),lambda t,u,v:cyl(np.sqrt(2*t+2.1),u+.15,v+.18*u),(-.35,.35),(-.60,.60),(-.55,.55),(0,.06,0),'plane layers','cylindrical layers'),
'F2':(lambda t,u,v:cyl(t,u,v),lambda t,u,v:np.array([t*t/2,u,v+.25*u]),(1.05,1.55),(-.60,.60),(-.55,.55),(1.3,.06,0),'cylindrical layers','plane layers'),
'F3':(lambda t,u,v:cyl(t,u,v),lambda t,u,v:cyl(t,u+.52*v,v),(1.05,1.55),(-.52,.52),(-.6,.6),(1.3,.06,0),'cylindrical layers','twisted cylindrical layers'),
'F4':(lambda t,u,v:sphere(t,u,v),lambda t,u,v:sphere((t**3+1.25)**(1/3),u,v),(1.05,1.55),(-.52,.52),(1.05,2.05),(1.3,.06,pi/2),'spherical layers','spherical layers'),
'F5':(lambda t,u,v:cyl(u,v,t),lambda t,u,v:cyl(u,1.16*v+.85*np.log(u/1.3),t/1.16),(-.35,.35),(1.05,1.55),(-.6,.6),(0,1.3,.06),'horizontal polar planes','horizontal polar planes'),

}
def jac(f,x):
    return np.column_stack([np.imag(f(*(x+1j*1e-24*np.eye(3)[k])))/1e-24 for k in range(3)])


def sample(i):
    key='F'+str(i)
    f0,f1,tt,uu,vv,origin,*_=D[key]
    x=np.array(origin)
    box=np.array([tt,uu,vv])
    eta=[.63,.51,.57,pi/2,0,0][i]
    h=np.array([0.,cos(eta)/(1 if i in (1,5) else x[0]),sin(eta)])
    if i==3:h=np.array([0.,0.,1.])
    if i==4:h=np.array([1.,0.,0.])
    if i==5:h=np.array([0.,1.,0.])
    ids=[jac(f,x) for f in (f0,f1)]
    assert abs(np.linalg.det(ids[1])/np.linalg.det(ids[0])-1)<1e-12
    assert abs(np.linalg.norm(ids[0]@h)-1)<1e-12
    n=1 if i==4 else 0
    d,e=[k for k in range(3) if k!=n]
    # Generate each reference path exactly once, including its endpoints.
    pp=[]
    def line(b,j,kind):
        q=np.tile(b,(101,1));q[:,j]=np.linspace(*box[j],len(q))
        pp.append((q,kind))
    corner=x.copy();corner[[d,e]]=box[[d,e],0]
    for t in box[n]:
        for j,k in [(d,e),(e,d)]:
            for s in np.linspace(*box[j],5):
                b=x.copy();b[n]=t;b[j]=s
                line(b,k,'ghost')
    for s in box[d]:
        for t in box[e]:
            b=x.copy();b[d]=s;b[e]=t
            line(b,n,'ghost')
    for j,k in [(d,e),(e,d)]:
        for m,s in enumerate(np.linspace(*box[j],7)):
            b=x.copy();b[j]=s
            line(b,k,'edge' if m in (0,6) else 'mesh')
    for m in [-2,-1,1,2,0]:
        b=x.copy()
        if i>=4:b[2]+=m*.195
        else:b[1:]+=m*.21*np.array([-h[2]/(1 if i==1 else x[0]),cos(eta)])
        spans=np.sort((box[h!=0]-b[h!=0,None])/h[h!=0,None],axis=1)
        l,r=max(spans[:,0]),min(spans[:,1])
        assert l<0<r
        q=b+np.linspace(l,r,141)[:,None]*h
        assert np.all(q<=box[:,1]+1e-12) and np.all(q>=box[:,0]-1e-12)
        pp.append((q,'fiber' if m else 'central'))
    # Shared orthographic camera within each pair.
    az,el=(.39,.34) if i<4 else ((1.22,.34) if i==4 else (1.18,.78))
    proj=np.array([[sin(az),cos(az),0],[-cos(az)*sin(el),sin(az)*sin(el),cos(el)]])
    return x,corner,pp,proj,h,ids,eta
