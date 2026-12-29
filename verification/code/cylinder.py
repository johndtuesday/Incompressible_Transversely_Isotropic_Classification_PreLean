"""Translation. Compare the circular solution to an invisible change of trace.
Chebyshev collocation in projected arclength and DOP853 in transverse distance.
All parameters are spatial. No time or compressible flow is simulated."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from numpy.polynomial import chebyshev as ch
from scipy.integrate import solve_ivp
c=.45
width=.19
delta=.05
amp=.020

def profile(r):
    d=1+1/r**2
    b=.5*c*(r-1/r)
    root=np.sqrt(1-4*d*b*b)
    val=(1+root)/(2*d)
    z=np.sqrt(val)
    slope=-(-2*val**2/r**3+2*b*.5*c*d)/root
    return b/z,z/r,z,slope/(2*z)

def radius(t,r):
    f,v,z,_=profile(r)
    return -v/np.sqrt(1-z*z)

def data(t,r,weight):
    f,v,z,dz=profile(r)
    value=np.arccos(z)-np.pi/4
    deriv=dz*v/(1-z*z)
    if t>0:
        off=amp*weight*np.exp(-(delta/t)**2)
        value+=off
        deriv+=off*2*delta**2/t**3
    return value,deriv

def solve(n=12,weight=1):
    assert not n%2
    grid=ch.chebpts2(n+1)
    mat=np.linalg.inv(ch.chebvander(grid,n))
    shift=width*ch.chebint(mat,lbnd=0,axis=0)
    integ=ch.chebvander(grid,n+1)@shift
    der=ch.chebder(mat,axis=0)/width
    diff=ch.chebvander(grid,n-1)@der
    def rhs(t,y):
        w,phi=np.split(y[4:],2)
        gg,gp=data(t,y[0],weight)
        theta=np.pi/4+w
        m=diff@w;A=diff@phi
        st,ct=np.sin(theta),np.cos(theta)
        q=1/(st*ct)
        B=c*q+(st/ct-ct/st)*m
        E=np.exp(integ@B)
        C=-integ@(E*A)
        u=(c+m)*st/ct
        p0t=(st*st*A)[n//2]
        rr=E*st*st*A-C*u-p0t+np.tan(np.pi/4+gg)*gp
        wt=np.linalg.solve(np.diag(st/ct)+c*integ/ct[None,:]**2,rr)
        phit=B*E-C*A
        return np.r_[radius(t,y[0]),-np.sin(phi[n//2]),np.cos(phi[n//2]),p0t,wt,phit]
    init=np.r_[1.,1.,0.,0.,grid*0,np.pi/2+width*grid]
    sols=[]
    for bound in [.085,-.085]:
        sol=solve_ivp(rhs,(0.,bound),init,method='DOP853',rtol=1e-12,atol=2e-14,
                      dense_output=True,max_step=.003)
        assert sol.success
        sols.append(sol.sol)
    def fields(s,t):
        # s, t are 1-D arrays. Returned order is t then s.
        t=np.atleast_1d(t);s=np.atleast_1d(s)
        Y=np.empty((len(init),len(t)))
        for mask,res in zip((t>=0,t<0),sols):
            if mask.any():Y[:,mask]=res(t[mask])
        w,phi=np.split(Y[4:],2,axis=0)
        v=ch.chebvander(s/width,n)@mat
        q=ch.chebvander(s/width,n+1)@shift
        th=(v@w).T+np.pi/4
        ph=(v@phi).T
        x=Y[1]+q@np.cos(phi)
        y=Y[2]+q@np.sin(phi)
        h=(q@(1/np.tan(w+np.pi/4))).T
        # Section pressure at Cartesian height zero.
        p=Y[3,:,None]-np.log(np.cos(th)/np.cos(np.pi/4+w[n//2,:,None]))+c*(q@np.tan(w+np.pi/4)).T
        pos=np.stack([x.T,y.T,h],axis=-1)
        N=np.stack([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)],axis=-1)
        return np.concatenate((pos,N,th[...,None],p[...,None]),axis=-1)
    return fields

def check(run):
    s=np.linspace(-.14,.14,43);t=np.linspace(-.08,.08,37)
    F=run(s,t);N=F[...,3:6];h=.0001
    def der(x):
        return (x(-2*h)-8*x(-h)+8*x(h)-x(2*h))/(12*h)
    ds=der(lambda q:run(s+q,t))
    dt=der(lambda q:run(s,t+q))
    J=ds[...,0]*dt[...,1]-ds[...,1]*dt[...,0]
    X=(dt[...,1,None]*ds-ds[...,1,None]*dt)/J[...,None]
    Y=(-dt[...,0,None]*ds+ds[...,0,None]*dt)/J[...,None]
    pg=np.stack((X[...,7],Y[...,7],J*0+c),axis=-1)
    norm=lambda v:np.linalg.norm(v,axis=-1)
    dn=N[...,0,None]*X[...,3:6]+N[...,1,None]*Y[...,3:6]
    force=dn+(X[...,3]+Y[...,4])[...,None]*N-pg
    tsine=norm(np.cross(ds[...,:3],N))/norm(ds[...,:3])
    r=norm(F[...,:2])
    f,v,z,dz=profile(r)
    unit=F[...,:2]/r[...,None]
    nc=np.stack([unit[...,0]*f-unit[...,1]*v,unit[...,1]*f+unit[...,0]*v,z],axis=-1)
    print('  det %.7g  force %.4g  unit %.3g  tangent %.3g  outer %.3g  inner %.3g'%
          (J.min(),norm(force).max(),abs(norm(N)-1).max(),tsine.max(),
          norm(nc-N)[t<=0].max(),norm(nc-N)[t>0].max()))
    return F,norm(force).max(),J.min()

if __name__=='__main__':
    for weight in (0,1):
        print('trace change weight',weight)
        old=None
        for n in [4,6,8,10,12,14]:
            print('degree',n,end='')
            R=solve(n,weight)
            F,E,J=check(R)
            if old is not None:print('  max change vs previous %.4g'%np.max(abs(F-old)))
            old=F
        assert E<1e-6 and J>.7
