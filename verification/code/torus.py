"""Homogeneous Taylor construction on a meridian. Coefficients increase in y."""
import numpy as np
from math import comb
from fractions import Fraction
from numpy.polynomial.polynomial import polyval2d, polyder
from scipy.optimize import brentq
from scipy.integrate import cumulative_simpson

def series(k,N,exact=False):
    dtype=object if exact else float
    def zero(n):
        return np.full((n+1,),Fraction(0) if exact else 0.,dtype=dtype)
    def basis(n,c):
        f=zero(n)
        f[0]=c
        return f
    def dx(p):
        return p[:-1]*np.arange(len(p)-1,0,-1)
    def dy(p):
        return p[1:]*np.arange(1,len(p))
    def prod(n,f,g):
        return sum((np.convolve(f[j],g[n-j]) for j in range(n+1)),zero(n))
    u=[zero(0),zero(1),np.array([k/2,k*0,k/2],dtype=dtype)]
    gx=[zero(0)]; gy=[zero(0)]
    E=[basis(0,k*0+1)]; E2=[E[0]]; norm=[zero(0)]
    fx=[zero(0)]; fy=[zero(0)]
    for n in range(1,N+1):
        if n>1:
            # terms in divergence at degree n-1 independent of u[n+1]
            r=dx(prod_part(n,E,gx,zero))+dy(prod_part(n,E,gy,zero))
            for j in range(n):
                r[:j+1]+=(-1)**(n-1-j)*fx[j]
            if n==N: break
            p=zero(n+1)
            for i,s in enumerate(r):
                p[i+2]=(-s-(n+1-i)*(n-i)*p[i])/((i+1)*(i+2))
            u.append(p)
        gx.append(dx(u[n+1]));gy.append(dy(u[n+1]))
        norm.append(prod(n,gx,gx)+prod(n,gy,gy))
        E.append(basis(n,(-1)**n*comb(n+3,3))+sum(
            (np.convolve(E2[j],norm[n-j]) for j in range(n)),zero(n)))
        E2.append(prod(n,E,E))
        fx.append(prod(n,E,gx));fy.append(prod(n,E,gy))
        if exact:
            lhs=dx(fx[n])+dy(fy[n])
            for j in range(n): lhs[:j+1]+=(-1)**(n-1-j)*fx[j]
            if n==1: lhs[0]-=2*k
            assert all(v==0 for v in lhs)
            assert all(v==0 for v in (E[n]-basis(n,(-1)**n*comb(n+3,3))
                -sum((np.convolve(E[j],prod(n-j,E,norm)) for j in range(n+1)),zero(n))))
    return u

def prod_part(n,f,g,zero):
    return sum((np.convolve(f[j],g[n-j]) for j in range(1,n)),zero(n))

class Model:
    def __init__(self,k,N):
        self.k=k
        self.N=N
        self.u=np.zeros((N+1,N+1))
        for n,coeff in enumerate(series(float(k),N)):
            for j,v in enumerate(coeff):
                self.u[n-j,j]=v
        self.gx=polyder(self.u,axis=0)
        self.gy=polyder(self.u,axis=1)
        self.xx=polyder(self.gx,axis=0)
        self.xy=polyder(self.gx,axis=1)
        self.yy=polyder(self.gy,axis=1)

    def loop(self,a,M=512):
        angle=np.linspace(0,2*np.pi,M+1)
        c,s=np.cos(angle),np.sin(angle)
        R=a*np.ones_like(c)
        for _ in range(12):
            x,y=R*c,R*s
            u,ux,uy=(polyval2d(x,y,p) for p in (self.u,self.gx,self.gy))
            radial=ux*c+uy*s
            change=(u-self.k*a*a/2)/radial
            if max(abs(change))<1.e-14:break
            R-=change
        else: raise ValueError("polar solve")
        assert np.min(radial)>0 and np.min(R)>0
        H=(1+x)**2
        d=2/(H+np.sqrt(H*H-4*(ux*ux+uy*uy)))
        speed=R/((1+x)*d*radial)
        phi=cumulative_simpson(speed,x=angle,initial=0.)
        return x,y,phi,phi[-1]/(2*np.pi)

    def sample(self,x,y):
        # Cartesian columns on phi=0, r=1+x and Z=-y. Differentiate
        # reconstructed A without substituting the scalar equilibrium equation.
        U,X,Y,xx,xy,yy=(polyval2d(x,y,p) for p in
                      (self.u,self.gx,self.gy,self.xx,self.xy,self.yy))
        r=1+x
        L=X**2+Y**2
        B=np.sqrt(r**4-4*L)
        d=2/(r*r+B)
        I=np.exp(-2*self.k*U)
        A=np.stack([-d*Y,np.ones_like(x),-d*X],axis=-1)*(I/r)[...,None]
        def derive(v,V,W,dr):
            dl=2*(X*V+Y*W)
            dd=(dl*d*d-2*r*dr*d)/B
            return ((-2*self.k*v-dr/r)[...,None]*A
                -np.stack([dd*Y+d*W,x*0,dd*X+d*V],axis=-1)*(I/r)[...,None])
        DA=np.stack([derive(X,xx,xy,1),np.stack([-A[...,1],A[...,0],x*0],axis=-1)/r[...,None],
                     -derive(Y,xy,yy,0)],axis=-1)
        norm=np.linalg.norm(A,axis=-1)
        N=A/norm[...,None]
        gp=np.einsum('...i,...ij->...j',N,DA)/norm[...,None]
        DN=DA/norm[...,None,None]-N[...,None]*gp[...,None,:]
        force=np.einsum('...ij,...j->...i',DN,N)+np.trace(DN,axis1=-2,axis2=-1)[...,None]*N-gp
        curl=np.stack([DA[...,2,1]-DA[...,1,2],DA[...,0,2]-DA[...,2,0],DA[...,1,0]-DA[...,0,1]],axis=-1)
        tau=np.sum(A*curl,axis=-1)
        return (np.max(np.abs(np.sum(N*N,axis=-1)-1)),np.max(np.linalg.norm(force,axis=-1)),
            np.max(abs(tau-2*self.k*I*I)),np.min(B/r**2))

def tune(target,a,N=22,M=512):
    return brentq(lambda k: Model(k,N).loop(a,M)[3]-target,.84/target,1.15/target,xtol=1.e-14)
