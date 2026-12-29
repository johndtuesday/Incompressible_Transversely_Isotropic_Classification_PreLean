"""Section 45, translation with zero weighted twist. Solve in scaled disk coordinates.
The stream function fixes the prescribed normal flux exactly on the unit circle.
A uniform residual check and degree refinement sample the original Cartesian equations.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from scipy.linalg import solve_triangular
from numpy.polynomial.polynomial import polyder,polyval2d
from numpy.polynomial.legendre import leggauss
from math import pi
cx,cy=10/17,5/np.sqrt(34.)
def d(Z,j,k):
    return polyder(polyder(Z,j,axis=0),k,axis=1)
def values(Z,x,y):
    return [polyval2d(x,y,d(Z,j,k)) for j,k in [(1,0),(0,1),(2,0),(1,1),(0,2)]]
def tensor(p,q):
    a,b=cy**2,cx**2
    disc=1-4*(a*p*p+b*q*q)
    if disc.min()<=0:raise ValueError('Outside strict angle range.')
    root=np.sqrt(disc);D=2/(1+root)
    return D,a*D+2*D**2*(a*p)**2/root,2*D**2*a*b*p*q/root,b*D+2*D**2*(b*q)**2/root
def fields(Z,x,y):
    p,q,xx,xy,yy=values(Z,x,y)
    D,A,B,C=tensor(p,q)
    return -cx*np.sqrt(D)*q,cy*np.sqrt(D)*p,1/np.sqrt(D),.5*np.log(D),A*xx+2*B*xy+C*yy
def solve(n,delta):
    a,r=leggauss(n+6)[0],leggauss(n+6)[0]
    h,t=np.meshgrid((r+1)/2,pi*(a+1)/4)
    x=(h*np.cos(t)).ravel();y=(h*np.sin(t)).ravel()
    Z=np.zeros((2*n+2,2*n+2))
    Z[0,1]=.75;Z[2,1]=delta;Z[0,3]=-delta/3
    basis=[]
    for i in range(n):
        for j in range(n-i):
            P=Z*0;k,l=2*i,2*j+1
            P[k,l]=1;P[k+2,l]=P[k,l+2]=-1
            basis.append(P)
    p,q,u,v,w=np.stack([values(P,x,y) for P in basis],axis=-1)
    base=values(Z,x,y)
    # Normalize the basis using the Laplacian at the collocation sites.
    R=np.linalg.qr(u+w,mode='r')
    E=solve_triangular(R,np.eye(len(basis)))
    p,q,u,v,w=[A@E for A in (p,q,u,v,w)]
    coeff=np.zeros(len(basis))
    for iteration in range(18):
        X,Y,H,L,J=[B+F@coeff for B,F in zip(base,(p,q,u,v,w))]
        D,A,B,C=tensor(X,Y)
        residual=A*H+2*B*L+C*J
        # Quasilinear iteration, least squares with frozen coefficients.
        dz=np.linalg.lstsq(A[:,None]*u+2*B[:,None]*v+C[:,None]*w,-residual,rcond=None)[0]
        coeff+=dz
        if np.max(abs(dz))<2.e-15:break
    return Z+np.einsum('i,ijk->jk',E@coeff,basis)
def audit(delta=.05):
    r,t=np.meshgrid(np.linspace(0,1,61),np.arange(160)*pi/80)
    x=r*np.cos(t);y=r*np.sin(t)
    last=None
    for n in (5,8,11):
        Z=solve(n,delta)
        a,b,c,p,R=fields(Z,x,y)
        ux,uy=values(Z,x[:,-1],y[:,-1])[:2]
        diff=uy*x[:,-1]-ux*y[:,-1]-.75*x[:,-1]-delta*np.cos(3*t[:,-1])
        err=np.max(abs(R));edge=np.max(abs(diff))
        print('Order %d, scalar residual %.3g, rim error %.3g, angle range %.5f to %.5f degrees'%(n,err,edge,*np.degrees(np.arccos([c.max(),c.min()]))))
        assert edge<2e-11 and c.min()>2**-.5 and c.max()<1
        if last is not None:
            change=np.max(np.linalg.norm(np.array([a,b,c])-last,axis=0))
            print('   maximum change of unit director %.4g'%change)
        last=np.array([a,b,c])
    # Test the unscaled Cartesian balance directly by complex-step derivatives.
    xx,yy=x[:,1:-1],y[:,1:-1];e=1.e-25
    N=np.array(fields(Z,xx,yy)[:3])
    dx,dy=[np.imag(np.array(fields(Z,xx+1j*e*i/cx,yy+1j*e*j/cy)[:4]))/e for i,j in [(1,0),(0,1)]]
    grad=np.array([dx[3],dy[3],xx*0])
    force=dx[:3]*N[0]+dy[:3]*N[1]+N*(dx[0]+dy[1])-grad
    tau=N[0]*dy[2]-N[1]*dx[2]+N[2]*(dx[1]-dy[0])
    print('Cartesian force %.3g, twist %.3g'%(abs(force).max(),abs(tau).max()))
    assert max(abs(force).max(),abs(tau).max(),change,err)<2.e-6
    def theta(x,y):return np.arccos(fields(Z,np.asarray(x),np.asarray(y))[2])
    h=1e-3;t0=theta(0.,0.)
    eig=2*(np.array([theta(h,0.),theta(0.,h)])-t0)/h**2
    print('Center angle %.6f degrees, scaled curvatures %.6f, %.6f'%(np.degrees(t0),*eig))
    assert eig[0]*eig[1]<0
    return Z
if __name__=='__main__':audit()
