"""Cauchy data on two disks and computed samples at fixed heights.
Tangent vectors are evaluated from the solution at the actual crossings.
"""
from solve import *
from pathlib import Path
def seeds(name):
    if name=='normal': xx=np.arange(-3,4)*pi/4
    elif name=='cells':xx=np.array([-4,-1,0,1,4])*pi/8
    else:xx=np.arange(-3,4)*pi/4
    return np.array([xx,0*xx])
def sample(name):
    case,A,B,T,m=examples[name]
    n=128;h,F=initial(n,A,B,case)
    steps=n*m
    k=T/steps
    Y=seeds(name)
    cuts=[];path=[];tan=[];times=[]
    for j in range(steps+1):
        a,b,w,p=physical(F)
        G=interp(Y,h,np.stack((a/w,b/w)))
        W=1/np.sqrt(1+np.sum(G*G,axis=0))
        path.append(Y);tan.append(np.vstack((W*G,W)))
        times.append(j*k)
        if j%(steps//64)==0:cuts.append(np.stack((a,b,w,p)))
        if j<steps:F,Y=step(F,Y,h,k)
    # Only the paper's three full snapshots and sparse directional samples for the viewer.
    U=np.array(cuts)
    I=np.arange(-4,5)*n//8
    Y1,Y2=np.meshgrid(I,I)
    return dict(U=U[::32],P=np.array(path),N=np.array(tan),times=np.array(times),
                slice=U[::16,:3,0,:][:,:,np.arange(-7,8)*8],V=U[:,:,Y2,Y1],D=U[:,3,::4,::4])
def read(name,folder=None):
    if folder:
        b=Path(folder)/(name+'_full.npz')
        if b.exists():
            with np.load(b) as f:return dict(f)
    a=sample(name)
    if folder:np.savez_compressed(b,**a)
    return a
def verify(a,name):
    P,N,U,V,tt=[a[s] for s in ['P','N','U','V','times']]
    assert np.max(abs(np.sum(N*N,axis=1)-1))<1e-12
    assert np.max(abs(P[0]-seeds(name)))<1e-12
    assert np.max(abs(np.sum(U[:,:3]*U[:,:3],axis=1)-1))<1e-12
    assert np.max(abs(P[:,:,P.shape[-1]//2]))<1e-10
    # Compare discrete tangents of the plotted space curves to computed slopes.
    t=tt[1]
    d=(P[:-4]-8*P[1:-3]+8*P[3:-1]-P[4:])/(12*t)
    assert np.max(abs(d-N[2:-2,:2]/N[2:-2,2:3]))<5e-6
    x,y=np.meshgrid(np.arange(-4,5)*pi/4,np.arange(-4,5)*pi/4)
    if name=='normal':
        assert np.max(abs(P[:,1]))<1e-10 and np.max(abs(N[:,1]))<1e-10
        assert np.max(abs(V[0,3]-.24*(cos(x)+cos(y))))<1e-12
        assert np.max(abs(N[0,2]-1))<1e-12
    if name=='cells':
        assert np.max(abs(V[0,0]-.24*sin(y)))<1e-12
        assert np.max(abs(V[0,1]-.24*sin(x)))<1e-12
        assert np.max(abs(V[0,3]+.24**2*cos(x)*cos(y)))<1e-12
        assert abs(np.linalg.norm(P[-1,:,3])/(pi/8)-6.0918)<.0001
    print(name,'field, disk and fiber checks passed.')
    i=5 if name=='normal' else 3
    for j in [0,len(tt)//2,len(tt)-1]:print('z = %.2f  crossing (%+.6f,%+.6f)  N = (%+.6f,%+.6f,%+.6f)'%(tt[j],*P[j,:,i],*N[j,:,i]))
if __name__=='__main__':
    import sys
    for name in ('normal','cells'):verify(read(name,sys.argv[1] if len(sys.argv)>1 else None),name)
