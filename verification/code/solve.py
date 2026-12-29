"""Spatial propagation of Cartesian momentum flux, with simultaneous fiber tracing."""
import numpy as np
from numpy import sin,cos,pi,sqrt
def data(x,y,A,B,case):
    # The two entries of u are components, not slopes.
    if case=='cells':
        u,v,p=A*sin(y),A*sin(x),-A*A*cos(x)*cos(y)+B*(sin(x)+cos(y))
    if case=='cross':
        u,v,p=0*x,A*sin(x),B*(1-cos(y))
    if case=='normal':
        u,v,p=0*x,0*y,B*(cos(x)+cos(y))
    w=sqrt(1-u*u-v*v)
    return np.stack((w*u,w*v,w*w-p))
def physical(F):
    q,r,l=F
    H=(1+np.sqrt(1-4*(q*q+r*r)))/2
    w=np.sqrt(H)
    return q/w,r/w,w,H-l
def d4(f,axis,h):
    return (8*(np.roll(f,-1,axis)-np.roll(f,1,axis))-
            (np.roll(f,-2,axis)-np.roll(f,2,axis)))/(12*h)
def rhs(F,h,P):
    a,b,w,p=physical(F)
    ab=a*b
    dF=-d4(np.stack((a*a-p,ab,F[0])),2,h)-d4(np.stack((ab,b*b-p,F[1])),1,h)
    if P is None:return dF,0
    return dF,interp(P,h,np.stack((a/w,b/w)))
def interp(P,h,M):
    # Tensor product of four point Lagrange formulae on the periodically tiled cut.
    x=P/h
    i=np.floor(x).astype(int)
    u=x-i
    l=np.stack((-u*(1-u)*(2-u)/6,(1+u)*(1-u)*(2-u)/2,
                (1+u)*u*(2-u)/2,-(1+u)*u*(1-u)/6),axis=1)
    ix,iy=(i[:,None,:]+np.arange(-1,3)[None,:,None])%M.shape[-1]
    return np.einsum('aijk,ik,jk->ak',M[:,iy[:,None,:],ix[None,:,:]],l[1],l[0])
def step(F,P,h,k):
    f,a=rhs(F,h,P)
    g,b=rhs(F+k/2*f,h,None if P is None else P+k/2*a)
    l,c=rhs(F+k/2*g,h,None if P is None else P+k/2*b)
    m,d=rhs(F+k*l,h,None if P is None else P+k*c)
    return F+k/6*(f+2*g+2*l+m),None if P is None else P+k/6*(a+2*b+2*c+d)
def initial(n,A,B,case):
    h=2*pi/n
    return h,data(*np.meshgrid(np.arange(n)*h,np.arange(n)*h),A,B,case)

# Each record gives the trace, its two amplitudes, the final height and steps per n.
examples={'normal':('normal',0,.24,1.6,1),
          'shear':('cross',.36,0,1.6,1),
          'cross':('cross',.36,.16,1.6,1),
          'cells':('cells',.24,0,10.,5)}
def square(n=17):
    # A set of crossings, including points near the hyperbolic corners.
    t=np.linspace(-pi,pi,n)
    return np.array(np.meshgrid(t,t)).reshape(2,-1)
def disk():
    a=np.arange(32)*pi/16
    return np.concatenate([np.array([[0.],[0.]])]+[r*np.array([cos(a),sin(a)]) for r in (.52,1.10,1.65,2.15,2.70,3.12)],axis=1)
def tensor(u,v,w,p):
    # Symmetric Cauchy tensor in the s/2 experiment. Columns indexed x,y,z.
    return np.stack((u*u-p,v*u,w*u)),np.stack((u*v,v*v-p,w*v)),np.stack((u*w,v*w,w*w-p))
def diagnose(seq,h,k):
    # Three independently reconstructed stresses, centered about the middle slice.
    Q0,Q1,Q2=seq
    def d2(M,ax):
        return (np.roll(M,-1,ax)-np.roll(M,1,ax))/(2*h)
    X,Y,_=tensor(*Q1)
    R=d2(X,2)+d2(Y,1)+(tensor(*Q2)[2]-tensor(*Q0)[2])/(2*k)
    r2=np.sum(R*R,axis=0)
    return np.mean(r2),sqrt(r2.max())
def run(name,n,seeds=None,check=False):
    case,A,B,T,m=examples[name]
    h,F=initial(n,A,B,case)
    steps=m*n
    k=T/steps
    P=square() if seeds is None else seeds
    history=[P]
    seq=[]; res=[]; ent=[]; err=0.; margin=1.; unit=0.
    with np.errstate(invalid='raise',divide='raise',over='raise'):
        for j in range(steps+1):
            if check:
                a,b,w,p=physical(F)
                ent.append(np.mean(w*np.exp(-p)))
                unit=max(unit,np.max(abs(sqrt(a*a+b*b+w*w)-1)))
                margin=min(margin,w.min()-1/sqrt(2))
                seq.append((a,b,w,p))
                if len(seq)==3:
                    res.append(diagnose(seq,h,k))
                    seq.pop(0)
                if name=='shear':
                    v=A*sin(history[0][0])
                    exact=history[0]+np.array([0*v,j*k*v/sqrt(1-v*v)])
                    err=max(err,np.linalg.norm(P-exact,axis=0).max())
            if j<steps:
                F,P=step(F,P,h,k)
                history.append(P)
    info={}
    if check:
        info=dict(min_margin=margin,max_unit=unit,max_relative_entropy=np.max(abs(np.array(ent)/ent[0]-1)),
                  rms_res=sqrt(np.mean(np.array(res)[:,0])),max_res=max(r[1] for r in res),shear_err=err)
    return np.array(history),np.array(physical(F)),info
def distances(A,B):
    return np.linalg.norm(A-B,axis=1)
def study(name):
    out=[]; old=None
    for n in (32,64,128):
        P,U,d=run(name,n,seeds=disk() if name=="shear" else None,check=True)
        if old is not None:
            X,Y=old
            d.update(pathdiff=distances(P[::2],X).max(),
                     statediff=np.max(abs(U[:,::2,::2]-Y)))
        if name=='normal':
            d['change']=distances(P[0:1],P[-1:]).max()
        if name=='cross':
            v=.36*sin(P[0,0])
            ex=P[0]+np.array([v*0,1.6*v/sqrt(1-v*v)])
            d['change']=np.linalg.norm(P[-1]-ex,axis=0).max()
        if name=='cells':
            d['ratio']=np.linalg.norm(P[-1,:,145]-P[-1,:,144])/(pi/8)
        old=P,U
        out.append(f"{name} {n} "+' '.join(f"{key}={value:.5g}" for key,value in d.items() if key!='shear_err' or name=='shear'))
    return '\n'.join(out)
if __name__=='__main__':
    import multiprocessing as mp
    with mp.Pool(4) as pool:
        for item in pool.imap(study,examples):print(item,flush=True)
