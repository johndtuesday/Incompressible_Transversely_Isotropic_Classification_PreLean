"""Draw the same helical arcs in both views, then integrate the bisector data."""
from draw_fibers import *
from scipy.integrate import cumulative_simpson
def normals():
    c=.78
    def plotpt(r,theta,z):
        x,y,z=np.broadcast_arrays(r*np.cos(theta),r*np.sin(theta),z)
        return np.array([(.91*x+np.sqrt(1-.91**2)*y), .91*z+np.sqrt(1-.91**2)*(.91*y-np.sqrt(1-.91**2)*x)])
    f,axes=plt.subplots(1,2,figsize=(7.2,2.92))
    f.subplots_adjust(left=.01,right=.99,bottom=.01,top=.89,wspace=.045)
    for j,ax in enumerate(axes):
        plain(ax);title(ax,['A surface of constant pressure','A surface normal to the fibers'][j])
        ax.set(xlim=(-1.35,2.03),ylim=(-1.49,1.49))
        ax.plot(*plotpt(0,0,np.array([-1.43,1.39])),ls='-.',c=slate,lw=.9)
        if j==0:
            for t in np.linspace(-np.pi,np.pi,21):
                ax.plot(*plotpt(1.,t,np.array([-.96,1.33])),lw=.48,color=slate,alpha=.7)
            for z in np.linspace(-.96,1.33,9):
                ax.plot(*plotpt(1.,np.linspace(-np.pi,np.pi,321),z),lw=.7,color=slate)
        else:
            Z=np.linspace(-1.22,1.40,241)
            for r in np.linspace(.31,1.66,10):
                ax.plot(*plotpt(r,-c*Z,Z),lw=.75,color=slate)
            for z in np.linspace(Z[0],Z[-1],16):
                ax.plot(*plotpt(np.array([.31,1.66]),-c*z,z),lw=.7,color=slate)
        for r,z0 in [(.44,-.7),(.52,.58),(1.47,-.51),(1.48,.88),(1.,.04)]:
            t=np.linspace(-.63,.63,221) /np.hypot(r,c*r*r)
            theta=-c*z0+t
            z=z0+c*r*r*t
            assert abs(theta[110]+c*z[110])<1e-13
            assert np.max(abs((theta+c*z)-(1+c*c*r*r)*t))<1e-13
            # tangent r e_theta + c r^2 e_z orthogonal to e_r and e_z-c r e_theta
            assert abs(np.dot([0,r,c*r*r],[0,-c*r,1]))<1e-14
            xy=plotpt(r,theta,z)
            ax.plot(*xy,c='white',lw=3.4)
            ax.plot(*xy,c=gold if r==1 else teal,lw=2.25 if r==1 else 1.65)
            dot(ax,xy[:,110],gold if r==1 else ink,5.3)
    save(f,'normals')
def grid(rate,m):
    s=np.linspace(-.78,.78,2*m+1)
    u,v=np.meshgrid(s,s,indexing='ij')
    def integ(Z,axis):
        a=cumulative_simpson(Z,x=s,axis=axis,initial=0)
        return a-np.take(a,[m],axis=axis)
    b=.52*v+.24*v*v
    a=rate*u
    A=np.ones_like(u);B=A.copy()
    for k in range(50):
        A1=1-rate*integ(B,1)
        B1=1+(.52+.48*v)*integ(A,0)
        if max(abs(A1-A).max(),abs(B1-B).max())<1e-14:break
        A,B=A1,B1
    assert k<49 and min(A.min(),B.min())>.08
    def both(U,V):
        p=integ(U,0)+integ(V,1)[m:m+1,:]
        q=integ(V,1)+integ(U,0)[:,m:m+1]
        assert np.max(abs(p-q))<2e-8
        return p
    C,S=np.cos(a+b),np.sin(a+b)
    x=both(A*C,-B*S)
    y=both(A*S,B*C)
    ch=both(-np.exp(a-b)*A,np.exp(a-b)*B)
    if rate==0:
        assert np.max(abs(ch-(integ(np.exp(-b),1)-u*np.exp(-b))))<1e-8
    return x,y,ch
def guide():
    f,axes=plt.subplots(1,2,figsize=(7.25,2.97))
    f.subplots_adjust(left=.01,right=.99,bottom=.01,top=.87,wspace=.09)
    for rate,ax in zip([0,-.37],axes):
        plain(ax)
        title(ax,[r'Straight normals,  $\alpha_1=0$',r'Curved bisectors,  $\alpha_1=-0.37u$'][int(rate!=0)])
        m=180
        x,y,ch=grid(rate,m)
        for big,small in zip((x,y,ch),grid(rate,m//2)):
            assert np.max(abs(big[::2,::2]-small))<2e-8
        for i in range(0,2*m+1,m//5):
            ax.plot(x[:,i],y[:,i],c=slate,lw=.67)
            ax.plot(x[i,:],y[i,:],c=slate if i!=m else '#40558C',lw=.67 if i!=m else 1.65)
        ax.contour(x,y,ch,levels=np.arange(-6,7)*.226,colors=teal,linestyles='solid',linewidths=1.4)
        ax.contour(x,y,ch,levels=[0.],colors=gold,linewidths=2.25)
        dot(ax,(0,0),ink,5.8)
        ax.set(xlim=(-1.32,1.18),ylim=(-1.29,1.25))
        assert x.min()>-1.32 and x.max()<1.18 and y.min()>-1.29 and y.max()<1.25
    save(f,'guide')
if __name__=='__main__':
    normals();guide()
