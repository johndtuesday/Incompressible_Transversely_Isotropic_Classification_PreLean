"""Independently compare the plotted displacements and check the fixed-position readings."""
import numpy as np
from scipy.integrate import cumulative_trapezoid,solve_ivp
import cylinder

def check_helix():
    field=cylinder.solve(14,1)
    u=np.linspace(-.14,.14,121)
    v=np.linspace(-.08,.08,161)
    F=field(u,v)
    r=np.hypot(F[...,0],F[...,1])
    # Recover the rotational branch directly from (1+r^-2)w^2-w+b^2=0.
    d=1+1/r**2
    b=.45*(r-1/r)/2
    w=(1+np.sqrt(1-4*d*b*b))/(2*d)
    gap=np.rad2deg(F[...,6]-np.arccos(np.sqrt(w)))
    assert np.allclose(w,cylinder.profile(r)[2]**2,rtol=0,atol=2.e-14)
    assert np.max(np.abs(gap[v<=0]))<1.e-7
    assert .4<gap[v>0].max()<.94 and gap.min()>-.04
    print('70  max exterior absolute gap %.3g, interior %.6f degrees' %
          (np.max(np.abs(gap[v<=0])),np.max(np.abs(gap[v>0]))))

def check_turns():
    # Reproduce the inclination quadrature and compare with an adaptive
    # integration in positive distance a=-ell from the mark, including a=0.
    R=3*np.sqrt(2.)
    h=.024
    s=h*np.linspace(.00002,2.18,901)
    for i in [1,2]:
        slope=-1/(R*np.sin(np.pi/4+s))
        phi=cumulative_trapezoid(2*np.exp(-(h/s)**i)/slope,s,initial=0)
        y=cumulative_trapezoid(np.sin(phi)/slope,s,initial=0)
        def path(a,q):
            st=np.sin(np.pi/4+a/R)
            A=2*np.exp(-(h*R/a)**i) if a>0 else 0.
            return [-st*A,-st*np.sin(q[0])]
        result=solve_ivp(path,(0.,R*s[-1]),[0.,0.],t_eval=R*s,rtol=2.e-13,
                         atol=2.e-15,method='DOP853',max_step=.001)
        error=max(abs(result.y[1]-y))
        assert result.success and error<2.e-8
        assert min(y)>=0 and max(1000*y)<7.9 and phi[-1]<0
        print('72  i=%d, max coordinate error %.3g, final plotted offset %.6f' %
              (i,error,1000*y[-1]))

if __name__=='__main__':
    check_helix()
    check_turns()
