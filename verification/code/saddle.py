"""Check the pressure saddle directly against Cartesian Euler through degree 6.
All polynomials have rational coefficients. The analytic argument is in Appendix E.
"""
import sympy as S
from math import factorial
P,x,y=S.symbols('P x y')
def trunc(f,n):
    g=S.Poly(f,x,y,domain=S.QQ)
    return S.Poly.from_dict({m:v for m,v in g.terms() if sum(m)<=n},x,y).as_expr()
def test(a,t0):
    a,t0=map(S.Rational,(a,t0))
    c=-a*a/2
    f0=a*(a-t0)/2
    dep=4
    def co(expr,k):
        return expr.expand().coeff(P,k)
    eta,W,t,delt=a,a*a/2,t0,S.S(0)
    for j in range(1,dep+1):
        H=2*W-eta**2
        g=[eta/2+t,(7*W-eta*t)/2,3*delt+(eta+t)*H/2+eta**3/2]
        eta,W,delt=[z+P**j*co(rhs,j-1)/j for z,rhs in zip((eta,W,delt),g)]
        G=W-eta*t/2+t*t/4
        H=2*W-eta**2
        rhs=delt*(eta+2*t)-2*G*H
        t+=P**j*co(rhs-delt*t.diff(P),j)/(j*co(delt,1))
    assert co(delt,1)==a**3/2
    assert co(H,1)==5*a*a/2-3*a*t0
    assert co(t,1)==a+2*t0-2*G.subs(P,0)*co(H,1)/co(delt,1)
    ep=lambda b:sum((P*b)**j/factorial(j) for j in range(dep+1))
    s=x*x+y*y
    d=a*a+c*c*s
    # Solve (x d_x+y d_y)p=f(s,p) by homogeneous degree.
    # The rotated quadratic form has trace 2 f0 and determinant -c^2.
    p=f0*x*x+c*x*y
    def sub(expr,n):
        out=0
        for j in reversed(range(n//2+1)):
            out=trunc(out*p+co(expr,j),n)
        return out
    for j in [4,6,8]:
        r=trunc((d*(2*sub(W,j)+sub(eta**2,j)-d*sub(ep(3),j))+2*a*c*sub(eta,j))/(2*c*c),j)
        assert not trunc(r-x*p.diff(x)-y*p.diff(y),j-1)
        p+= (r-trunc(r,j-1))/(j-2)
    turn=lambda b:x*b.diff(y)-y*b.diff(x)
    g=S.Matrix([p.diff(x),p.diff(y),c/a*turn(p)])
    K=S.Matrix([-c*y,c*x,-a])
    chi=sub(ep(-S.Rational(3,2)),6)
    invd=sum((-c*c*s/a**2)**j/a**2 for j in range(4))
    mul=lambda b:trunc(b,7)
    X=((K.cross(g)-sub(eta,6)*K).applyfunc(mul)*mul(chi*invd)).applyfunc(mul)
    # [K,X]=0 determines the missing Cartesian derivative at z=0.
    dz=c/a*(X.applyfunc(turn)-S.Matrix([0,0,1]).cross(X))
    J=S.Matrix.hstack(X.diff(x),X.diff(y),dz)
    curl=S.Matrix([J[2,1]-J[1,2],J[0,2]-J[2,0],J[1,0]-J[0,1]])
    checks=[X.dot(X)-1,X.dot(g),J.trace(),*list(J*X-g),X.dot(curl)-sub(t,6)]
    for residual in checks:assert trunc(residual,6)==0
    assert X.subs({x:0,y:0})==S.Matrix([0,0,1])
    # Negative control. The sign of the axial cross term matters.
    assert trunc((J*X+g)[0],1)!=0
    print("a =",a,"t0 =",t0,"slope =",co(t,1),": unit, tangent, divergence, acceleration and twist through degree six.")
for a,t0 in [(1,0),(2,2),(-2,1),(3,S.Rational(5,2)),(-1,0)]:
    test(a,t0)
