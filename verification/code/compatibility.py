"""Local algebraic checks for normal coordinates and stationary planar profiles.
These calculations do not assume an integrated surface when testing the curl defect.
"""
import sympy as S
from sympy import Matrix as M, symbols, expand, eye, simplify, diff
def zero(z):
    if isinstance(z,S.MatrixBase): assert all(simplify(w)==0 for w in z)
    else:assert simplify(z)==0
def flux(P,Q,w):
    n=P.cross(Q)
    return w*n/n.dot(n)
# Symbolic skew parameter patch. Rotate the frame to put P along the x axis.
g,h,l,w=symbols("g h l w",positive=True)
P=M([g,0,0]);Q=M([l,h,0]);n=M([0,0,1])
Pu=M(symbols('pu1:4'));Qv=M(symbols('qv1:4'))
Pd=M(symbols('pd1:4'));Qd=M(symbols('qd1:4'))
E=M.hstack(P,Q)
dual=E*(E.T*E).inv()
# New label v' has v'-derivatives (l0,w). Shearing the parameters must cancel.
l0=symbols("l0")
zero(flux(P,Q,w)-flux(P-l0*Q/w,Q/w,1))
zero(P.cross(Q).dot(flux(P,Q,w))-w)
s=symbols('s')
A,B=[-w/(g*h)*(k*n.T+n*k.T) for k in (dual[:,0],dual[:,1])]
zero(flux(P+s*Pu,Q,w).diff(s).subs(s,0)-A*Pu)
zero(flux(P,Q+s*Qv,w).diff(s).subs(s,0)-B*Qv)
xi,eta=symbols('xi eta')
lam=symbols('lambda')
m=dual*M([xi,eta])
zero((lam*eye(3)-xi*A-eta*B).det()-lam*(lam**2-w**2*m.dot(m)/(g*h)**2))
print("Normal map: arbitrary density, skew chart, symmetric derivatives and characteristic speeds.")
# Q_u and P_v are independent here. Keep derivatives of A and B.
u,v=symbols('u v')
P=M([1+u+v,u*v+u,v+u*u])
Q=M([v,1+u+v*v,u+2*v])
def derivative(i):return M.hstack(*[flux(P+s*eye(3)[:,j]*(1-i),Q+s*eye(3)[:,j]*i,1).diff(s).subs(s,0) for j in range(3)])
A,B=derivative(0),derivative(1)
d=Q.diff(u)-P.diff(v)
assert d.subs({u:0,v:0})!=M.zeros(3,1)
Ps=A*P.diff(u)+B*P.diff(v)
Qs=A*Q.diff(u)+B*Q.diff(v)
ds=Qs.diff(u)-Ps.diff(v)
diff_flux=(A*d).diff(u)+(B*d).diff(v)
for point in ({u:0,v:0},{u:S.Rational(-1,4),v:S.Rational(1,6)}):
    zero((ds-diff_flux).subs(point))
    assert diff_flux.subs(point)!=M.zeros(3,1)
print("Independent, incompatible tangent fields: defect flux has the predicted signs.")
# Check repeated integration for high-order stationary turning rates.
def tr(p,n=9):
    return sum(t*u**i*v**j for (i,j),t in S.Poly(p,u,v).terms() if i+j<=n)
for a,b in [(u**2,2*v**3),(0,v**3),(u**6,0),(0,0)]:
    A=B=S.Integer(1)
    for i in range(11):
        A,B=tr(1-a*S.integrate(B,(v,0,v))),tr(1+b*S.integrate(A,(u,0,u)))
    assert tr(A.diff(v)+a*B,8)==0 and tr(B.diff(u)-b*A,8)==0
    assert A.subs(v,0)==B.subs(u,0)==1
    assert A.subs(u,0)==B.subs(v,0)==1
    if a==0:assert A==1
    if b==0:assert B==1
    # After division by exp(-p), and by exp(p), respectively.
    assert tr(-A.diff(v)+b*A-B.diff(u)-a*B,8)==0
    assert tr(A.diff(v)+b*A-B.diff(u)+a*B,8)==0
print("Stationary profiles: both mixed derivatives and both scalar forms through degree eight.")
# Planar observations recover the two normalized angle derivatives without division by a rate.
d1,d2=symbols("d1 d2")
K=(d1+d2)/S.sqrt(2); sigma=(d2-d1)/S.sqrt(2)
zero((K-sigma)/S.sqrt(2)-d1);zero((K+sigma)/S.sqrt(2)-d2)
# Unchanged extension of the second disk: two horizontal balances and a vertical residual.
x,y,a=symbols('x y a',real=True)
V=M([a*S.sin(y),a*S.sin(x)])
p=-a*a*S.cos(x)*S.cos(y)
W=S.sqrt(1-V.dot(V))
zero(V.jacobian([x,y])*V-M([p.diff(x),p.diff(y)]))
zero((W*V).jacobian([x,y]).trace()+a**3*S.sin(x)*S.sin(y)*(S.cos(x)+S.cos(y))/W)
print("Same angles, Cartesian force test: a constant extension fails vertically in the two-sine example.")
