"""Exact local checks for Part VII. Assumptions and existence proofs remain in the text."""
import sympy as S
from sympy import Matrix as M, symbols, sin, cos, sqrt, I, cancel, expand, factor
x,y,z,a=symbols('x y z a',real=True)
X=M([x,y])
u=a*M([sin(y),sin(x)])
w=sqrt(1-u.dot(u));p=-a*a*cos(x)*cos(y)
N=M([u[0],u[1],w])
pz=-a**3*sin(x)*sin(y)*(cos(x)+cos(y))/w
D=N.jacobian(X).row_join(S.zeros(3,1))
dp=M([p.diff(x),p.diff(y),pz])
assert (D*N+N*D.trace()-dp).applyfunc(S.simplify)==S.zeros(3,1)
v1,v2,v3,l,m,n,g,c=const=symbols('v1 v2 v3 l m n g c')
O=M([l,m,n]);K=M([v1,v2,v3])+g*M([x,y,0])+O.cross(M([x,y,0]))
R=(D*K-O.cross(N)).col_join(M([K.dot(dp)-c]))
rows=M([R[0],R[1],R[3],R[3].diff(x),R[3].diff(y),R[0].diff(x),R[1].diff(x),R[3].diff(x,y)]).subs({x:0,y:0})
det=factor(rows.jacobian(const).det())
assert det.subs(a,S.Rational(1,5))!=0
print('Two-wave disk. Force vanishes at entry. Eight-row determinant',det)
r,h,t=symbols('r h t', positive=True)
P=M([r,0,h*t]);omega=M([l,m,n]);L=M([v1,v2,v3])+g*P+omega.cross(P)
Q=M([0,r,h]);normal=M([0,-h,r])/sqrt(r*r+h*h)
b=c*Q/Q.dot(Q);nt=M([0,0,1]).cross(normal)
eq=L[0]*normal.diff(r)+L.dot(Q)/Q.dot(Q)*nt+L.dot(normal)*b-omega.cross(normal)
poly=S.Poly(S.simplify(eq[0]*(r*r+h*h)**S.Rational(3,2)),r)
assert poly.all_coeffs()==[-m,0,-h**2*l*t-2*h**2*m+h*v2,g*h**3*t-h**3*n+h**2*v3]
print('Screw surface. Radial polynomial verified independently of pressure rate.')
G,A,mu,Ns=symbols('G A mu Ns')
q=r+1/r;u=1/r-r;C=q*c;d=C+(1/r-2*r)*G;B=2*z+d+u*mu
# Columns of L times grad N in (k,e,f). Normalize N by sqrt(1+r^2).
D=M([[-z,-G-mu,x-Ns],[z*r,r*G+r*mu,-r*x+r*Ns],[x-r*y,r*x+A,r*G+B]])
N=M([r,1,0]); force=((D*N+D.trace()*N)/(1+r*r)).applyfunc(cancel)
assert (force-M([c,z+(G+c+mu)/r,(A-r*r*y+2*r*x)/(1+r*r)])).applyfunc(cancel)==S.zeros(3,1)
curl=M([D[2,1]-D[1,2],D[0,2]-D[2,0],D[1,0]-D[0,1]])
assert not cancel(curl.dot(N)/(1+r*r)-((A+y)/q+2*r*r*x/(1+r*r)-Ns))
print('Moving frame. Three force components and signed twist verified.')
C=symbols('C');d=C+(1/r-2*r)*G;B=2*z+d
H=((r-2/r)*G-2*C-4*z)*A+((2*r*r-3)*G-4*r*C-8*r*z)*x-((r+2/r)*G+2*C+3*z)*y
J=G*G+x*x+A*A-y*A+(B+z)*B
def deriv(V,F):
    return expand(sum(v*F.diff(j) for v,j in zip(V,[x,y,z,A])))
def dx(F):return deriv([G*y+x*z,-G*x+A*z,-x*x-A*y,H],F)
def dy(F):return deriv([-x*y+G*z,x*x+B*z,-G*x-B*y,J],F)
P=expand(-(dx(J)-dy(H)+(A+y)*H+(B+z)*J)/3)
P1=A*A+4*r*A*x+6*A*y-C*C-6*C*z+4*r*x*y+y*y-8*z*z
assert not expand(P.subs(G,0)-(C+2*z)*P1)
w=symbols('w')
def leading(F,i):
    f=S.Poly(expand(F.subs({A:w*x,y:I*x})),x)
    assert f.degree()==i
    return f.LC()
Q=w*w+(4*r+6*I)*w+4*r*I-1
V=w*w/r+(4-2*r*r+(6/r-6*r)*I)*w+(4-6*r*r)*I+2*r-1/r
U=2*w**3+(4*r+4*I)*w*w+(14-8*I*r)*w+12*r+8*I
assert not expand(leading(P,2)-(2*z+C)*Q-G*V)
assert not expand(leading(dx(P),4)+2*I*(w-I)*Q)
assert not expand(leading(P1,2)-Q)
assert not expand(leading(dy(P1).subs(G,0),3)-U)
assert not cancel(S.resultant(Q,V,w)+32*I*r*r*(r+I)**3)
assert not expand(S.resultant(Q,U,w)+512*I*(r+I)*(r-1+I)*(r+1+I))
zero={G:0,x:0,z:0}
assert not expand(S.resultant(P1.subs(zero),dy(P1).subs(zero),A)+16*(C**6+24*C**4*y**2+148*C**2*y**4+16*y**6))
print('Oblique inclination. Polynomial factor, four limits and all three resultants verified.')
s=symbols('s',positive=True)
cost=s**3*S.exp(1/s**2)/2
assert S.limit(-cost.diff(s)/S.exp(1/s**2),s,0,dir='+')==1
assert [S.limit(2*s**(k-3),s,0,dir='+') for k in (2,3,4)]==[S.oo,2,0]
print('Flat contact. The three leading ratios give infinity, two and zero.')
