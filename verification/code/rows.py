"""Algebra accompanying Sections 24, 31–32, and 34–35. No existence or smooth-join proof is automated."""
import sympy as S
def zero(X):
    for x in X if isinstance(X,S.MatrixBase) else (X,):
        assert S.simplify(S.trigsimp(x))==0,x
x,y,z,s,A=S.symbols('x y z s A',real=True)
M=S.Matrix
u=M([-A*S.sin(y),A*S.sin(x)])
w=S.sqrt(1-u.dot(u))
p=A**2*S.cos(x)*S.cos(y)
grad=lambda a:M([a.diff(t) for t in (x,y)])
div=lambda v:v[0].diff(x)+v[1].diff(y)
zero(div(u))
zero(u.jacobian((x,y))*u-grad(p))
zero(div(w*u)-A**3*S.sin(x)*S.sin(y)*(S.cos(x)-S.cos(y))/w)
a,b=S.symbols('a b')
U=M([a,b])
zero((S.sqrt(1-U.dot(U))*U).jacobian((a,b)).det()-(1-2*U.dot(U)))
print('Horizontal cancellation, remaining vertical force and traction derivative.')
m,n,k,h=S.symbols('m n k h')
D=M([[m,n],[k,h]])
zero((S.eye(2)+z*D).det()-1-z*D.trace()-z**2*D.det())
zero(D.adjugate()*D-S.eye(2)*D.det())
zero(S.trace(D*(S.eye(2)+z*D).inv())-S.diff(S.log((S.eye(2)+z*D).det()),z))
f=S.Function('f')(s)
g=S.Function('g')(s)
H=M([s+y*f,y]).jacobian((s,y))
L=M([[g*f,0],[g,0]])*H.inv()
zero(L-g/(1+y*f.diff(s))*M([f,1])*M([[1,-f]]))
zero(L.trace());zero(L.det());zero(L*L)
print('Area ratio, logarithmic derivative, row Jacobian, trace and nilpotence.')
E,l,r,t,Vx,Vy,Vz,G=S.symbols('E l r t Vx Vy Vz G')
f=2*(1-E)*s+E*s**2
h=(1-E)*s**2+E*s**3/3
W=M([h,s,1])
N=M([1,-f,s*f-h])
zero(W.diff(s).cross(W)-N)
X=M([s+y*f+z*h,y+s*z,z])
zero(X.dot(N)-s)
zero(X.jacobian((s,y,z)).det()-(1+y*f.diff(s)))
R=S.expand(N.dot(M([l,r,t]).cross(W)))
T=S.expand(N.dot(M([Vx,Vy,Vz]))+G*s)
zero(R.subs(E,0)-(r*(1-s**4)+(2*l-t)*s+(l-2*t)*s**3))
zero(R.coeff(s,0)-r)
zero(R.subs(r,0).coeff(s,5)+t*E**2/3)
zero(R.subs({r:0,t:0}).coeff(s,4)-2*l*E/3)
zero(T-Vx-(G-2*(1-E)*Vy)*s-((1-E)*Vz-E*Vy)*s**2-S.Rational(2,3)*E*Vz*s**3)
for ep,dim in [(0,1),(1,0)]:
    co=[c for p in (R,T) for c in S.Poly(p.subs(E,ep),s).all_coeffs()]
    mat=M(co).jacobian((l,r,t,Vx,Vy,Vz,G))
    assert 7-mat.rank()==dim
    if dim:zero(mat*M([0,0,0,0,S.Rational(1,2),0,1]))
print('Plane equations, coordinate determinant, rotation and tangency coefficients, endpoint generator counts.')
