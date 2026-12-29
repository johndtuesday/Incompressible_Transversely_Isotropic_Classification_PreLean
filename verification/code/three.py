"""Cartesian checks for the three-generator theorem and its drawings."""
import sympy as S
from sympy import Matrix as M, sin,cos,log,sqrt,eye,symbols
x,y,z=S.symbols('x y z',real=True)
X=M([x,y,z])
ex,ey,ez=[S.eye(3)[:,i] for i in range(3)]
def zero(x):
    for f in x if isinstance(x,S.MatrixBase) else [x]:
        assert S.simplify(S.trigsimp(f))==0,f
def vec(a):return M(symbols(a+'0:3'))
def skew(v):return M.hstack(*(v.cross(w) for w in (ex,ey,ez)))
def force(N):
    P=N*N.T
    return sum((P[:,i].diff(X[i]) for i in range(3)),S.zeros(3,1))
def grad(p):return M([p]).jacobian(X).T
v,w,o,n=map(vec,('v','w','o','n'))
g,h=symbols('g h')
A=g*eye(3)+skew(o); B=h*eye(3)+skew(n)
K=v+A*X; L=w+B*X
zero(K.jacobian(X)*L-L.jacobian(X)*K-(A*w-B*v+skew(o.cross(n))*X))
B0=M(3,3,symbols('b0:9'))
zero(o.cross(B0*n)-n.cross(B0*o)-(B0.trace()*eye(3)-B0.T)*o.cross(n))
R=B0+B0.T-B0.trace()*eye(3)
eq,_=S.linear_eq_to_matrix(list(R),list(B0))
assert eq.rank()==6
zero(R.subs(dict(zip(B0,skew(v)))))
print('Generator signs and center identity passed. The translation-free closure leaves three skew parameters.')
a,b,d=S.symbols('a b d',real=True)
r=sqrt(x*x+y*y)
er=M([x,y,0])/r; et=ez.cross(er)
N=a*er+b*et+d*ez
F=force(N)
zero(F-((a*a-b*b)*er+2*a*b*et+a*d*ez)/r)
zero(F[2].diff(x)-F[0].diff(z)+a*d*x/r**3)
zero(F-grad((a*a-b*b)*log(r)+2*a*b*S.atan(y/x))-a*d*ez/r)
J=N.jacobian(X)
zero(J*v-v.dot(et)*(a*et-b*er)/r)
for U,V in [(ez,0*ez),(ez.cross(X),ez),(X,0*ez)]:
    zero(J*U-V.cross(N))
print('Axis family passed in Cartesian coordinates, including the obstruction, potentials and all three generators.')
theta=S.Function('theta')(x)
N=-sin(theta)*ey+cos(theta)*ez
zero(force(N))
J=N.jacobian(X)
zero(J*v-v[0]*theta.diff(x)*ex.cross(N))
zero(J*(g*X+v[0]*ex+o[0]*ex.cross(X))-o[0]*ex.cross(N)
     -((g*x+v[0])*theta.diff(x)-o[0])*ex.cross(N))
q,c,x0=symbols('q c x0',nonzero=True)
for u,rate in [(q*x,q),(c*log(x-x0),c/(x-x0)),(c*log(x0-x),c/(x-x0))]:
    zero(u.diff(x)-rate)
# Killing the translation in a tilted stack forces the transverse part affine.
V=M([a,-d*sin(theta),d*cos(theta)])
zero(force(V)-a*V.diff(x))
print('Stack force, turning generator, both logarithmic sides and the tilted-stack test passed.')
# A single rotating dilation cannot hide a second transverse translation.
K=X;L=M([v[0],v[1],0])+ez.cross(X)
zero(K.jacobian(X)*L-L.jacobian(X)*K-M([v[0],v[1],0]))
print('A transverse offset of the axis would supply a second translation.')
