"""Exact local consistency checks. No Cauchy existence conclusions are inferred."""
from sympy import Matrix, symbols, hessian, Poly, eye, Rational, expand, zeros, sqrt, simplify
x,y,z=coords=symbols("x y z")
X=Matrix(coords)
def grad(p):
    return Matrix([p.diff(x) for x in coords])
def divergence(V):
    return V.jacobian(X).trace()
def curl(V):
    F=V.jacobian(X)
    return Matrix([F[2,1]-F[1,2],F[0,2]-F[2,0],F[1,0]-F[0,1]])
def zero(M):
    assert all(simplify(e)==0 for e in M)
# A helicoid seen in Cartesian coordinates. Use the derivative of angle directly.
c=symbols('c',real=True)
R=x*x+y*y
w=Matrix([-y/R,x/R,c])
pressure_grad=grad(1/R+c*c)/(2*(1/R+c*c))
zero(curl(w))
assert simplify(divergence(w/(1/R+c*c)))==0
P=w*w.T/(1/R+c*c)
zero(Matrix([divergence(P[:,i]) for i in range(3)])-pressure_grad)
assert simplify(w.dot(pressure_grad))==0
# The radial extent of the smooth non-twisting bands is not assumed.
r=symbols("r",positive=True)
assert simplify((c*r/(1+(c*r)**2))/r-c/(1+(c*r)**2))==0
print('Helicoid: closed gradient, flux, pressure force and zero spreading.')
# Motion-kernel test at and off an axis. The order j+1 may be necessary.
v1,v2,v3,g,s1,s2,s3,L,M=vars9=symbols("v1 v2 v3 g s1 s2 s3 L M")
rigid=Matrix([v1,v2,v3])+Matrix([s1,s2,s3]).cross(X)
for at_axis in [False,True]:
    for l in [1,2,4]:
        p=R**l if at_axis else (R-1)**(2*l+1)
        j=2*l if at_axis else 2*l+1
        q=rigid.dot(grad(p))
        if not at_axis:q=q.subs(x,1+x)
        rows=Poly(q,*coords).terms()
        def rank(k):
            coeff=[e for mon,e in rows if sum(mon)<=k]
            return Matrix(coeff).jacobian([v1,v2,v3,s1,s2,s3]).rank() if coeff else 0
        assert rank(j+1)==4
        if not at_axis:assert rank(j)<4
print('Cylindrical pressure tests: a two-dimensional motion kernel through degree j+1.')
# Differentiate a nonorthogonal pair without using the reciprocal-basis formula.
q=Matrix(symbols('P0:3')); t=Matrix(symbols('Q0:3'))
w=q.cross(t)
F=w/w.dot(w)
for P,Q in [(Matrix([1,2,3]),Matrix([2,0,1])),(Matrix([0,2,3]),Matrix([1,-2,0]))]:
    S=Matrix.hstack(P,Q)
    dual=S*(S.T*S).inv()
    val=dict(zip(list(q)+list(t),list(P)+list(Q)))
    G=F.subs(val)
    for i,v in enumerate((q,t)):
        L0=F.jacobian(v).subs(val)
        assert L0==L0.T==-G*dual[:,i].T-dual[:,i]*G.T
    assert P.cross(Q).dot(G)==1
print('Normal evolution: both Jacobians, reciprocal vectors and volume factor.')
# In the D,T frame, the derivative columns of N differ only in magnitude.
A,B,a,b=symbols('A B a b')
N=Matrix([1,1])/sqrt(2)
J=Matrix([-1,1])/sqrt(2)
jac=J*Matrix([[a/A,b/B]])
zero(jac*N+jac.trace()*N-Matrix([-a/A,b/B]))
Av,Bu=-a*B,b*A
zero(Matrix([Av,A*b])-Matrix([-B*a,Bu]))
assert expand(-Av+A*b-(Bu+B*a))==0  # d chi is closed after factoring exp(-p)
assert expand(Av+A*b-(Bu-B*a))==0   # d phi is closed after factoring exp(p)
print("Planar controls: mixed derivatives, both closed forms and Cartesian force in a rotated basis.")
# Cubic jet obstruction for the similarity group, allowing both affine freedoms.
phi=y*y/2+y*z+y**3/3+y**2*z/2+x*(1+y-y*z)+x*x*(1-2*y-3*z)/2-2*x**3/3
G=grad(phi)
H=hessian(phi,coords)
eq=G.dot(G)*H.trace()-2*G.dot(H*G)
assert all(sum(mon)>=2 for mon,e in Poly(eq,*coords).terms() if e)
O={x:0,y:0,z:0}
N=G.subs(O)
jac=(eye(3)-N*N.T)*H.subs(O)
assert N==Matrix([1,0,0]) and jac*N==Matrix([0,1,0]) and jac.trace()==1
pol=Poly(G.dot(rigid+g*X)-L*phi-M,*coords)
T=Matrix([pol.coeff_monomial(i) for i in [1,x,y,z,x*x,x*y,x*z,y*y,y*z]]).jacobian(vars9)
assert T.det()==-Rational(3,2)
print("Cubic potential: scalar equation through linear terms, bending, spreading and determinant -3/2.")
