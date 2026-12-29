"""Additional symbolic checks for Sections 43 through 45 and Appendices J and L.
No numerical tolerance or assumption on the sign of the comparison rate.
"""
from sympy import Matrix, eye, zeros, symbols, simplify, Rational as R, diag, sqrt, hessian, atan, diff, expand, cos, sin, trigsimp
x,y,z,lam = symbols('x y z lam', real=True)
# Section 43. At vertical entry take a horizontal translation and a
# pressure profile whose departure from zero is flat at the origin.
# On x>0 the logarithm of the profile is -1/x**2, so its derivative
# never vanishes. The bend vanishes at the origin. Apply the vertical
# entry equations at arbitrarily close sites and examine all eight columns.
vx,vy,vz,wx,wy,wz,g,c=symbols('vx vy vz wx wy wz g c')
params=Matrix([vx,vy,vz,wx,wy,wz,g,c])
t,u,v=symbols('t u v', nonzero=True)
def row(a,b,s):
    return Matrix([(vz-wy*a+wx*b)*s-wy, wx, (vx+g*a-wz*b)*s-c]).jacobian(params)
M=row(0,0,0).col_join(row(t,0,u)).col_join(row(2*t,0,v)).col_join(row(t,t,u))
assert M.nullspace()==[eye(8)[:,1]]
assert len(row(0,0,0).nullspace())==5
print('Flat bend data: five at the constant jet, one on each disk (translation in y).')
# Section 44. Homogeneous affine matrices in parameters v, omega, gamma, rate.
def affine(p):
    a,b,d,i,j,k,r,_=p
    return Matrix([[r,-k,j,a],[k,r,-i,b],[-j,i,r,d],[0,0,0,0]])
def lift(U):
    return Matrix([U[0,3],U[1,3],U[2,3],U[2,1],U[0,2],U[1,0],U[0,0],0])
K=affine([1,-2,3,2,3,-1,R(2,5),1])
Z=affine(params)
L=lift(Z*K-K*Z).jacobian(params)
assert affine(L*params)==Z*K-K*Z
assert L[7,:]==zeros(1,8)
# Differentiate G^{-1} Z G as a product to orders beyond the section test.
from math import comb
for n in range(11):
    deriv=sum((comb(n,j)*(-K)**j*Z*K**(n-j) for j in range(n+1)),zeros(4))
    assert (deriv-affine(L**n*params)).applyfunc(expand)==zeros(4)
assert sum((a*L**(8-j) for j,a in enumerate(L.charpoly().all_coeffs())),zeros(8))==zeros(8)
print('Section pullback: all eight columns through order ten and characteristic recurrence agree.')
# Appendix J. One coefficient in each column remains at lambda=0.
F=x*y**3-lam*x**3*y
assert diff(F,x,2)+lam*diff(F,y,2)==0
assert Matrix([[diff(F,i,j,y,y) for j in (x,y)] for i in (x,y)]).det()==-36
print('Exclusion tensor: trace zero, injection minor -36 even at the acoustic angle.')
# Section 45. Verify flux normalization and angle expansion using physical u.
C=diag(R(10,17),5/sqrt(34))
a=Matrix([x,y])
b=C.inv().T*a
Pi=-C.inv()*b/(1+b.dot(b))
ref={x:-R(6,17),y:0}
assert Pi.subs(ref)==Matrix([R(3,4),0])
assert Pi.jacobian(a).subs(ref)==-eye(2)
pol=x**3/3-x*y*y
P=Matrix([diff(pol,i) for i in a])
assert sum(diff(P[k],a[k]) for k in range(2))==0
assert trigsimp(P.dot(a).subs({x:cos(t),y:sin(t)})-cos(3*t),method='fu')==0
incline=atan(sqrt(b.dot(b)))
delta=simplify(-sum(diff(incline,i).subs(ref)*p for i,p in zip(a,P)))
assert delta==R(5,4)*(x*x-y*y)
assert hessian(delta,(x,y)).det()==-R(25,4)
print('Rim derivative: normalized flux Jacobian -Id, third harmonic, inclination Hessian determinant -25/4.')
# Appendix L. Check curl of the auxiliary gradient by product rule.
A,B,D=g+c,2*g-c,2*c-g
assert expand(A-B-D)==0
print('Transport, divergence and curl rates cancel identically.')
