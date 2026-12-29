"""Independent checks on the worked comparisons in the text. Run in the source root."""
import math
import sympy as s
from sympy import Matrix as M

x,y,z,gamma,k=s.symbols('x y z gamma k',real=True)
P=M([x,y,z])
ex,ey,ez=s.eye(3).columnspace()
def equal(a,b):
    assert s.simplify(a-b)==0, a-b
def same(a,b):
    for c in a-b:
        equal(c,0)
def bracket(L,K):
    return K.jacobian(P)*L - L.jacobian(P)*K

# Material step and cut normal at the marked point.
F=M([x+s.Rational(42,100)*y+y**2/4,y,z]).jacobian(P).subs(y,0)
equal(F.det(),1)
same(F*ey,ey+s.Rational(42,100)*ex)
same(F.inv().T*ey,ey)
print('Figure 4. The initially normal line inclines while the cut normal stays fixed.')

# Numerical directions in Figure 11 use the same rotation and one scale.
nu=M([85000,52678]).normalized()
Q=nu.row_join(M([-nu[1],nu[0]]))
t=M([s.Rational(11,10),-s.Rational(12,100)])
pressure=M([-s.Rational(9,10),0])
elastic=Q.T*t-pressure
same(Q*(elastic+pressure),t)
equal(Q.det(),1)
equal((elastic+pressure).dot(elastic+pressure),t.dot(t))
print('Figure 11. Resolving and recombining the two forces preserves the traction.')

# Inflated cylinders. Set R^2 = r^2-1 and beta = pi/4.
r=s.symbols('r', positive=True)
R2=r**2-1
cc=R2/(R2+r**2)
equal((-s.log(R2)/2).diff(r), -r/R2)
equal((-s.log(2*r**2-1)/4).diff(r), -r*cc/R2)
angles=[round(math.degrees(math.atan(math.hypot(R,1)/R)),1) for R in (1.12,1.91)]
assert angles==[53.3,48.5]
print('Figure 15 experiment. Both pressure differences differentiate correctly. Material angles', angles)

R=M([-y,x,0])
v=M(s.symbols('v:3',real=True))
omega=M(s.symbols('w:3',real=True))
K=v+gamma*P+omega.cross(P)
A=K.jacobian(P)
equal(A.trace(),3*gamma)
same(M([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]]),2*omega)
same(bracket(ex,R),ey)
same(bracket(ez,P+k*R),ez)
same(bracket(v+R,P),v)
radius=s.sqrt(x*x+y*y)
same(bracket(M([x,y,0])/radius,R/radius),-R/radius**2)
print('Comparison fields. Divergence, curl and ordered brackets agree, including the cylindrical frame.')

# Fixed rise per radian 1/2, with the normalization in Section 28.
K2=R+ez/2
f=K2.dot(K2)
N=K2/s.sqrt(f)
p=-s.log(f)/2
equal(N.dot(N),1)
equal(N.jacobian(P).trace(),0)
same(N.jacobian(P)*N,M([p.diff(u) for u in P]))
same(s.exp(-p)*N,K2)
for field in (R,K2):
    same(N.jacobian(P)*field,ez.cross(N))
print('Figure 41. Both fields copy the layout. Only the screw coincides with the mass flux.')

# The sonic condition and the traction roots, with a normal cosine of either sign.
rho=s.symbols('rho',positive=True)
w=s.symbols('w',real=True)
speed=1/s.sqrt(rho)
cs2=(s.log(rho)/2).diff(rho)
traction_squared=w**2*(1-w**2)
equal(1-4*traction_squared,(w**2*speed**2/cs2-1)**2)
for a in (s.pi/6,s.pi/3):
    equal(traction_squared.subs(w,s.cos(a)),s.Rational(3,16))
print('Section 38. The traction discriminant is the square of the normal Mach number squared minus one.')
