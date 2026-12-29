"""Reproduce local identities used to connect Sections 1 and 2.
All symbols are dimensionless except in the separate energy-density example.
"""
import sympy as s

def zero(expr):
    if s.simplify(expr) != 0:
        raise ArithmeticError(expr)

# Figure 1. Radial and circumferential components of a material line element.
R = s.symbols('R', positive=True)
def ratio(r, theta):
    return s.cancel(r * s.diff(theta, R) / s.diff(r, R))

a = ratio(s.sqrt(R**2 + 1), s.log(R))
b = ratio(R, 2*s.log(R))
zero(a.subs(R, 1) - b)
zero(b-2)
zero(s.diff(a, R) + 2/R**3)
print("The two slopes agree at the inner circle. Only the widened sector has decreasing slope.")

# Choose the first reference direction along N. F is arbitrary here.
F = s.Matrix(3, 3, s.symbols('f:9'))
C = F.T*F
zero((C*C)[0,0] - C[0,0]**2 - sum(F[:,0].dot(F[:,j])**2 for j in [1,2]))
print("The two squared transverse dot products sum to I5 minus I4 squared.")

# Slip lines. Components of the director gradient in a right-handed plane frame.
t, x, y = s.symbols('t x y', real=True)
u, v = s.Matrix([s.cos(t),s.sin(t)]), s.Matrix([-s.sin(t),s.cos(t)])
dpsi = s.Matrix([x,y])
dp = (u*u.T).diff(t)*dpsi
for sign in [1,-1]:
    zero((u+sign*v).dot(dp-sign*dpsi))
print("Both signed Hencky relations hold in the stated quarter-turn convention.")

rho, ref, mach, A, c = s.symbols('rho ref mach A c', positive=True)
spread = s.Symbol('spread', nonzero=True)
P = s.log(rho)/2
speed2 = 1/rho
zero(speed2/s.diff(P,rho) - 2)
zero(s.diff(-speed2/2, rho) - s.diff(P, rho)/rho)
# Differentiate along N. Continuity determines the directional density rate.
rate = -2*rho*spread
zero((s.diff(s.sqrt(rho),rho)*rate + s.sqrt(rho)*spread))
eq = (speed2/mach**2)*rate + spread
assert s.solve(eq, mach) == [s.sqrt(2)]
print("Continuity and longitudinal balance select Mach sqrt(2) when spreading is nonzero.")
print("The logotropic enthalpy cancels kinetic energy per mass.")
# A separate relativistic constitutive calculation with rest-mass density rho.
E = rho*c**2 - A*(s.log(rho/ref)+1)
zero(s.diff(E/rho, rho) + A*s.log(rho/ref)*s.diff(1/rho, rho))
print("The proposed cosmological energy density satisfies the isentropic differential identity.")

q = s.Matrix(s.symbols('q:3',real=True))
Q = q.dot(q)
J = (q/Q).jacobian(q)
for val in Q*J - (s.eye(3)-2*q*q.T/Q):
    zero(val)
for val in J*q + q/Q:
    zero(val)
zero(J.det() + 1/Q**3)
print("The scaled reciprocal-gradient flux derivative reflects in the plane normal to the gradient.")
