"""Local comparisons in Sections 2.2, 2.3 and 23.2.
These checks concern example fields and algebraic identities. They do not
check exhaustion, differentiability at joins, or any theorem about PDEs.
"""
import sympy as s

def zero(expression):
    for value in (expression if isinstance(expression,s.MatrixBase) else [expression]):
        if s.factor(s.simplify(value)) != 0:
            raise ArithmeticError(value)

x,y,z = xyz = s.symbols('x y z',real=True)
def div_tensor(T):
    return s.Matrix([sum(T[i,j].diff(xyz[j]) for j in range(3)) for i in range(3)])
def div(A):
    return A.jacobian(xyz).trace()
def grad(g):
    return s.Matrix([g.diff(u) for u in xyz])
def curl(A):
    return s.Matrix([A[2].diff(y)-A[1].diff(z),
                     A[0].diff(z)-A[2].diff(x),
                     A[1].diff(x)-A[0].diff(y)])
def pair(a,b):
    return a*b.T+b*a.T

# Vary the three stretch ratios subject only to det F = 1.
l1,l2 = s.symbols('l1 l2',positive=True)
F = s.diag(l1,l2,1/(l1*l2))
B = F*F.T
beta = s.Function('beta')(l1*l2*z)
N = s.Matrix([s.cos(beta),s.sin(beta),0])
a = F*N
tensors = B,-B.inv(),a*a.T,pair(a,B*a),pair(a,B.inv()*a)
for T in tensors:
    T = s.Function('arbitrary')(z)*T
    zero(div_tensor(T)-grad(T[2,2]))
print("Layered block. All five stress terms balance separately at any diagonal stretch.")

# Vertical entries of Figure 31. The symmetry equations for the constant
# term and selected Taylor coefficients of the disk data already have
# full rank. Pressure may drift at a constant rate. Test all similarities.
amplitude=s.symbols('a',positive=True)
p0=amplitude*(s.cos(x)+s.cos(y))
e3=s.Matrix([0,0,1])
bend=grad(p0)
zero(bend.subs({x:s.pi/2,y:0})+s.Matrix([amplitude,0,0]))
zero(p0.subs({x:-y,y:x},simultaneous=True)-p0)
variables=s.symbols('vx vy vz wx wy wz scale drift')
v=s.Matrix(variables[:3])
omega=s.Matrix(variables[3:6])
scale,c=variables[-2:]
q=s.Matrix([x,y,0])
K=v+omega.cross(q)+scale*q
arrow=bend*K[2]-omega.cross(e3)
pressure=bend.dot(K)-c
def jet(f,i=0,j=0):
    return f.diff(x,i).diff(y,j).subs({x:0,y:0})
rows=s.Matrix([jet(arrow[0]),jet(arrow[1]),jet(arrow[0],1),
                jet(pressure),jet(pressure,1),jet(pressure,0,1),
                jet(pressure,2),jet(pressure,3,1)])
A=rows.jacobian(variables)
zero(rows-A*s.Matrix(variables))
zero(A.det()**2-4*amplitude**10)
print("Vertical entries. Correct bend, quarter-turn invariance and rank eight at the center for every positive amplitude.")

# Plane area carried by straight fibers between parallel cuts.
M=s.Matrix(2,2,s.symbols('m0:4'))
zero((s.eye(2)+z*M).det()-1-z*M.trace()-z**2*M.det())
print("Straight bundle. The two area coefficients are the trace and determinant of the slope derivative.")

# On a two-eigenvalue subspace the inverse contributes no new tensor.
b1,b2 = s.symbols('b1 b2',positive=True)
a = s.Matrix(s.symbols('a0:3'))
for C in [s.diag(b1,b2,b2),s.diag(b1,b1,b2),s.diag(b1,b1,b1)]:
    # In the last case use the double root b1.
    u,v=C[0,0],C[2,2]
    zero(u*v*pair(a,C.inv()*a)-2*(u+v)*a*a.T+pair(a,C*a))
# A tangential direction at three distinct stretches.
a = s.Matrix([a[0],a[1],0])
C = s.diag(b1,b2,1/(b1*b2))
zero(b1*b2*pair(a,C.inv()*a)-2*(b1+b2)*a*a.T+pair(a,C*a))
print("Inverse tensor identity. Two principal directions, including coincident eigenvalues.")

# Cartesian check of the same helical bundle in both Euler descriptions.
h = s.Symbol('h',real=True)
d = x*x+y*y+h*h
V = s.Matrix([-y,x,h])
N = V/s.sqrt(d)
U = V/d
p = -s.log(d)/2
zero(N.dot(N)-1)
zero(div(N))
zero(N.jacobian(xyz)*N-grad(p))
zero(div_tensor(N*N.T)-grad(p))
zero(d*(U*U.T)-N*N.T)
zero(div(d*U))
zero(d*(U.jacobian(xyz)*U)-grad(p))
zero(curl(U)-(2*h/d)*U)
zero(V.dot(grad(2*h/d**2)))
zero(N.dot(curl(N))-2*h/d)
zero(2*d*U.dot(U)-2)
zero(2*d*(U[0]**2+U[1]**2)-1-(x*x+y*y-h*h)/d)
zero(U.subs(h,0)-grad(s.atan(y/x))) # A local angle on x > 0.
zero((d*U.dot(U)).subs(h,0)-1)
print("Helical bundle. Both Euler balances, signed twist, transport, transverse sonic cylinder and unit electrical power.")
