"""Differentiate the unit field along orthonormal coordinate directions.
Compute div(N tensor N) by differentiating the dyad in the moving basis.
"""
import sympy as s
f,g,w=s.symbols("f g w");p,q,z=s.symbols("f1 g1 w1")
r,m,l=s.symbols("r m l")
N=s.Matrix([f,g,w]);U=s.Matrix([p,q,z])
def check(*items):
    for a in items: assert s.cancel(a)==0,a
def force(cols):
    return sum(((v*N.T+N*v.T)[:,j] for j,v in enumerate(cols)),s.zeros(3,1))
def dot(x):return sum(x.diff(h)*v for h,v in zip(N,U))
Z=s.zeros(3,1);angle=s.Matrix([-g,f,0])
# Two translations. Components f,g,w here are in planar, planar, normal order.
check(*(force([Z,Z,U])-s.Matrix([dot(f*w),dot(g*w),dot(w*w)])))
# Cylindrical variables
D=force([U,angle/r,Z])
check(D[0]-dot(f*f)-(f*f-g*g)/r,D[1]-dot(f*g)-2*f*g/r,D[2]-dot(f*w)-f*w/r)
C,B,dr,dc=s.symbols("C B dr dc")
S=dr/2+C/r**2
T=dc*r/2+B/r
check(S.diff(r)+2*S/r-dr/r,T.diff(r)+T/r-dc)
L=g-m*f
D=force([-m*U,U+angle,Z]) # times r
check(D[0]+m*D[1]-dot((f+m*g)*L)-f*f+g*g-2*m*f*g,
      D[1]-dot(g*L)-2*f*g,D[2]-dot(w*L)-f*w)
# Spherical variables, with l=cot u. Columns are multiplied by radius.
D=force([Z,U+s.Matrix([-g,f,0]),s.Matrix([-w,-l*w,f+l*g])])
check(D[0]-dot(f*g)-3*f*f+N.dot(N)-l*f*g,
      D[1]-dot(g*g)-3*f*g-(g*g-w*w)*l,
      D[2]-dot(g*w)-3*f*w-2*g*w*l)
s0,v,t=s.symbols("s v t")
check(s.Matrix([s0*v,s0*t,(s0*s0+v*v+t*t)/2]).jacobian([s0,v,t]).det()-s0*(s0*s0-v*v-t*t))
print('Plane, cylinder, spiral and cone equations and profile determinant passed')
# Polar and label exponents
j,n,Y,G,H,u,K=s.symbols("j n Y G H u K")
d=-3/(j+3)
M=2+2*d
check(3/d+3+j,(M-2)/2-d,
      M.subs(j,2*n+1)-(2*n+1)/(n+2),
      (2*M-1)-(j-1)*(2-M)/2,1/d+1+j/3)
Q=s.symbols("Q")
hp=M+1-3*Y-K*G
kp=-(3*Y/G+2*K)*H*u**j
check(hp-G-(M+1-3*Y-(1+K)*G),kp/u**j-(j+1)*H+(3*Y/G+2*K+j+1)*H)
# B Y^2 - Y + h^2=0 verifies the algebraic root
R=(1+s.sqrt(1-4*Q*(u*G)**2))/(2*Q)
check(Q*R**2-R+(u*G)**2)
# The leading axis order of twist computed from spherical curl
# rho tau=f*(w'+cot(u)w)-g*w+w*(g-f') for theta-independent components.
beta=s.symbols("beta")
check((1/d).subs(j,1)+4/s.Integer(3), (1/(d+1)).subs(j,1)-4)
print('Axial and focus sequences agree, first polar exponent and normalization passed')
