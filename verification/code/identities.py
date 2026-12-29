"""Exact checks for Part I. No sampled data or earlier project code are used."""
import sympy as sy
from sympy import Matrix as M, symbols, sqrt, eye, diag, diff, trace, zeros, Rational as Q
from itertools import product

def eq(expr):
    if isinstance(expr,sy.MatrixBase):
        for entry in expr:
            eq(entry)
    elif sy.factor(expr)!=0:
        raise AssertionError(sy.factor(expr))

def variables(prefix):
    return M(3,3,symbols(prefix+'0:9'))
def sym(prefix):
    A=variables(prefix)
    return (A+A.T)/2

# Check the variation through contractions with an arbitrary spatial L.
# B and its inverse are each treated as a generic symmetric matrix when
# checking their respective first variations, with delta B^-1 = -B^-1 L-L^t B^-1.
B,K,L=sym('b'),sym('k'),variables('l')
a=M(symbols('a0:3')); D=a*a.T
H=B*D+D*B
dB=L*B+B*L.T
da=L*a
dK=-K*L-L.T*K
for change,T in [(trace(dB),B),(trace(dK),-K),(2*a.dot(da),D),
                 (da.dot(B*a)+a.dot(dB*a+B*da),H)]:
    eq(change-2*trace(T.T*L))
print('1. All four first variations agree with the elastic stress.')

# Represent each polynomial law by the 34 coefficients of its nonconstant terms.
X,Y,s,j=symbols('X Y s j',real=True)
V=(X,Y,s,j)
mon=[powers for powers in product(range(4),repeat=4) if 1<=sum(powers)<=3]
assert len(mon)==34
def vec(W):
    q=sy.Poly(sy.expand(W),*V)
    return M([q.coeff_monomial(i) for i in mon])
iso=[X,Y,(X**2-Y**2)/2,X*Y,(X**3-3*X*Y**2)/6,(3*X**2*Y-Y**3)/6]
sixteen=iso+[s,X*s,s**2,X**2*s,X*s**2,s**3,j,X*j,j**2,X*j**2]
twenty=iso+[s,s**2,s**3,X*s,Y*s,X*s**2,Y*s**2,(X**2+Y**2)*s,j,j**2,j**3,X*j,Y*j,X*j**2]
# Totals include all six isotropic laws. The lists are not nested.
for group,counts in [(iso,(2,2,2)),(twenty,(4,8,8)),(sixteen,(4,6,6))]:
    degrees=[sy.Poly(F,*V).total_degree() for F in group]
    assert tuple(degrees.count(i) for i in range(1,4))==counts
assert set(twenty)-set(sixteen)=={Y*s,Y*s**2,Y*j,j**3,(X**2+Y**2)*s}
assert set(sixteen)-set(twenty)=={X**2*s}
def annihilator(table):
    m=M.hstack(*map(vec,table))
    assert m.rank()==len(table)
    return M.hstack(*m.T.nullspace()).T
n6,n16,n20=map(annihilator,[iso,sixteen,twenty])
x0,y0,s0,j0,p,q,t=symbols('x0 y0 s0 j0 p q t',real=True)
x,y,h,k=X-x0,Y-y0,s-s0,j-j0
eq(n6*vec((x+sy.I*y)**3))
# Pure X powers of degree 2 and 3 have been established by the isotropic proof.
n16iso=annihilator(sixteen+[X**2,X**3])
eq(n16iso*vec((x+t*h)**3))
assert any(c!=0 for c in n16*vec(X**2))
eq(n16*vec(x*k**2))
U=p*x+q*y
W=-q*x+p*y
eq(U**2+W**2-(p**2+q**2)*(x**2+y**2))
n20iso=annihilator(twenty+[X**2+Y**2])
assert any(c!=0 for c in n20*vec(X**2+Y**2))
eq(n20iso*vec((U**2+W**2)*h))
for form in [h**3,U*h**2,W*h**2,x*k**2,k**3]:
    eq(n20*vec(form))
# Guard against accidentally assuming both individual cubics in the 20-law proof.
assert any(c!=0 for c in n20*vec(X**2*s))
assert any(c!=0 for c in n20*vec(X*Y*s))
print('2. Polynomial counts, linear independence, centered tests and the paired square pass.')

# The force curl of a centered cubic uses three first spatial derivatives of
# readings. Derive it directly for linear readings and a generic symmetric tensor pair.
xyz=M(symbols('r0:3'));g=M(symbols('g0:3'));v=M(symbols('v0:3'))
def div(T,axes):
    return M([sum(diff(T[i,k],axes[k]) for k in range(3)) for i in range(3)])
def curl(f,ax):
    return M([diff(f[(i+2)%3],ax[(i+1)%3])-diff(f[(i+1)%3],ax[(i+2)%3]) for i in range(3)])
u0=g.dot(xyz); w0=v.dot(xyz)
eq(curl(div(u0**2*B/2,xyz),xyz)-g.cross(B*g))
eq(curl(div(w0**2*B/2+u0*w0*K,xyz),xyz)
   -(v.cross(B*v)+g.cross(K*v)+v.cross(K*g)))
eq(H*g-(a*(a.dot(B*g))+B*a*(a.dot(g))))
print('3. Cartesian differentiation verifies the two centered curl formulas.')

# Check forces by Cartesian differentiation. No cylindrical divergence routine
# is called. Use rotation covariance to express the general radial tensor at
# (r,0,z), where the Cartesian axes coincide with the physical basis.
x,y,z=symbols('x y z',real=True)
rho=sqrt(x*x+y*y)
C=M([[x,-y,0],[y,x,0],[0,0,rho]])/rho
r=symbols('r',positive=True)
F=[sy.Function(label)(r) for label in ['rr','rt','rz','tt','tz','zz']]
u,w,b,v,t,d=F
P=M([[u,w,b],[w,v,t],[b,t,d]])
axes=[x,y,z]
force=div(C*P.subs(r,rho)*C.T,axes)
axis={x:r,y:0}
eq(force.subs(axis).doit()-M([diff(u,r)+(u-v)/r,diff(w,r)+2*w/r,diff(b,r)+b/r]))
eq(curl(force,axes).subs(axis).doit()-M([0,-diff(diff(b,r)+b/r,r),diff(r*diff(w,r)+2*w,r)/r]))
print('4. Cartesian divergence and curl of a general radial polar tensor pass.')

# Spiral example directly in Cartesian coordinates, at arbitrary x,y, x^2+y^2>1.
t=x*x+y*y;R2=t-1
er=M([x,y,0]);et=M([-y,x,0]);ez=M([0,0,1])
Bw=(R2/t*er*er.T+t/R2*et*et.T)/t+ez*ez.T
Dw=(R2/t*er*er.T+er*et.T+et*er.T+t/R2*et*et.T)/(2*t)
eq(trace(Bw)-3-1/(t*(t-1)))
eq(curl(div(Dw,axes),axes))
eq(curl(div(trace(Dw)*Bw+trace(Bw)*Dw,axes),axes)-M([0,0,4/R2**3]))
Ft=M([[1,0,0],[1,1,0],[0,0,1]])
a=Ft*M([1,1,0])/sqrt(2);Bt=Ft*Ft.T
eq(M([trace(Bt),trace(Bt.inv()),a.dot(a),a.dot(Bt*a)])-M([4,4,Q(5,2),Q(13,2)]))
A,G,I,J=symbols('WX WY Ws Wj')
T=A*Bt-G*Bt.inv()+I*a*a.T+J*(Bt*a*a.T+a*a.T*Bt)
eq(div(C*T*C.T,axes)-((T[0,0]-T[1,1])*er+2*T[0,1]*et)/t)
print('5. Exact Cartesian checks of widening under s and Xs, and of turning under arbitrary law coefficients.')

u,w,v,b,A,B,C0,D0,xi=symbols('u w v b A B C D xi')
block=M([[u,w],[w,v]])
d=M([u-v,2*w])
eq(M.hstack(d,block*d).det()+w*((u-v)**2+4*w**2))
eq(-block.inv()-(block-(u+v)*eye(2))/block.det())
P=A+B/r**2
eq(diff(r*diff(P,r)+2*P,r))
b0=symbols('b0:3',positive=True)
sq=[]
for i in range(3):
    c,d,e=b0[i],b0[(i+1)%3],b0[(i+2)%3]
    sq.append(c*(j-(d+e)*s+d*e)/((c-d)*(c-e)))
for exponent,value in [(-1,1),(0,s),(1,j)]:
    eq(sum(a*c**exponent for a,c in zip(sq,b0))-value)
assert sy.Poly((b0[0]+b0[1])**2*sq[0]*sq[1],j).degree()==2
eq(D0*(A+B*xi)-B*(C0+D0*xi)-(A*D0-B*C0))
print('6. Rotating-block determinant, inverse, radial shear, component moments and elimination pass.')

# Tangential redraw. The symbols below are coordinate values at one
# radius. Since the two radial shears vanish identically in these values,
# their radial derivatives vanish for arbitrary smooth profiles as well.
k,c,d=symbols('k c d',positive=True)
B=diag(1/k,k,1)
for a in [M([0,sqrt(k)*c,d]),M([1/sqrt(k),0,0])]:
    T=A*B-G*B.inv()+I*a*a.T+J*(B*a*a.T+a*a.T*B)
    eq(T[0,1]);eq(T[0,2])
eq((k*c**2+1-c**2)-(1+(k-1)*c**2))
print('7. Both radial shears vanish for the radial and cylinder-tangent drawings.')
print('These are identity checks. Smooth existence, density, localization and classification are mathematical arguments.')
