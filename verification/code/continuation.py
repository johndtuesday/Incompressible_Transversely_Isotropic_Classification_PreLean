"""Independent local identities for Sections 47-48 and items 136-148.
This checks equations and scalings. No symbolic test establishes an existence estimate.
"""
import sympy as S
from sympy import Matrix as M
def zero(x):
    z=S.cancel(x)
    assert z==0,S.factor(z)
def vanish(x):
    for z in x: zero(z)
def deriv(expr, mapping):
    return sum(expr.diff(key)*value for key,value in mapping.items())
r,m,A,R,x,y,z,G,c,ym,xm=S.symbols('r m A R x y z G c ym xm')
# Frame of Appendix K. r=cot(theta). Do not divide by twist or by the turning.
q=r+1/r
l=1/r-r
ab=1/q
a2=r/q
b2=1/(1+r*r)
rate=lambda expr: -(1+r*r)*expr.diff(r)
D=q*c+(1/r-2*r)*G
B=2*z+D+l*m
n=ab*(A+y)+2*a2*x-R
u=z+(G+c+m)/r
v=-a2*y+2*ab*x+b2*A
dx={x:G*y+x*z,y:-G*x+A*z,z:-x*x-A*y,r:-(1+r*r)*m,m:xm}
dy={x:-x*y+G*z,y:x*x+B*z,z:-G*x-B*y,r:-(1+r*r)*n,m:ym}
H=(dy[z]+(G+c+m)*(1+r**(-2))*n-v.diff(x)*dx[x]-v.diff(y)*dx[y]-rate(v)*m-2*x*c-(A+y)*u-(B+z)*v)/b2
J=G*G+x*x+A*A-y*A+(B+z)*B+rate(D)*m+rate(l)*m*m
dx.update({A:H+q*ym,R:(-z-2*u-r*(2*c-G))*R})
dy[A]=J+l*xm
zero(deriv(v,dx)-deriv(u,dy)+2*x*c+(A+y)*u+(B+z)*v)
zero(deriv(B,dx)-dy[A]+G**2+3*x*x+(A+y)*A+(B+z)*B)
zero(deriv(n,dx)-ym+(A+y)*m+(B+z)*n)
print('K. Pressure closure, frame compatibility, and the differentiated transverse reading.')
# Along the level, alpha*m+beta*n=0. At unit translation the general scale L is one.
alpha,beta=S.symbols('alpha beta')
zero((alpha*u+beta*v-alpha*(z+G+c)-beta*(R-y)-alpha*m-beta*n).subs(r,1))
zero((J+l*xm).subs({r:1,G:0,x:0,y:0,z:0})-A*A-4*c*c-4*m*m)
zero(n.subs({r:1,x:0,y:0})-A/2+R)
print('47. Cancellation in the oblique pressure trace, translation twist, and normal-arc quadratic.')
# Cylindrical candidates. w=Z^2, d*w^2-w+b^2=0. Differentiate the implicit equation.
t=S.symbols('t',positive=True)
w=S.symbols('w')
br=c*(t-1/t)/2
dr=1+1/t**2
zero((t*br).diff(t)-c*t)
zero((t**2*br/t).diff(t)-c*t)
P=dr*w*w-w+br**2
at={t:1,w:S.Rational(1,2)}
zero(P.subs(at))
zero((-P.diff(t)/P.diff(w)).subs(at)-S.Rational(1,2))
# The change of v is -dr at the mark; -d acos(sqrt(w))/dw=1 there.
print('47. Cylinder products, unit-length branch, and g0 prime = 1/2.')
# Characteristic sign, including both orientations of m and both signed labels.
d,p,Q,h=S.symbols('d p Q h',positive=True)
for sigma in [-1,1]:
 for sign in [-1,1]:
    mat=sigma*M([[n,-sign*p/Q],[-h*sign*p,n]])/d
    for j in [-1,1]:
        row=M([[-j*sigma*sign*S.sqrt(Q*h),1]])
        speed=(sigma*n+j*p*S.sqrt(h/Q))/d
        vanish(row*mat-speed*row)
    zero(mat.det().subs(h,0)-n**2/d**2)
print('48. Both characteristic rows in all four orientations and determinant at the edge.')
# Moving boundary identity for all radial orders as a formal chain rule.
lam,Sp,f,lp,u0,u1=S.symbols('lam Sp f lp u0 u1')
# At one differentiated order l P_s = u1, l G = f, l_s P = lp.
Dt=f-lam*u1+Sp*(lp+u1)
zero((lam-Sp)*u1-(f+Sp*lp-Dt))
# Signed flux, including first commutators.
U,V,K,E,b,Us,Vs,Ks,Es,bs,j,F,T=S.symbols('U V K E b Us Vs Ks Es bs j F T')
Uv=K*Vs+j*Ks*V-j*bs*U+F-b*Us
Vv=E*Us+j*Es*U-j*bs*V+T-b*Vs
Js=K*V**2+E*U**2-2*b*U*V
Jv=-2*U*V
div=deriv(Js,{K:Ks,E:Es,b:bs,U:Us,V:Vs})+deriv(Jv,{U:Uv,V:Vv})
zero(div-(1-2*j)*(Ks*V**2+Es*U**2-2*bs*U*V)+2*V*F+2*U*T)
W,Hv,delta=S.symbols('W Hv delta',nonzero=True)
# Roof H(v)-s = W, Hv=H'(v); logarithmic rate in v is delta*j.
damped=S.expand(-W/j*(div.subs({F:0,T:0})-6*j/W*Js+(6*j*Hv/W+delta*j)*Jv))
zero(damped.coeff(U,2)-((2-1/j)*W*Es+6*E))
zero(damped.coeff(V,2)-((2-1/j)*W*Ks+6*K))
zero(damped.coeff(U,1).coeff(V,1)-(-2*(2-1/j)*W*bs+12*(Hv-b)+2*delta*W))
print('K. Moving graph derivative, signed flux, and all three weighted coefficients.')
# Vertical zero-rate translation, flux coordinate u. Independent reduction of the forcing.
Dflux=2/q
P0=S.symbols('P')
tau=(1-(1-r*r)/(1+r*r))*P0
sub={G:0,x:0,y:0,z:0,c:0,R:tau}
zero(n.subs(sub)/Dflux-(A/2-r*P0))
zero(-H.subs(sub)/(q*Dflux)-m*(q*A+q*q*tau)/2)
zero(J.subs(sub)/Dflux-(A*A+(l*l+q*q)*m*m)/Dflux)
# Expand in the flux label to third order at m=1, A=0, P=2u+7u^3.
# Start on the entire initial line. Recurse without assuming any u derivative there.
u1=S.symbols('u')
m0,a0=S.Integer(1),S.Integer(0)
for k in range(3):
    pp=2*u1+7*u1**3
    drift=a0/2-r*pp
    ms,az=rate(m0),rate(a0)
    f1=-drift*ms+m0*az/2+m0*(q*a0+q*q*tau.subs(P0,pp))/2
    f2=-drift*az+(l*m0*ms+a0**2+(l*l+q*q)*m0**2)/Dflux
    new=[S.factor(S.expand(v).coeff(u1,k)/(k+1)) for v in (f1,f2)]
    m0+=new[0]*u1**(k+1)
    a0+=new[1]*u1**(k+1)
zero(m0.subs(r,1)-1-4*u1**2)
zero(a0.subs(r,1)/2-pp-u1**3)
print('146. Flux reduction, m(0,u)=1+4u^2 and A(0,u)=4u+16u^3 through degree three.')
# Lower-left cancellation for two primitives. Corrected kernel after integration by parts.
zero(((J.subs(sub)/Dflux).diff(m)+2*rate(-l*m/Dflux)).subs(r,1))
s,w=S.symbols('s w')
C=S.Function('C')(w)
B=S.Function('B')(w)
zero(((s-w)*C).diff(w,2)+((s-w)*B).diff(w,3)
     -((s-w)*(C.diff(w,2)+B.diff(w,3))-2*C.diff(w)-3*B.diff(w,2)))
# Harmonic limit from x=-|xi|^2/2. Six radial coordinates plus one ordinary coordinate.
a,b=S.symbols('a b')
X=-sum(v*v for v in S.symbols('xi:6'))/2
phi=S.Function('M')(a)
zero(sum(phi.subs(a,X).diff(v,2) for v in S.symbols('xi:6'))+(2*a*phi.diff(a,2)+6*phi.diff(a)).subs(a,X))
for p0 in (5,6,9):
 for i in range(p0+5):
    moment=(-1)**p0*(i+1)*(i+2)*S.diff(w**(p0-1-i),w,p0)
    zero(moment-(0 if i<p0 else S.factorial(i+2)*w**(-i-1)/S.factorial(i-p0)))
print('146-148. Primitive cancellation, integral kernel, radial Laplacian, and moment samples.')
