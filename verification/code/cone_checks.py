"""Exact sphere audit in flux coordinates. Run with Python assertions enabled."""
import sympy as s
t,c,M,z,W,d,Q,T,L=s.symbols("t c M z W d Q T L")
def zero(x):
    assert s.cancel(x)==0,s.factor(x)
P=2*(M+1)-3*z**2/(1+d)-c*z
B=2*Q-3*z*W/(1+d)-2*c*W
F=(1-2*M-3*d)*z-2*Q*W+c*(2-2*d**2-z**2)
zero(s.cancel(-z*P-W*B-F).expand().subs(W**2,1-d**2-z**2))
zero(P.diff(d)-3*z**2/(1+d)**2)
print("Spherical flux and radial projection identities hold.")
def trunc(x,k):
    return s.Poly(x,t).rem(s.Poly(t**(k+1),t)).as_expr()
def add(x,r,i):
    return x+t**(i+1)*s.expand(r).coeff(t,i)/(i+1)
def acoustic(rate,D,cc=c):
    # At z=0, W=1. Solve for z on the chosen formal d graph first.
    Z=0
    C,J=cc,cc
    for i in range(5):
        Z,C,J=(add(Z,2*(rate+1)-3*Z**2*(1-D+D*D)-C*Z,i),
               add(C,-1-C**2,i),add(J,-C*J,i))
    h=trunc(D*D+Z*Z,5)
    wt=1-h/2-trunc(h*h,5)/8
    f=trunc((1-2*rate-3*D)*Z-2*J*wt+C*(2-2*D**2-Z**2),5)
    return f,Z
zero(trunc(acoustic(M,0)[0],1)+2*M*(2*M+1)*t)
zero(trunc(acoustic(-s.S.Half,0)[0],3)+t**3)
zero(trunc(acoustic(0,0)[0],4)-2*c*t**4)
zero(acoustic(0,0,0)[0]+s.Rational(24,5)*t**5)
print("Both exceptional rates and the cubic, quartic and quintic forcing terms passed.")
D=-t**2/2+L*t**3+T*t**4
target,Z=acoustic(-s.S.Half,D)
residual=trunc(D*D.diff(t)-target,5)
zero(trunc(residual,4)-(L/2+c/4)*t**4)
zero(residual.subs(L,-c/2)-s.Rational(9,10)*(2*c**2+1)*t**5)
print("Obstructed branch, z =",s.collect(Z,t))
print("With L=-c/2 the fifth row of d*d'-F is",s.factor(residual.subs(L,-c/2).coeff(t,5)))
print("The arbitrary fourth coefficient cancels identically.")
# At z W nonzero, divide out the LINEAR evolution of the cone mismatch.
x,v=s.symbols('x v')
p=2*M+2-3*x-v
R=-4*M**2+6*M*x-2*M-v**2*x+v*x*(4*M-3*x+1)-x*x
A=(1-2*M)*z+c*(2-z*z)
P0=P.subs(d,0)
R0=(A.diff(z)*P0-A.diff(c)*(1+c*c))*(1-z*z)+A*(c*(1-z*z)+z*P0)
zero(R0-R.subs({x:z*z,v:c*z}))
def deriv(f):
    return s.expand(2*x*p*f.diff(x)+(-x+v*(p-v))*f.diff(v))
U=s.rem(deriv(R),R,M)
V=s.rem(deriv(deriv(R)),R,M)
H=s.resultant(R,U,M)
I=s.resultant(U,V,M)
J=s.resultant(R,V,M)
G=s.gcd(s.resultant(H,I,v),s.resultant(H,J,v))
expected=x**27*(x-1)**30*(9*x+4)*(715*x*x+410*x+396)
assert s.Poly(G,x).monic()==s.Poly(expected,x).monic()
print("Normalized resultant gcd after stripping endpoint powers:",s.factor(G/(s.Poly(G,x).primitive()[0]*x**27*(x-1)**30)))
mark={x:s.Rational(1,10),v:1,M:-s.Rational(1,5)}
zero(R.subs(mark));zero(deriv(R).subs(mark))
F3=deriv(deriv(R)).subs(mark)/(mark[x]*(1-mark[x]))
coef=F3/(6*3/s.sqrt(10))
zero(coef+12*s.sqrt(10)/25)
zero(-3/s.sqrt(10)/coef-s.Rational(5,8))
zero(F.subs({d:0,M:mark[M],Q:s.Rational(17,5),z:1/s.sqrt(10),W:3/s.sqrt(10),c:s.sqrt(10)}))
print("Cubic example, d3 =",coef,", both one-sided coefficients 5/8.")
# Separate direct flux jets for this example without differentiating R.
Z=1/s.sqrt(10)
C=s.sqrt(10)
q=s.Rational(17,5)
for i in range(3):
    Z,C,q=(add(Z,2*(mark[M]+1)-3*Z**2-C*Z,i),add(C,-1-C**2,i),add(q,-C*q,i))
h=1-Z**2
W0=3/s.sqrt(10)
for i in range(1,4):
    W0+=t**i*s.expand(h-W0**2).coeff(t,i)/(2*W0.subs(t,0))
zero(trunc(F.subs({M:mark[M],d:coef*t**3,c:C,Q:q,z:Z,W:W0}),3))
print("Cubic example also passed the direct third-order spherical equation.")


# Intrinsic fast scale for the cubic example, in the signed t coordinate.
D3=coef
U4,U5=s.symbols("U4 U5")
D=D3*t**3+U4*t**4+U5*t**5
Z=1/s.sqrt(10)
C=s.sqrt(10)
q=s.Rational(17,5)
for i in range(5):
    Z,C,q=(add(Z,2*(mark[M]+1)-3*Z**2*(1-D)-C*Z,i),add(C,-1-C**2,i),add(q,-C*q,i))
W0=3/s.sqrt(10)
for i in range(1,6):
    W0+=t**i*s.expand(1-Z**2-W0**2).coeff(t,i)/(2*W0.subs(t,0))
ff=trunc(F.subs({M:mark[M],d:D,c:C,Q:q,z:Z,W:W0})-D*D.diff(t),5)
sol=s.solve([ff.coeff(t,4),ff.coeff(t,5)],[U4,U5],dict=True)[0]
zero(ff.subs(sol))
a=s.series((-3*trunc(Z,2)-D.diff(t)).subs(sol)/D.subs(sol),t,0,0).removeO().expand()
print("Cubic free sides: d4,d5",sol,"singular Laurent part",a)

zero(a-(s.Rational(5,8)/t**3+175*s.sqrt(10)/(144*t**2)+s.Rational(11629,5184)/t))
print("Principal Laurent terms of the amplitude normalization passed.")
