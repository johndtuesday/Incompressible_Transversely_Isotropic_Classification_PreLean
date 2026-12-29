"""Exceptional directions and independent spherical obstruction in the original variables (Stage 117)."""
import sympy as S
def check(expr):
    assert S.simplify(S.cancel(expr))==0,expr
k,s,v,w,M=S.symbols('k s v w M',real=True)
D=1+k*k
f=(v-k*s)/S.sqrt(D);g=(k*v+s)/S.sqrt(D)
check(f*f+g*g-v*v-s*s)
check(f*f-g*g+2*k*f*g-(v*v-s*s-2*k*s*v))
R=M-v*v+s*s+2*k*s*v;T=-(v-k*s)*w
C=v*(M-1+2*s*s)+k*s*(1-s*s+v*v)
check(S.expand(v*R+w*T).subs(w**2,1-s*s-v*v)-C)
check(v*T-w*R+w*(M+k*s*v+s*s))
j=S.symbols('j',positive=True)
check((M/(1-M)).subs(M,j/(j+1))-j)
for sign in [-1,1]:
    a=sign/S.sqrt(2)
    vals={M:-D/2,s:a,v:k*a}
    check(C.subs(vals))
    check((C.diff(s)-C.diff(v)*s*v/(1-s**2)).subs(vals)-2*k)
    check((M+k*s*v+s*s).subs(vals))
    check((s*S.sqrt(1-s**2)).diff(s).subs(s,a))
    x,Y,Z=S.symbols('x Y Z')
    t=a+x
    A=-(-S.Rational(3,2)+2*t*t)/(2*(t+a))
    check(A.subs(x,0)-1/(8*a))
    Bx=A*(2*a+x)/t;Cx=x*A.diff(x)/A-x*x/(A*t)-x/t
    # p = x', Z = x''
    p=S.symbols('p')
    vv=x*p/A;vp=vv.diff(x)*p+vv.diff(p)*Z
    check(A/t*(t*vp-(2*a*x+x*x-vv*vv-p*vv))-(x*Z+(1-Cx)*p*p-Bx*x))
    check(Cx.subs(x,0));check(Bx.subs(x,0)-1/(4*a))
print('Rotated products, acoustic exceptions and pure-dilation quadratic turn passed.')
# Original cylindrical force in the pure-dilation design. w and v share one constraint.
J,C0=S.symbols('J C0')
M0=J/(J+1)
B=1-2*(J+1)*s*s
ds=v*(M0-1+2*s*s)/(1-2*s*s)
dw=J*w/(s*B)
dv=-(s+w*dw)/v
rad=ds*(v+s*dv)+v*v-s*s-M0
azi=2*s*ds+2*v*s-M0*B.diff(s)*ds/(2*B)
axial=(w+s*dw)*ds+v*w
check(S.cancel(rad).subs(v**2,1-s**2-w**2))
check(azi);check(axial)
check(s*ds/v*(1/s+J/(s*B))+1)
print('All three cylindrical force rows and the fiber integral passed for symbolic j.')
# Pressure-independent compatibility on spherical singular slopes
Q,F,G,c,su,fu,wu=S.symbols('Q F G c su fu wu')
R1=M+1-3*fu**2-c*su*fu
R2=Q-3*fu*wu-2*c*su*wu
check((fu*R2-wu*R1).subs(su,0)-fu*Q+wu*(M+1))
check((fu*R1+wu*R2).expand().subs(wu**2,1-su**2-fu**2)-
      (fu*(M+1-3*(1-su**2))+Q*wu-c*su*(2*(1-su**2)-fu**2)))
print('Both spherical undivided compatibility projections passed.')

# At an acoustic mark, verify slope and stationary factors in (17).
a=S.sqrt(2)/2
C=fu*R1+wu*R2
# derivative at fixed internal angle
dC=C.diff(su)-su/(1-su**2)*(fu*C.diff(fu)+wu*C.diff(wu))
check(S.expand(dC.subs(su,a)+2*a*C.subs(su,a)-6*a*fu).subs(wu**2,a*a-fu**2))
D=fu*Q-(M+1)*wu-c*su*fu*wu
G=D/(su*(1-su**2))
check((G.diff(su)-su/(1-su**2)*(fu*G.diff(fu)+wu*G.diff(wu))).subs({su:a,wu:a,fu:0}))
DY=fu*D.diff(wu)-wu*D.diff(fu)
check(S.expand(DY.subs({su:0,Q:3*fu*wu,M:3*fu**2-1})).subs(wu**2,1-fu**2)+3*fu)
# Use Taylor polynomial arithmetic through degree 6 for an independent cone calculation.
t=S.symbols('t')
def trunc(x,m):
    return S.Poly(S.expand(x),t).rem(S.Poly(t**(m+1),t)).as_expr()
def addnext(x,y,i):
    return x+t**(i+1)*S.expand(y).coeff(t,i)/(i+1)
def fixed_cone(rate,c0,order):
    # f=a*H, w=a*W, g=a, H'=-W G, W'=H G
    H,W,cx,Qx=0,1,c0,c0
    for i in range(order):
        z=trunc(2*H*Qx-2*(rate+1)*W-cx*H*W,i)
        H,W,cx,Qx=(addnext(H,-W*z,i),addnext(W,H*z,i),
            addnext(cx,-1-cx**2,i),addnext(Qx,-cx*Qx,i))
    fc=trunc(-(H*(rate-S.Rational(1,2))+Qx*W-cx*(1-H*H/2))/4,order)
    return fc
check(fixed_cone(M,c,1)+t*M*(M+S.Rational(1,2))/2)
check(fixed_cone(-S.Rational(1,2),c,3)+t**3/8)
check(fixed_cone(0,c,4)-c*t**4/4)
check(fixed_cone(0,0,5)+3*t**5/5)
print("Acoustic projection and fixed-cone action derivatives through the exceptional orders passed.")
# Directly substitute the obstructed formal series in the undivided products (16).
cx=Qx=c
for i in range(5):
    cx,Qx=addnext(cx,-1-cx**2,i),addnext(Qx,-cx*Qx,i)
L,T=S.symbols('L T')
d=-t**2/4+L*t**3+T*t**4
H=t-c*t**2/2+(c*c/2-S.Rational(5,12))*t**3+(-L-c**3/2+5*c/12)*t**4
H+=(L*c/2-T+c**4/2-2*c**2/5+S.Rational(79,240))*t**5
P=trunc(-2*d-d*d-H*H,6)
W=1+P/2-trunc(P*P,6)/8+P.coeff(t,2)**3*t**6/16
check(trunc((H*(1+d)).diff(t)-1+3*H*H+cx*H*(1+d),4))
res=trunc(((1+d)*W).diff(t)-2*Qx+3*H*W+2*cx*(1+d)*W,5)
check(trunc(res,4)+(L+c/4)*t**4)
check(res.subs(L,-c/4)+9*(2*c*c+1)*t**5/10)
print('Fifth-order obstruction in the original spherical products passed for symbolic initial cotangent.')
