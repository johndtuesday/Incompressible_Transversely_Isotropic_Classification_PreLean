"""Independent algebra for the layer examples, moving frame, and eliminations."""
from sympy import symbols,Matrix as Mat,diff,expand,factor,cancel,Poly,det,eye,zeros
def eq(a):
    for x in a if hasattr(a,'rows') else [a]:
        if cancel(x)!=0: raise ArithmeticError(factor(x))
r,b=symbols('r b')
X=r**-2+r**2+1
P=b/r**2
eq(diff(P,r)+2*P/r)
eq(diff(r*diff(X,r)*P,r)-8*b/r**5)
print('Layer shear and product-law obstruction')
# Turn the unit circle into rational functions so all identities are polynomial.
t,x,T,m,n,d=symbols('t x T m n d')
w=1+t**2
h,g=(1-t*t)/w,2*t/w
phi=lambda f:diff(f,t)*w/2
C,S=h*h-g*g,2*h*g
A=Mat([[C,S-T],[S+T,-C]])
v=Mat([T-g*h,-g*g])
dt,et=A*Mat([m,n])+d*v
K=lambda f:phi(f)*T+diff(f,m)*dt+diff(f,n)*(et+n)
DP=-g*m+h*n-d*(1+h)
EP=h*m+g*n-d*g
eq(K(DP)-g*m);eq(K(EP)-g*n-EP)
eq(A*A-(1-T*T)*eye(2))
eq(Mat.hstack(v,A*v).det()-T*(T*T-g*g))
print('Both pressure commutators and singular compatibility')
U,R,a1,a2=symbols('U R a1 a2')
for eps in [-1,1]:
    z=U*R**eps
    reduced=(eps*h-C)*a1-(S-eps*g)*R*a2-d*(eps-h)
    num=cancel(reduced.subs(t,z)*(1+z*z)**2)
    p=Poly(num.as_numer_denom()[0],R)
    # The first row can have an additional common factor in R.
    print('singular branch',eps,'undivided numerator',factor(p.as_expr()))
    eq(num.subs({a1:eps*d/2,a2:d*U**eps/2}))
# If a scaled axial derivative vanishes
a1u,a2u=symbols('a1u a2u')
G=a1*R+a2/R
Gv=d*(a1*R-a2/R)
Gu=a1u*R+a2u/R
expr=expand((Gu+2*G*(1-G**2))*Gv-d*G**2*(1-G**2))
eq(expr.coeff(R,4)+d*a1**4);eq(expr.coeff(R,-4)-3*d*a2**4)
print('Zero axial derivative, both outer coefficients')
a,b=symbols('a b')
A=(1-x*x)*h-2*x*g
B=x*h+g
M=h-x*g
eq(B*M-g*A-x)
f=(a+M)/A
V=(a*B+x)/A
W=x*V-h
# Total x derivative with Phi_x = f. Evaluate the compatibility identity
# at x=0 after differentiation, so no root or denominator is introduced.
at=lambda z:cancel(z.subs(x,0))
der=lambda z:diff(z,x)+phi(z)*f
L=phi(V);J=der(W)
q=at(L)*at(der(J))-at(J)*at(der(L))-at(J)*at(L)*at(phi(f))
pred=h**5+8*a*h**4+(12*a*a-1)*h**3+(6*a**3-5*a)*h**2-6*a*a*h-3*a**3
eq(q*h**5-pred)
print('Cone compatibility polynomial')
A0,B0,M0=[cancel(w*z) for z in (A,B,M)]
F=expand((b*w+1-t*t)*A0-x*w*(a*B0+x*w))
G=expand(2*A0*diff(F,x)+w*(a*w+M0)*diff(F,t))
assert (Poly(F,x).degree(),Poly(G,x).degree())==(2,3)
ff,gg=Poly(F,x).all_coeffs(),Poly(G,x).all_coeffs()
rows=[[0]*i+ff+[0]*(2-i) for i in range(3)]+[[0]*i+gg+[0]*(1-i) for i in range(2)]
res=Mat(rows).det(method='domain-ge')
Q=Poly(cancel(res/(-4*w**6*((a-1)*t-a-1)*((a-1)*t+a+1))),t)
assert Q.degree()==10
eq(Q.nth(0)-(b+1)*(a+b+2)**2*(a+2*b+4)**2)
eq(Q.nth(10)-(b-1)*(a+b-2)**2*(a+2*b-4)**2)
for i,j,val in [(3,-1,96),(6,-1,12192),(8,-6,20736)]:
 for sign in [1,-1]: assert abs(Q.eval(1).subs({a:i*sign,b:j*sign}))==val
print('Degree-(2,3) determinant and six evaluations')
L,H,G,y=symbols('L H G y')
gamma=L-2*H
xx=(2*L-3*H)*(G-y)+H*y
yy=y*y+G*y-(3*H-L)*gamma
op=lambda F,K:(H*diff(F,G)-G*diff(F,H))*K+diff(F,y)*(xx if K==y else yy)
u=y-3*G
Z=L**2-6*L*H+8
eq(Poly(expand(op(yy,y)-op(xx,gamma)-(G-y)*xx-(H-gamma)*yy-3*gamma*(Z-u**2)),G).rem(Poly(G**2+H**2-1,G)).as_expr())
eq(op(u,y)-(H-2*L)*u+4*L*G)
elim=((H-2*L)*Z-9*L*(1-H**2))**2-49*L**2*(1-H**2)*Z
eq(expand(elim).coeff(H,2)-(206*L**4+450*L**2+64))
print('Mixed meridian bracket and positive coefficient')
kA=-2*a*b;mA=a*a+b*b
eq(diff(mA,a)*kA-diff(kA,a)*mA+a*kA+b*mA-3*b*(b*b-a*a))
print('Affine horizontal commutator')
# Same current rays, and radial variation of inclination at identity.
q,C1,C2=symbols('q C1 C2')
F=Mat([[1,0,0],[-q,1,0],[0,0,1]])
eq(F*Mat([1,q,0])-Mat([1,0,0]))
def polar(M):
    return Mat([M[0,0]-M[1,1],2*M[0,1]])
eq(polar(2*F*F.T)-Mat([-2*q*q,-4*q]))
eq(polar(2*Mat.diag(1/(1+q*q),0,0))-Mat([2/(1+q*q),0]))
b=C1+C2/r**2
eq(r*diff(b,r)/2+b-C1)
print('Reference slopes, radial images, pressures and rigid inclinations')
