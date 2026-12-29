"""Exact identities for the stationary row and the two Euler reconstructions.
All reductions use formal derivatives. No inference of existence from a jet.
"""
import sympy as S
def zero(f):
    for term in (list(f) if isinstance(f,S.MatrixBase) else [f]):
        val=S.cancel(term)
        assert val==0, S.factor(val)
r,tau=S.symbols('r tau',positive=True)
zero(S.diff(-tau**7/(r*r+tau**2),r,6).subs(r,0)-720/tau)
print("Stationary row: six label derivatives after one transverse derivative give 720/h.")
b,H=S.symbols('b H')
aa=r*(1+b*H)/S.sqrt(r**2+H**2)
pi=-(1+b*H)**2*S.log(r**2+H**2)
zero(pi.diff(r)+2*aa**2/r)
zero(aa.subs(b,-1/H))
print("The helical torsion cancels the angle component and the radial pressure force for W=s.")
# D: total derivatives at an arbitrary jet.
qj,hj=S.symbols('q:6'),S.symbols('h:6')
q,h=qj[0],hj[0]
U=S.Symbol('U')
def drift(expr,dic):
    return S.Add(*[v*expr.diff(x) for x,v in dic.items() if expr.has(x)])
def prime(f):return drift(f,dict(list(zip(qj,qj[1:]))+list(zip(hj,hj[1:]))+[(U,2*q*U)]))
R=q*q+h*h
G=R+U/4
J=q*prime(h)-h*prime(q)+(G+R)*h
u=prime(h)+2*q*h
Dq=prime(u); Dh=prime(3*h*h+q*q-prime(q))
zero(2*prime(J)-drift(G,{q:Dq,h:Dh,U:2*U*u}))
l=S.Symbol('l')
qq=-U/4-(l-2*h)*h
zero(J.subs({qj[1]:qq,hj[1]:(l-2*h)*q})-l*R-U*h/2)
zero((l*R+U*h/2)*h-(-R*(U/4+qq)+2*G*(R-q*q)))
print("Tangent derivatives: J, DG and the necessary rational identity.")
# E: first differentiate on the enlarged space, then impose the readings.
k,q,m,e,t,T=S.symbols('k q m eta t T')
U=k**2;h=m-t/2
F=q*q+m*(m-t)+U/4
W=F+e*t/2;H=2*W-e*e;G=F+t*t/4
D=U*(m-e/2)
ed=e/2+t;Wd=(7*W-e*t)/2;Hd=2*Wd-2*e*ed
Dd=3*D+(e+t)*H/2+e**3/2
res=D*T-D*(e+2*t)+2*G*H
Q=-U/4-(e-2*m)*h
B=U+F+e*h
zk=B/k
zq=q*(1+(e*(e-2*m)-2*F)/U)
zm=ed/2+Dd/U-D*2*B/U**2
M=S.Matrix
ell=(U/2-F+e*h)/k
w=M.hstack(M([m,-k,0]),M([ell,-m,q]),M([-e*q/k,q,m-t]))
L=M([-e,k,0]);om=M([U/2-W,k*(e-m),k*q])
zero(om.dot(om)-W**2-(t-2*e)*D);zero(om.dot(L)-e*W+D)
zero(M([H,D]).jacobian([q,m]).det()-4*q*U)
zero(M([H,D]).jacobian([k,m]).det()+4*k*Q)
cols=[k,q,m,e,t]
x=M([k*q,Q,(e-2*m)*q,0,0])
rates=M.hstack(x,e*x/k,k*M([zk,zq,zm,ed,T]))
dp=M([[0,0,k]])
zero(M([H,D]).jacobian(cols)*rates-M([Hd,Dd])*dp-M([[0,0,-2*res/k],[0,0,0]]))
for i,j in [(0,1),(2,0),(2,1)]:
    frame=S.eye(3)
    fij=w[:,i].cross(frame[:,j])-w[:,j].cross(frame[:,i])
    def comm(mat):
        return mat[:,j].jacobian(cols)*rates[:,i]-mat[:,i].jacobian(cols)*rates[:,j]-mat*fij
    zero(comm(dp))
    zero(comm(w)+w[:,i].cross(w[:,j])-M([res/U if j==1 and i==2 else 0,0,0]))
    z={(0,1):0,(2,0):-res/k,(2,1):-e*res/U}[i,j]
    zero(comm(rates[:3,:])-M([0,z,0]))
print("All nine angular and twelve scalar commutator entries, both constraints and minors.")
# Pressure derivatives holding s fixed. Substitute delta=eta W+acE only after differentiating.
s,a,c,E,e,t,W,D=S.symbols('s a c E eta t W delta')
H=2*W-e*e
G=W-e*t/2+t*t/4
rates={E:3*E,e:e/2+t,W:(7*W-e*t)/2,D:3*D+(e+t)*H/2+e**3/2,t:T}
dot=lambda x:drift(x,rates)
C=W**2+(t-2*e)*D
zero(dot(e*W-D)-3*(e*W-D))
zero(dot(C)-3*C-(D*T-D*(e+2*t)+2*G*H))
d=a*a+c*c*s
U=d*E-e**2
f=(d*(2*W-U)+2*a*c*e)/(2*c*c)
B=(s*U-f*f)/d
zero((2*c*c*E*f-(-U**2+H*U+2*e*D)).subs(D,e*W+a*c*E))
zero(2*s*B.diff(s)+f*dot(B)-2*dot(f)*B+2*s*(C.subs(D,e*W+a*c*E)-c*c*E)/c**2)
zero(2*f.diff(s)+dot(U)/2-2*W+e*t+U/2)
zero(2*W-U-2*c*c*f/d+2*a*c*e/d)
axis={s:0,E:1,e:a}
maximum={c:t**2/4-a*t/2,W:-t**2/4+a*t/2}
saddle={c:-a*a/2,W:a*a/2}
zero(dot(f).subs(axis).subs(maximum)-1+(1-2*a/t)**2)
for y,b in [(f,0),(f.diff(s),0),(dot(f),2)]:
    zero(y.subs(axis).subs(saddle)-b)
print("Rigid motion invariants, saddle and maximum slopes, norm transport and signed curl residual.")
