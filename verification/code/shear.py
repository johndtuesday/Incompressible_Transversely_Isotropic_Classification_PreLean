"""Frame compatibility for the shear-free classification, with exact rational algebra."""
import sympy as S
from sympy import Matrix as M, symbols, expand, factor, eye
a,c,r,s,t=symbols("a c r s t")
e=eye(3); pairs=[(0,1),(0,2),(1,2)]
L=M([[0,0,0],[1,a,-c],[0,c,a]])
P=M([2*a,1,0])
def rotations(H):
    return M([list(H[1,:]),list(-L[2,:]),list(L[1,:])])
def bracket(i,j,H,W):
    return W[:,i].cross(e[:,j])-W[:,j].cross(e[:,i])+H[0,j]*e[:,i]-H[0,i]*e[:,j]
def commute(f,i,j,D,C):
    return f[:,j].jacobian(z)*D[:,i]-f[:,i].jacobian(z)*D[:,j]-f*C
# First nine equations for the twelve rates.
x=M(symbols('x0:9'))
H=M([r,s,*x[:1],t,*x[1:]]).reshape(4,3)
W=rotations(H);z=[a,c];D=H[2:,:]
eq=[]
for i,j in pairs:
    C=bracket(i,j,H,W)
    E=commute(L,i,j,D,C)+W[:,i].cross(L[:,j])-W[:,j].cross(L[:,i])
    assert expand(E[0])==0
    eq.extend([E[1],E[2],commute(P.T,i,j,D,C)[0]])
def solve(eq,indices):
    A,b=S.linear_eq_to_matrix([eq[i] for i in indices],list(x))
    print('Determinant',factor(A.det()))
    return dict(zip(x,(A.inv()*b).applyfunc(expand)))
H=H.subs(solve(eq,range(9)))
W=rotations(H); z=[a,c,r,s,t]
Y=x.reshape(3,3);D=H[2:,:].col_join(Y)
eq=[]
for i,j in pairs:
    C=bracket(i,j,H,W)
    R=commute(H,i,j,D,C)
    R[1]+=W[:,i].cross(W[:,j])[0]
    eq.extend(R)
sub=solve(eq,[*range(8),11])
assert all(not expand(v.subs(sub)) for v in eq)
Y=Y.subs(sub);D=D.subs(sub)
# Check the actual polynomial table, including the signs of C_12 and C_13.
assert bracket(0,1,H,W)==M([s-1,-a-r,t-c])
assert bracket(0,2,H,W)==M([2*a*c,c-t,-a-r])
printed=M([
[-12*a*a-8*a*r+6*c*c-10*c*t-2*r*r-3*s+t*t+3,18*a*c*c-2*a*c*t-3*a*s+3*a-2*r*s+2*r,-8*a*a*c-4*a*c*r+2*c**3+c*s-2*c+s*t],
[16*a*c*c-4*a*s+3*a-2*r*s+r,-4*a*a-a*r-3*c*t-2*s*s+3*s-1,-4*a*c*s+6*a*c-a*t+3*c*r],
[12*a*c-8*a*t+10*c*r-3*r*t,8*a*a*c+2*a*c*r-2*c**3-c*s+2*c-2*s*t+2*t,18*a*c*c-4*a*c*t-3*a*s+3*a-r*s]])
assert printed==Y
print("All twelve equations and nine printed rates verified.")
def partial(f,i):return factor((M([f]).jacobian(z)*D[:,i])[0])
R=[commute(Y,i,j,D,bracket(i,j,H,W)).applyfunc(factor) for i,j in pairs]

# Resolve continuous alternatives using necessary entries only.
assert expand(R[0][2]+R[1][0]-12*(3*a+2*r)*(t-c))==0
assert expand(partial(t-c,0).subs(t,c)-8*c*(a+r))==0
case1={t:c,r:-a}
assert expand(partial(t-c,1).subs(case1)-2*c*(3*a*a-c*c-s+1))==0
assert expand(R[0][0].subs(case1)-3*(-3*a*a-c*c-s+1))==0
print("Frame compatibility: (3a+2r)(t-c)=0. The t=c branch forces a=0.")
s0=S.Rational(3,4)+12*c*c-4*c*t/3
assert expand(partial(r+3*a/2,1).subs(r,-3*a/2)+3*a*(s-s0)/2)==0
case2={r:-3*a/2,s:s0}
I=1104*c*c-416*c*t-9
II=144*c**3-32*c*c*t+3*c-6*t
assert expand(R[0][1].subs(case2)+a*I/8)==0
assert expand(R[0][2].subs(case2)-a*II)==0
pol=4096*c**4-848*c*c+9
ratio=factor(S.resultant(I,II,t)/pol)
assert ratio.is_number and ratio!=0
assert expand(H[3,0].subs(case2)+5*a*c/2)==0
print("Second branch: resultant",ratio,"times 4096 c^4 - 848 c^2 + 9, incompatible with the derivative of c.")
# A sign check for the pressure force, twist and transverse derivative
# of a normalized screw, including the regular axis for nonzero advance.
x,y,z,h=symbols('x y z h',real=True)
K=M([-y,x,h]);R2=K.dot(K); V=K/S.sqrt(R2)
J=V.jacobian([x,y,z])
b=J*V
def cross(w):
    a,b,c=w
    return M([[0,-c,b],[c,0,-a],[-b,a,0]])
def zero(A):assert not any(S.simplify(v) for v in A)
zero(b+M([x,y,0])/R2)
zero(J-b*V.T-h/R2*cross(V))
assert S.simplify(J.trace())==0
print("Normalized screw: unit tangent, signed twist, zero shear, divergence and pressure force.")
# Center displacement in normal coordinates, with w=C' dot n.
w,R,u,l,v,B=symbols("w R u l v B")
assert expand(R*(l+v-(B-w*w)/R)+2*(u+w)**2-
              (R*l+2*u**2-B+R*v+4*u*w+3*w**2))==0
print("Moving spheres: normal transport gives the quadratic coefficient 3.")
