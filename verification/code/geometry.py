"""Exact identities for the one-line Euclidean problem, independent of plotted samples."""
import sympy as sp
from sympy import Matrix as M, diff as d
def check(expr):
    for v in (expr if isinstance(expr,sp.MatrixBase) else [expr]):
        if sp.simplify(sp.trigsimp(v))!=0:raise ArithmeticError(v)
x,y,z,k,beta,t=sp.symbols('x y z k beta t',real=True)
xyz=x,y,z
def grad(p):return M([d(p,u) for u in xyz])
def jac(N):return N.jacobian(xyz)
def curl(N):
    J=jac(N)
    return M([J[2,1]-J[1,2],J[0,2]-J[2,0],J[1,0]-J[0,1]])
def div(T):return M([sum(d(T[i,j],xyz[j]) for j in range(3)) for i in range(3)])
def evaluate(N,p):
    check(N.dot(N)-1)
    check(div(N*N.T)-grad(p))
# Always work with the physical components of the dyad in a fixed frame.
N=M([0,-k*x,1])/sp.sqrt(1+k*k*x*x)
evaluate(N,0)
check(N.dot(curl(N))+k/(1+k*k*x*x))
check(jac(N)*N)
check(jac(N).trace())
print('Turning stack, zero force, twist sign and normal circuit.')
# At the mark N=e3. Build the most general first derivative and impose the balance.
a,b,c,g,u,v=sp.symbols('a b c g u v')
J=M([[a,b,u],[c,g,v],[0,0,0]])
e=M([0,0,1]);q=M([u,v,a+g])
C=J[:2,:2];Rot=M([[0,-1],[1,0]])
S=(C+C.T-sp.eye(2)*C.trace())/2
check(C-(a+g)*sp.eye(2)/2-(c-b)*Rot/2-S)
check(S.trace());check(J*e+e*J.trace()-q)
check(M([-v,u,c-b])+q.cross(e)-(c-b)*e)
check(J.trace()-q.dot(e))
# rho times velocity dyad = e outer e, pressure -p. Use derivative not constant lift.
p,L,rho=sp.symbols('p L rho',real=True)
check(sp.exp(-2*p)*sp.exp(p)**2-1)
check((1/rho)/d(sp.log(rho)/2,rho)-2)
tau=c-b
check(-2*(a+g)*tau+2*tau*q.dot(e))
print('Six first derivatives, weighted curl and divergence, flux and Mach square.')
# Parameterize psi by w=tan(psi) and z=w/(beta*(1+w^2)).
w=sp.symbols('w', real=True)
Z=w/(beta*(1+w*w))
Y=(-sp.log(1+w*w)/2+w*w/(1+w*w))/beta
check(d(Y,w)/d(Z,w)-w)
check(d(w/(1+w*w),w)/d(Z,w)-beta)
check(d(1/(1+w*w),w)/d(Z,w)-d(-w*w/(1+w*w),w)/d(Z,w))
check(d(1/sp.sqrt(1+w*w),w)/d(Z,w)+beta*w*sp.sqrt(1+w*w)/(1-w*w))
print('Normal entry, angular solution, exact path and loss of zero spreading.')
# General ruled family x=t+y*f(t). Differentiate at fixed x or y.
f=sp.Function('f')(t);scale=sp.sqrt(1+f*f);N=M([f,1,0])/scale
dx=lambda F:d(F,t)/(1+y*d(f,t))
dy=lambda F:d(F,y)-f*dx(F)
check(dx(N)*N[0]+dy(N)*N[1])
sig=dx(N[0])+dy(N[1])
check(sig-d(f,t)/(scale*(1+y*d(f,t))))
bad=(dx(sig*N[1])-dy(sig*N[0])).subs(f,t*t).doit()
check(bad.subs({t:0,y:0})-2)
print('Ruled bundle derivative and obstruction at the marked particle.')
# Coaxial helix. Differentiate Cartesian vectors before evaluating at a meridian.
r=sp.symbols('r',positive=True)
h=sp.Function('h')(r)
norm=sp.sqrt(r*r+h*h)
N=M([-r*sp.sin(t),r*sp.cos(t),h])/norm
# x and y partials at t=0 for a z-independent field.
A=M.hstack(d(N,r).subs(t,0),d(N,t).subs(t,0)/r,sp.zeros(3,1))
N=N.subs(t,0);er=M([1,0,0]);m=N.cross(er)
check(N.dot(N)-1);check(A.trace());check(A*N+er*r/(r*r+h*h))
check(m.dot(A*er)-er.dot(A*m)-(2*h-r*d(h,r))/(r*r+h*h))
check(m.dot(A*er)+er.dot(A*m)+r*d(h,r)/(r*r+h*h))
check(m.dot(A*m));check(er.dot(A*er))
check((2*h-r*d(h,r)).subs(h,k*r*r).doit())
check((r*d(h,r)).subs(h,k).doit())
print('All helical profiles, the two transverse rates and both special choices.')
# The three orbit comparisons for a spiral.
R=sp.sqrt(x*x+y*y);N=M([x-y,y+x,0])/(R*sp.sqrt(2))
evaluate(N,sp.atan(y/x))
for K,om,shift in [(M([0,0,1]),0,0),(M([-y,x,0]),1,1),(M([x,y,z]),0,0)]:
    check(jac(N)*K-M([0,0,om]).cross(N))
    check(grad(sp.atan(y/x)).dot(K)-shift)
A,B,C,G=sp.symbols('A B C G')
check((G*sp.eye(3)+M([[0,-C,B],[C,0,-A],[-B,A,0]])).det()-G*(G*G+A*A+B*B+C*C))
print('Gold spiral, pressure shifts for three generators and the fixed-point determinant.')
