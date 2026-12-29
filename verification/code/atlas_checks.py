"""Local polynomial and rational identities used in Parts II and III."""
import sympy as sy
from sympy import Matrix as mat, symbols, diag, diff
def zero(x):
    terms=list(x) if isinstance(x,sy.MatrixBase) else [x]
    for term in terms:
        if sy.factor(term)!=0:
            raise ValueError(sy.factor(term))
R,r,A,K,M,a,b,g,k,d,a0,b0,E=symbols('R r A K M a b g k d a0 b0 E',nonzero=True)
F1=mat([[a/r,0,0],[0,b*r,0],[0,g,1/(a*b)]])
F2=mat([[a*R,0,0],[0,b/R,0],[0,g/R,1/(a*b)]])
F3=mat([[A*R/r,0,0],[0,k*r/R,d*r],[0,a0/R,b0]])
F5=mat([[A,0,0],[A*K,A*M,0],[0,0,E]])
zero(diag(a,b,1/(a*b)).det()-1)
for f in [F1,F2]:
    zero(f.det()-1)
zero(F3.det()-A*(k*b0-d*a0))
for orient in [1,-1]:
    # Express in the orthogonal image frame and account for its orientation.
    zero(orient*diag(orient*(R/r)**2,r/R,r/R).det()-1)
zero(F5.det()-A**2*M*E)
print('Six signed volume factors')
c,t=symbols('c t')
for f,answer in [(F1,[0,b*r*c,g*c+t/(a*b)]),(F2,[0,b*c/R,g*c/R+t/(a*b)]),
                 (F3,[0,k*r*c/R+d*r*t,a0*c/R+b0*t])]:
    zero(f*mat([0,c,t])-mat(answer))
    zero(f[0,0]*f[1:,1:].det()-f.det())
zero(F5*mat([c,t,0])-mat([A*c,A*(K*c+M*t),0]))
print('Tangent and polar pushforwards')
# Arbitrary independent tangent coordinates embedded in orthonormal components.
u,v=symbols('u v')
J=mat(2,2,symbols('l:4'))
z=J.T*mat([u,v])
Q=mat([[c,-z[0],-z[1]]]).col_join((-z).row_join(c*J.T*J))
zero(Q-Q.T)
zero(Q.det()-J.det()**2*c*(c*c-u*u-v*v))
print('Disk symbol with arbitrary tangent chart')
# Pull back each signed characteristic equation from the cylindrical force.
pr,pz,qr,qz=symbols('P_r P_z psi_r psi_z')
U,V=mat([c,t]),mat([-t,c])
dp,dq=mat([pr,pz]),mat([qr,qz])
for sign in [-1,1]:
    for extra in [0,c/r]:
        residual=(U+sign*V).dot(dp-sign*dq)-extra
        parallel=U.dot(dp)-V.dot(dq)-extra
        normal=V.dot(dp)-U.dot(dq)
        zero(residual-parallel-sign*normal)
print('Both signs in the plane and meridian systems')
# Polar dyad in a fixed Cartesian frame. Differentiate before restricting
# to the horizontal section. No angle branch is needed to compute grad p.
x,y=symbols('x y')
e=mat([x,y]);h=mat([-y,x])
D=(c*e+t*h)*(c*e+t*h).T/(x*x+y*y)
force=mat([diff(D[i,0],x)+diff(D[i,1],y) for i in range(2)])
zero(force-((c*c-t*t)*e+2*c*t*h)/(x*x+y*y))
print('Cartesian polar force and potential')
# Independent expansion of the two surface components for D=s U tensor U
# in a parallel frame, with psi derivatives encoded by U_i=V psi_i.
s,sx,syy=symbols('s sx sy')
grad_s=mat([sx,syy])
force=mat([sum(grad_s[j]*U[i]*U[j]+s*dq[j]*(V[i]*U[j]+U[i]*V[j]) for j in range(2)) for i in range(2)])
zero(force-(U.dot(grad_s)+s*V.dot(dq))*U-s*U.dot(dq)*V)
H=mat([[a,b],[b,g]])
du=U.dot(dq)*V
zero((du.dot(H*U)+U.dot(H*du))-2*U.dot(dq)*V.dot(H*U))
print('Two tangential components and the carried length derivative')
# Spherical normal pressure in Cartesian coordinates.
z=symbols('z')
X=mat([x,y,z]);L=sy.sqrt(X.dot(X));n=X/L
normal,trans=sy.Function('normal')(L),sy.Function('trans')(L)
stress=trans*sy.eye(3)+(normal-trans)*n*n.T
div=mat([sum(diff(stress[i,j],X[j]) for j in range(3)) for i in range(3)])
zero(div-mat([diff(normal,q) for q in X])-2*(normal-trans)*n/L)
print('Spherical pressure quadrature in Cartesian axes')
