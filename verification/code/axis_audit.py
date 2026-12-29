"""Try to displace the common axis or conceal it by a change of generators."""
import sympy as s
from sympy import Matrix as mat
J=mat([[0,-1],[1,0]])
a,b,c,d,p,q,x,y=s.symbols('a b c d p q x y')
X=mat([x,y]); C=mat([p,q]); E=mat(s.symbols('e h'))
A=a*s.eye(2)+b*J; B=c*s.eye(2)+d*J
def check(V):
    assert not any(s.cancel(x) for x in V),V
check(A*B-B*A)
check(A*B*(X-E)-B*A*(X-C)-A*B*(C-E))
assert s.expand((A*B).det()-(a*a+b*b)*(c*c+d*d))==0
check(-A.inv()*(-A*C)-C)
print('An arbitrary pair of nonzero transverse linear parts detects every transverse offset.')
# Three mixtures, including axial offsets and changes of length unit.
P=mat(3,3,s.symbols("p0:9"))
h=P[:,0].cross(P[:,1])
check(h.T*P-mat([[0,0,P.det()]]))
U=mat.hstack(mat([*(X-C),s.Symbol("z")]),mat([*(J*(X-C)),0]),mat([0,0,1]))
check(U*P.T*h-mat([0,0,P.det()]))
for M in (mat([[1,2,7],[-2,1,3],[4,1,1]]),mat([[0,1,9],[0,2,-7],[1,0,8]]),mat([[1,1,0],[1,1,4],[-1,1,11]])):
    assert M.det()!=0
    W=U*M.T
    for col,(rate,spin,drift) in enumerate(M.tolist()):
        L=rate*s.eye(2)+spin*J
        check(X-L.inv()*W[:2,col]-C)
    check(W*(M.T).inv()-U)
print('Translation recovery for general basis and three mixed bases passed, including dependent first pairs.')
# A non-orthogonal image of two nonzero spin vectors need not close.
l,m,n=s.symbols('l m n')
Z=mat([l,m,n])
A3=s.eye(3)*a+mat([[0,-n,m],[n,0,-l],[-m,l,0]])
assert s.expand(A3.det()-a*(a*a+Z.dot(Z)))==0
# Cartesian product-traction example. N uses independent trig variables here.
u,v,w,k=s.symbols('u v w k')
for N in [mat([u,v,0]),mat([v,u,0])]:
    check((N*N.T-(N[0]**2+k*y)*s.eye(3))[:,0]-mat([-k*y,u*v,0]))
print('Both roots give identical full traction on every x cut.')
