"""Independent audit in the unscaled orthonormal frame, then Cartesian checks.
Here no brackets of the scaled frame or tables of solved rates are inputs.
"""
import sympy as s
from sympy import Matrix as M, symbols, eye, expand, factor
k,a,c,r,b,t=symbols('k a c r s t')   # b is the scalar s in Appendix F
F=eye(3)
order=[(1,2),(2,0),(0,1)]
def skew(v):
    x,y,z=v
    return M([[0,-z,y],[z,0,-x],[-y,x,0]])
def zero(A):
    assert all(expand(x)==0 for x in A),A
def deriv(A,i):
    return A.applyfunc(lambda y:sum(y.diff(x)*rates[l,i] for l,x in enumerate(coords)))
def solve_all(rows):
    u,w=s.linear_eq_to_matrix(rows,list(unknown))
    assert u.rank()==9
    return dict(zip(unknown,s.linsolve((u,w),list(unknown)).args[0]))
# The matrices B_i carry the derivatives of the frame in direction e_i.
unknown=M(symbols('d0:9'))
v=unknown
h=M([r,b,v[0]])
q=M([t,v[1],v[2]])
B=[k*skew(vv) for vv in [(q[0],0,1),(q[1],-c,a),(q[2],-a,-c)]]
coords=[k,a,c]
rates=(k*k*h.T).col_join(k*v[3:,:].reshape(2,3))
f=k*M([2*a,1,0])
# In the moving basis, the derivative of DN as a Cartesian tensor is
# e_i(DN) + B_i DN - DN B_i. Symmetry of the two inputs expresses flatness.
J=M.hstack(*(x[:,0] for x in B))
H=[deriv(J,i)+B[i]*J-J*B[i] for i in range(3)]
G=M.hstack(*(deriv(f,i)+B[i]*f for i in range(3)))
rows=[]
for i,j in order:
    rows.extend(H[i][:,j]-H[j][:,i])
    rows.append(G[i,j]-G[j,i])
sub=solve_all([factor(y/k**2) for y in rows])
B=[x.subs(sub) for x in B]
coords.extend([r,b,t])
rates=rates.subs(sub).col_join(k*unknown.reshape(3,3))
def residual(i,j,V):
    return deriv(V[:,j],i)-deriv(V[:,i],j)-V*(B[i][:,j]-B[j][:,i])
rows=[]
for i,j in order:
    C=B[i][:,j]-B[j][:,i]
    curvature=deriv(B[j],i)-deriv(B[i],j)+B[i]*B[j]-B[j]*B[i]-sum((B[l]*C[l] for l in range(3)),s.zeros(3))
    rows.extend(curvature)
    rows.extend(residual(i,j,rates[:3,:]))
eq=[expand(y.subs(k,1)) for y in rows]
sub=solve_all(eq)
zero([y.subs(sub) for y in rows])
rates=rates.subs(sub)
print('Unscaled Hessians, frame curvature and scalar commutators give two full-rank solves.')
R={(i,j):(residual(i,j,rates[3:,:])/k**2).applyfunc(s.cancel) for i,j in [(0,1),(0,2),(1,2)]}
A,D=R[0,1],R[0,2]
zero([A[2]+D[0]-12*(3*a+2*r)*(t-c)])
def d(y,i):return s.cancel(deriv(M([y]),i)[0]/k)
zero([d(t-c,0).subs(t,c)-8*c*(a+r)])
z={r:-a,t:c}
zero([(d(t-c,1)-2*c*(3*a*a-c*c-b+1)).subs(z),(A[0]-3*(-3*a*a-c*c-b+1)).subs(z)])
v=r+3*a/2
b0=s.Rational(3,4)+12*c*c-4*c*t/3
zero([(d(v,1)+3*a*(b-b0)/2).subs(r,-3*a/2)])
z={r:-3*a/2,b:b0}
zero([(8*c*d(v,0)+6*d(v,2)-9*(t-c)+60*a*a*c).subs(z),
      (8*d(v,0)+4*A[0]-6+72*a*a+264*c*c+16*t*t).subs(z),
      (A[2]-a*(144*c**3-32*c*c*t+3*c-6*t)).subs(z)])
print('Second branch would require both 112 c^2 > 3 and 132 c^2 < 3.')
# Independent Cartesian flow checks. Projected endpoints need not have the same arclength.
x,y,z,h,u,v,d=symbols('x y z h u v d',real=True)
X=M([x,y,z])
for K,p in [(M([0,0,1]),0),(X,s.log(X.dot(X))),(M([-y,x,0]),-s.log(x*x+y*y)/2),
            (M([-y,x,h]),-s.log(x*x+y*y+h*h)/2)]:
    N=K/s.sqrt(K.dot(K)); J=N.jacobian(X); P=eye(3)-N*N.T
    for f in list(J*N+J.trace()*N-M([p]).jacobian(X).T)+list(P*(J+J.T-J.trace()*eye(3))*P):
        assert s.simplify(f)==0
# Off-center crossing plane and transported tangent, also at r=0 and either sign of h.
R=s.rot_axis3(-d); origin=M([r,0,0]); tangent=M([0,r,h])
A=M([u,-h*v,r*v]); Y=R*(origin+A)+M([0,0,h*d]); center=Y.subs({u:0,v:0})
assert s.trigsimp((Y-center).dot(R*tangent))==0
assert s.trigsimp((Y-center).dot(Y-center)-A.dot(A))==0
zero(Y.diff(d)-M([-Y[1],Y[0],h]))
print('All four Cartesian force and shear tests and the screw crossing identities passed.')
