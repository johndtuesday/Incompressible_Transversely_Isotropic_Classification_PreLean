"""Counterchecks at marked points. Work in fixed current Cartesian coordinates.
All expressions are polynomials in three increments modulo terms of degree > 2.
The stress curl is evaluated without a cylindrical or spherical divergence formula.
"""
from fractions import Fraction as Q
from itertools import product
class Jet(dict):
    # Monomial is a sorted tuple of directions. Coefficients are ordinary.
    def __init__(self,a=0):
        if isinstance(a,dict):super().__init__({k:v for k,v in a.items() if v})
        else:super().__init__({():Q(a)} if a else {})
    def __add__(self,b):
        c=dict(self)
        for k,v in Jet(b).items(): c[k]=c.get(k,0)+v
        return Jet(c)
    __radd__=__add__
    def __neg__(self):return Jet({k:-v for k,v in self.items()})
    def __sub__(self,b):return self+-Jet(b)
    def __rsub__(self,b):return Jet(b)+-self
    def __mul__(self,b):
        b=Jet(b)
        c={}
        for i,u in self.items():
            for j,v in b.items():
                if len(i)+len(j)>2:continue
                k=tuple(sorted(i+j))
                c[k]=c.get(k,0)+u*v
        return Jet(c)
    __rmul__=__mul__
    def __pow__(self,a):
        if a==0:return Jet(1)
        if a==1:return self
        if a==2:return self*self
        s=self.get((),Q(0))
        if not isinstance(a,int): assert s==1
        c=s**a if s!=1 else Q(1)
        u=(self-s)*(1/s)
        return c*(1+a*u+a*(a-1)*Q(1,2)*u*u)
    def __truediv__(self,b):return self*(Jet(b)**-1)
    def __rtruediv__(self,b):return Jet(b)*(self**-1)
    def dx2(self,i,j):return self.get(tuple(sorted((i,j))),0)*(1+(i==j))
I=range(3)
def matrix(f):return [[Jet(f(i,j)) for j in I]for i in I]
def mul(A,B):return matrix(lambda i,j:sum(A[i][k]*B[k][j] for k in I))
def tr(A):return sum(A[i][i] for i in I)
def transpose(A):return matrix(lambda i,j:A[j][i])
def dyad(u):return matrix(lambda i,j:u[i]*u[j])
def diag(u):return matrix(lambda i,j:u[i] if i==j else 0)
def rot(A,C):return mul(mul(C,A),transpose(C))
def normdyad(u):return matrix(lambda i,j:Jet(u[i])*u[j]/sum(Jet(v)**2 for v in u))
def mulv(A,u):return [sum(A[i][j]*u[j] for j in I) for i in I]
def curl_div(A):
    return tuple(sum(A[k][l].dx2(j,l)-A[j][l].dx2(k,l) for l in I)
                 for j,k in [(1,2),(2,0),(0,1)])
powers=[a for a in product(range(4),repeat=4) if 1<=sum(a)<=3]
def test(title,B,D,fail=False,stationary=False):
    X=tr(B);BB=mul(B,B);Y=(X*X-tr(BB))/2
    if stationary: assert not any(X.get((i,),0) for i in I)
    J=matrix(lambda i,j:BB[i][j]-X*B[i][j]+(Y if i==j else 0))
    assert mul(J,B)==diag([1]*3)
    assert tr(mul(J,D))==1+Jet()
    BD=mul(B,D)
    T=[B,matrix(lambda i,j:-J[i][j]),D,matrix(lambda i,j:BD[i][j]+BD[j][i])]
    readings=[X,Y,tr(D),tr(BD)]
    result={}
    for alpha in powers:
        def partial(l):
            p=Jet(alpha[l])
            if p:
                for i,x in enumerate(readings):p=p*x**(alpha[i]-int(i==l))
            return p
        w=list(map(partial,range(4)))
        stress=matrix(lambda i,j:sum(w[l]*T[l][i][j] for l in range(4)))
        result[alpha]=curl_div(stress)
    count=sum(any(y) for y in result.values())
    assert (count>0)==fail,(title,count)
    print(title,':',count,'of 34 nonzero curls at the mark')
    return result
x,y,z=[Jet({(i,):Q(1)}) for i in I];x=x+1
r=(x*x+y*y)**Q(1,2)
C=matrix(lambda i,j:[[x/r,-y/r,0],[y/r,x/r,0],[0,0,1]][i][j])
def tangent(t):return [0,(1-t*t)/(1+t*t),2*t/(1+t*t)]
def family(label,F,basis,t,stationary=False):
    B=rot(mul(F,transpose(F)),basis)
    for name,u in [(' normal',[1,0,0]),(' shell',tangent(t))]:
        test(label+name,B,rot(dyad(mulv(F,u)),basis),stationary=stationary)
def mat(a):return matrix(lambda i,j:a[i][j])
family('F1',mat([[1/r,0,0],[0,r,0],[0,Q(1,3),1]]),C,r*r/2)
R=x**Q(1,2)
family('F2',mat([[2*R,0,0],[0,-1/R,0],[0,1/(3*R),Q(-1,2)]]),diag([1]*3),R/2)
R=(2-r*r)**Q(1,2)
family('F3 negative A',mat([[-R/r,0,0],[0,r/R,r],[0,1/(2*R),Q(-1,2)]]),C,R/2)
R=(2*r*r-1)**Q(1,2)
family('F3 stationary X',mat([[R/(2*r),0,0],[0,r/(2*R),0],[0,0,4]]),C,R/2,True)
F=mat([[1,0,-y],[0,1,x-1],[0,0,1]])
test('F3 twisted axis',mul(F,transpose(F)),dyad(mulv(F,[0,0,1])))
l=(x*x+y*y+z*z)**Q(1,2)
P=normdyad([x,y,z])
for eps in [-1,1]:
    R=(1+eps*(l**3-1))**Q(1,3)
    # For +1 take a different reference radius at the mark.
    if eps==1:R=2*(1+(l**3-1)/8)**Q(1,3)
    u=(R/l)**2;v=1/u
    B=matrix(lambda i,j:(u*u-v)*P[i][j]+(v if i==j else 0))
    test('F4 sign '+str(eps),B,matrix(lambda i,j:u*u*P[i][j]))
a=Q(4,5);b=Q(-25,16)
P=normdyad([x,y,z-1])
B=rot(diag([a*a,b*b,a*a]),C)
test('F5 meridian rays',B,matrix(lambda i,j:a*a*P[i][j]))
test('F5 shell',B,rot(dyad(mulv(diag([a,b,-a]),tangent(r/2))),C))
U=mat([[Q(3,5),Q(-4,5),0],[Q(4,5),Q(3,5),0],[0,0,1]])
L=mul(C,U)
B=rot(diag([16,Q(1,4),Q(1,4)]),L)
test('F5 oblique horizontal',B,rot(dyad([Q(12,5),Q(2,5),0]),L))
test('F5 oblique forbidden tilt',B,rot(dyad([0,Q(3,10),Q(2,5)]),L),True)
l=Q(3,2)
B=diag([l**2,l**2,l**-4])
test('F0 circular projection',B,rot(dyad(mulv(diag([l,l,l**-2]),tangent(r/2))),C))
test('F0 planar spiral',B,rot(mat([[l*l/2,l*l/2,0],[l*l/2,l*l/2,0],[0,0,0]]),C))
# Variable angle across a current plane, using the normalized pullback.
R=x**Q(1,2);F=diag([2*R,1/R,Q(1,2)])
B=mul(F,F)
q=[0,1,y]
test('F2 tangent but turning',B,matrix(lambda i,j:Jet(q[i])*q[j]/(R**2+4*y*y)),True)
# The tilted F1 example. Choose sin(eta)cos(eta)=12/25 at the mark
# so the square root is rational. Both signs of the half-angle are resolved.
b=Q(12,25);u=b/r**2
c2=Q(1,2)*(1+Q(7,25)*((1-4*u*u)*Q(625,49))**Q(1,2))
D=rot(mat([[c2/r**2,u,0],[u,(1-c2)*r**2,0],[0,0,0]]),C)
assert not any(curl_div(D))
a=test('F1 zero tangent force with shear',rot(diag([r**-2,r*r,1]),C),D,True)
assert a[1,0,1,0]==(0,0,8*b)
print('Half-stress curls, exact second derivatives at sample points only.')
