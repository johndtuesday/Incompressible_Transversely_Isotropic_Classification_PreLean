"""Certificate for the map (angle,T) on a sheet. No external packages.

Exact arithmetic modulo a prime suffices for a nonzero rational minor.
Two-variable ordinary series with sparse polynomial coefficients in m,n,d,Q.
A monomial is packed in base 16. We use weights 1,1,1,2 and degree <= 9.
"""
from math import factorial
p=1009
one={0:1}
m,n,d,Q=({16**i:1} for i in range(4))
h0,g0,t0=3*pow(5,-1,p)%p,4*pow(5,-1,p)%p,2
assert (h0*h0+g0*g0-1)%p==0
def weight(e):
    return (e%16)+(e//16%16)+(e//256%16)+2*(e//4096)
def monomials(w):
    return sorted(i+16*j+256*k+4096*q for q in range(1+w//2)
                  for i in range(w-2*q+1) for j in range(w-2*q-i+1)
                  for k in [w-2*q-i-j])
def acc(out,a,c=1):
    for i,v in a.items():
        w=(out.get(i,0)+v*c)%p
        if w:out[i]=w
        else:out.pop(i,None)
    return out
def mul(a,b):
    out={}
    for i,v in a.items():
        for j,w in b.items():out[i+j]=out.get(i+j,0)+v*w
    return {i:z%p for i,z in out.items() if z%p}
def scalar(a):return {(0,0):a}
def plus(*terms):
    out={}
    for a,c in terms:
        for k,b in a.items():acc(out.setdefault(k,{}),b,c)
    return {k:b for k,b in out.items() if b}
def times(*args):
    a=args[0]
    for b in args[1:]:
        out={}
        for (i,j),f in a.items():
            for (x,y),g in b.items():
                if i+j+x+y<=order:acc(out.setdefault((i+x,j+y),{}),mul(f,g))
        a={k:b for k,b in out.items() if b}
    return a
def deriv(a,i):
    return {(x-(i==0),y-(i==1)):acc({},b,(x,y)[i]) for (x,y),b in a.items() if (x,y)[i]}
def trig(f):
    h,g={},{}
    r,s=h0,g0
    power=scalar(one)
    for j in range(order+1):
        factor=pow(factorial(j),-1,p)
        h=plus((h,1),(power,r*factor))
        g=plus((g,1),(power,s*factor))
        power=times(power,f)
        r,s=-s,r
    return h,g
def rows(f,t):
    h,g=trig(f)
    C=plus((times(h,h),1),(times(g,g),-1))
    S=plus((times(h,g),2))
    E=lambda sign:{(i,0):{256*i:sign**i*pow(factorial(i),-1,p)%p} for i in range(order+1)}
    inv,R=E(1),E(-1)
    M,N=deriv(f,0),times(R,deriv(f,1))
    D=scalar(d)
    pv=plus((times(g,M),-1),(times(h,N),1),(D,-1),(times(D,h),-1))
    py=times(inv,plus((times(h,M),1),(times(g,N),1),(times(D,g),-1)))
    tv=plus((times(C,M),1),(times(plus((S,1),(t,-1)),N),1),
            (times(D,plus((t,1),(times(g,h),-1))),1))
    ty=times(inv,plus((times(plus((S,1),(t,1)),M),1),(times(C,N),-1),(times(D,g,g),-1)))
    return [(pv,py),(tv,ty)]
def idx(l):
    return [(i,l-i) for i in range(l+1)]
def principal(l):
    a=[]
    for X,Y,Z in [(h0,2*g0,-h0),(t0+2*h0*g0,-2*(h0*h0-g0*g0),t0-2*h0*g0)]:
        for i,j in idx(l-2):
            r=[0]*(l+1)
            r[i:i+3]=[Z*(j+1)*(j+2),Y*(i+1)*(j+1),X*(i+1)*(i+2)]
            a.append([v%p for v in r])
    if l==2:a.append([2,0,2])
    return a
def solve(A,B):
    det=1
    size=len(A[0])
    for k in range(size):
        r=next(i for i in range(k,size) if A[i][k])
        if r!=k:
            A[k],A[r]=A[r],A[k]
            B[k],B[r]=B[r],B[k]
            det=-det
        v=A[k][k]
        det=det*v%p
        scale=pow(v,-1,p)
        A[k]=[x*scale%p for x in A[k]]
        B[k]=acc({},B[k],scale)
        for i in range(len(A)):
            if i==k:continue
            c=A[i][k]
            A[i]=[(x-c*y)%p for x,y in zip(A[i],A[k])]
            acc(B[i],B[k],-c)
    return B[:size],B[size:],det
def run():
    global order
    f={(1,0):m,(0,1):n}
    t=scalar({0:t0})
    constraints=[]
    for l in range(2,8):
        order=l-1
        tv,ty=rows(f,t)[1]
        for i,j in idx(l-1):
            b=tv.get((i-1,j),{}) if i else ty.get((0,j-1),{})
            t[i,j]=acc({},b,pow(i or j,-1,p))
        low=[]
        for a,b in rows(f,t):
            curl=plus((deriv(b,0),1),(deriv(a,1),-1))
            low.extend(acc({},curl.get(k,{}),-1) for k in idx(l-2))
        if l==2:low.append(Q.copy())
        assert all(weight(e)==l for v in low for e in v)
        solved,extra,det=solve(principal(l),low)
        f.update(zip(idx(l),solved))
        # Reinsert solved coefficients into the two original sheet curls.
        check=[]
        for a,b in rows(f,t):
            full=plus((deriv(b,0),1),(deriv(a,1),-1))
            check.extend(full.get(k,{}) for k in idx(l-2))
        assert all(not r for r in check[:l+1])
        assert check[l+1:]==[acc({},r,-1) for r in extra]
        print('order',l,'leading determinant',det,'unused',len(extra))
        constraints.extend((l,v) for v in extra)
    basis=monomials(9)
    matrix=[]
    for l,v in constraints:
        for x in monomials(9-l):
            row=mul(v,{x:1})
            assert set(row)<=set(basis)
            matrix.append([row.get(e,0) for e in basis])
    assert (len(matrix),len(basis))==(145,125)
    # Greedy row selection, fixing column order. Keep original indices.
    perm=list(range(len(matrix)))
    det=1
    for k in range(len(basis)):
        r=next(i for i in range(k,len(matrix)) if matrix[i][k])
        matrix[k],matrix[r]=matrix[r],matrix[k]
        perm[k],perm[r]=perm[r],perm[k]
        v=matrix[k][k]
        det=det*v%p
        scale=pow(v,-1,p)
        for i in range(k+1,len(matrix)):
            c=matrix[i][k]*scale%p
            if c:matrix[i]=[(x-c*y)%p for x,y in zip(matrix[i],matrix[k])]
    assert det!=0
    print('145 rows, 125 columns, rank 125 modulo',p)
    print('Determinant in pivot row order',det)
    print('Row indices from one in pivot order')
    print(' '.join(str(i+1) for i in perm[:125]))
if __name__=='__main__':run()
