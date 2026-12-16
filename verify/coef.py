from sympy import Rational as Q, Matrix, bernoulli
from math import prod
from itertools import product
def leading(w,i,r):
    return prod(Q(2*r-w-2*h,12) for h in range(i))
def mul(f,g):
    return [sum(f[i]*g[n-i]for i in range(n+1)) for n in range(3)]
def E(k):
    if k==0:return [1,0,0]
    a=-2*k/bernoulli(k)
    return [1,a,a*(1+2**(k-1))]
def diff(w,i,f):
    for j in range(i):
        f=[k*y-Q(w+2*j,12)*z for k,(y,z) in enumerate(zip(f,mul(E(2),f)))]
    return f
def system(j):
    T=[(0,0,1),(4,0,3),(3,2,6),(3,0,2),(0,0,0),(1,2,3),(1,0,1),(0,2,3)]
    B=[(0,2),(0,0),(0,0),(3,16),(0,1),(3,8),(0,0),(0,0)]
    C=[(0,0,0,1),(0,4,0,27),(3,0,2,24),(3,0,0,8),(0,0,0,0),(0,0,0,0),(0,0,0,0),(0,0,2,3)]
    R=[]
    d=[1,24,24];a=[1,6,0]
    for A,w,pol in [(T,[1,1],[[1,0,6],a]),(B,[2],[d]),(C,[2,3,1],[d,[1,72,270],a])]:
        for ii in product(range(6),repeat=len(w)):
            e=12-j-sum(w)-2*sum(ii)
            if e<0 or e==2:continue
            row=[r[-1]*prod(leading(u,i,h)for u,i,h in zip(w,ii,r))for r in A]
            f=E(e)
            for u,i,g in zip(w,ii,pol): f=mul(f,diff(u,i,g))
            if j==0:
                # q^2 + 48 q + ... for weight 26
                h=E(26)
                row.append(A[0][-1]*(f[2]+48*f[1]-(h[2]+48*h[1])*f[0]))
            R.append(row)
    return Matrix(R)
if __name__=='__main__':
 for j in (0,2,4):
    M=system(j)
    print(j,M.rank())
    for v in M.nullspace():
        print(list(v))
        if j==0:assert list(v)==[32508,378,216,2184,131544,9072,63504,6048,1]
        if j==2:assert v[1] and v[2] and v[3]
        if j==4:assert v[3]==3*(v[1]-v[2])
