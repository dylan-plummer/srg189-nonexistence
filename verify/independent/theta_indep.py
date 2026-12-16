"""Independent recomputation of Lemma (theta) for the 189 proof.
Different from coef.py: full q-series (in q^(1/6)) for every matching class,
Serre derivatives on full series, several target weights K with dim M_K = 2,
and extra matching lattices (D12 for the binary part, E6 or A2(2) for p)."""
from fractions import Fraction as Fr
from itertools import product
from sympy import Matrix, Rational, bernoulli, divisor_sigma
import numpy as np

PREC=12  # exponents in units of 1/6, up to q^2
def cartan(typ,n):
    G=2*np.eye(n,dtype=int)
    if typ=='A':
        for i in range(n-1):G[i,i+1]=G[i+1,i]=-1
    if typ=='D':
        for i in range(n-2):G[i,i+1]=G[i+1,i]=-1
        G[n-3,n-1]=G[n-1,n-3]=-1
    if typ=='E':
        for i in range(n-2):G[i,i+1]=G[i+1,i]=-1  # chain 0..n-2
        G[2,n-1]=G[n-1,2]=-1
    return G
def classes(G,maxnorm=4):
    """vectors of dual lattice with norm<=maxnorm grouped by class; returns
    dict class-> {norm(Fraction): count}. Enumerate via coefficient bound."""
    n=len(G);Gi=Matrix(G.tolist()).inv();d=int(Matrix(G.tolist()).det())
    Gi=np.array((Gi*d).tolist(),dtype=np.int64)
    # dual vector y = Gi^T r /d in basis coords; r = pairings with basis (integers)
    # norm = r^T Gi r / d. Bound |r_i|^2 <= norm * G_ii
    B=int((maxnorm*max(G[i,i] for i in range(n)))**0.5)+1
    out={}
    rng=range(-B,B+1)
    R=np.array(list(product(rng,repeat=n)),dtype=np.int64)
    N=np.einsum('ij,jk,ik->i',R,Gi,R)
    keep=N<=maxnorm*d
    for r,nn in zip(R[keep],N[keep]):
        cl=tuple(((Gi@r)%d).tolist())
        out.setdefault(cl,{}).setdefault(Fr(int(nn),d),0)
        out[cl][Fr(int(nn),d)]+=1
    return out,d
def scaled(G,k): return G*k
def series_by_classnorm(G):
    """group classes by their min-norm type mod 2 -> q-series list(len PREC+1)
    with exponent index e meaning q^(e/6). Check classes with same norm mod 2
    have identical series (needed for well-definedness of matching by norm)."""
    cl,d=classes(G)
    bytype={}
    for c,dd in cl.items():
        s=[0]*(PREC+1)
        for nn,m in dd.items():
            e=nn/2*6
            assert e.denominator==1
            if e<=PREC:s[int(e)]+=m
        key=min(dd)%2
        if key in bytype: assert bytype[key][0]==s,(key,bytype[key][0],s)
        bytype.setdefault(key,[s,0]);bytype[key][1]+=1
    return {k:v[0] for k,v in bytype.items()}
def E(k):
    s=[Rational(0)]*(PREC+1)
    if k==0: s[0]=Rational(1);return s
    a=-2*k/bernoulli(k)
    s[0]=Rational(1)
    for n in (1,2): s[6*n]=a*divisor_sigma(n,k-1)
    return s
def mul(f,g):
    return [sum(f[i]*g[e-i] for i in range(e+1)) for e in range(PREC+1)]
def serre(f,w):
    E2=E(2)
    t=mul(E2,f)
    return [Rational(e,6)*f[e]-Rational(w,12)*t[e] for e in range(PREC+1)]
def deriv(f,w,a):
    for h in range(a): f=serre(f,w+2*h)
    return f
# L side: classes of D(L)= <p:2/3> + <b:4/3> + D2(norm 1).  Shell types as in the paper.
# For each L class type we record (shell letter, exponent index of first norm, number of classes).
shell={'A':(0,Fr(4)), 'P':(1,Fr(8,3)),'Q':(2,Fr(7,3)),'Y':(3,Fr(3)),'Z':(4,Fr(4)),'W':(5,Fr(3)),'R':(6,Fr(11,3)),'B':(7,Fr(10,3))}
# L class (tp,tb,u) with tp,tb in {0,1,2}, u in {0,1} (u=1 means nonzero binary class; 3 of them)
def Ltype(tp,tb,u):
    key=( tp!=0, tb!=0, u)
    return {(0,0,0):'A',(1,0,0):'P',(0,1,1):'Q',(0,0,1):'Y',(1,1,0):'Z',(1,1,1):'W',(1,0,1):'R',(0,1,0):'B'}[key]
# matching factor data: each factor matched to a component; norm of matched class must be -q mod 2
A2=cartan('A',2);D4=cartan('D',4);E6=cartan('E',6);D12=cartan('D',12)
fac={'A2':series_by_classnorm(A2),'A22':series_by_classnorm(scaled(A2,2)),
     'D4':series_by_classnorm(D4),'E6':series_by_classnorm(E6)}
print({k:{str(a):b for a,b in v.items()} for k,v in fac.items()})

def Dn_series(n):
    """class series of D_n via coordinates: class0 even-sum integer, v odd-sum,
    s/c half-integer (identical series for s,c when counted with signs)."""
    # integer coordinate generating poly by parity: exponent index of x^2 is 3x^2
    ev=[0]*(PREC+1);od=[0]*(PREC+1);ev[0]=1
    for _ in range(n):
        ne=[0]*(PREC+1);no=[0]*(PREC+1)
        for x in range(-2,3):
            e=3*x*x
            for i in range(PREC+1-e):
                if x%2==0: ne[i+e]+=ev[i];no[i+e]+=od[i]
                else: ne[i+e]+=od[i];no[i+e]+=ev[i]
        ev,od=ne,no
    # half-integers: x=±1/2 (index 3/4..) -> norm n/4 minimum; for n=12 norm 3 index 9
    h=[0]*(PREC*4+1);h[0]=1   # in units of 1/24 of q-exponent... use norm*12 units
    for _ in range(n):
        nh=[0]*(PREC*4+1)
        for x2 in (1,9):  # (2x)^2 for x=±1/2, ±3/2 ; norm x^2 = x2/4 ; index 3*x2/4 -> units of 1/4 index
            e=3*x2
            for i in range(len(h)-e):nh[i+e]+=2*h[i]
        h=nh
    hs=[0]*(PREC+1)
    for i,c in enumerate(h):
        if c and i%4==0 and i//4<=PREC: hs[i//4]+=c//2   # split evenly between s and c
    return {Fr(0):ev, Fr(n%8,4)%2 if False else Fr(1):od, 'half':hs}
W={'A2':1,'A22':1,'D4':2,'E6':3,'D12':6}
qc={'p':lambda c:Fr(2,3) if c[0] else Fr(0),'b':lambda c:Fr(4,3) if c[1] else Fr(0),'u':lambda c:Fr(1) if c[2] else Fr(0)}
letters='APQYZWRB'
Lclasses=[(tp,tb,u) for tp in range(3) for tb in range(3) for u in range(4)]
def Ltheta(c,j):
    """dict index -> vector over 9 vars (8 letters + origin)"""
    f={}
    let=Ltype(c[0],c[1],1 if c[2] else 0)
    k,N=shell[let];f[int(3*N)]=[0]*9;f[int(3*N)][k]=Fr(1)  # shell letter sums over all classes of type; divide later
    if c==(0,0,0) and j==0: f[0]=[0]*9;f[0][8]=Fr(1)
    return f,let
ncls={l:sum(1 for c in Lclasses if Ltype(c[0],c[1],1 if c[2] else 0)==l) for l in letters}
def contract(j,test,ders,K,ext=None):
    """test: list of (factor, components). returns functional value as vector over 9 vars, or None"""
    wsum=sum(W[f] for f,_ in test); e=K-(14+j)-wsum-2*sum(ders)
    if e<0 or e==2: return None
    tot=[[Fr(0)]*9 for _ in range(PREC+1)]
    Ee=E(e)
    exts=[None] if ext is None else [1,2]
    for sgn in exts:
      for c in Lclasses:
        if sgn is not None and c[1]!=(sgn*c[0])%3: continue  # class in E_pm^*: tb = +-tp
        Lf,let=Ltheta(c,j)
        M=Ee
        for (fname,comps),a in zip(test,ders):
            key=(-sum(qc[x](c) for x in comps))%2
            s=fac[fname].get(key)
            if s is None: M=None;break
            M=mul(M,deriv([Rational(v) for v in s],W[fname],a))
        if M is None: continue
        for i0,vec in Lf.items():
            for i in range(PREC+1-i0):
                if M[i]==0: continue
                for v in range(9):
                    if vec[v]: tot[i0+i][v]+=Fr(int(M[i].p),int(M[i].q))*vec[v]/(ncls[let] if v<8 else 1)
    # any nonzero at non-integer exponent below q^2 is an inconsistency of the shell model
    for i in range(PREC+1):
        if i%6 and any(tot[i]): raise RuntimeError(('fractional exponent',test,i))
    a=-2*(K-12)/bernoulli(K-12) if K-12>0 else 0
    cc=a-24; EK=E(K)
    c0=EK[12]-cc*EK[6]
    return [tot[12][v]-Fr(int((cc).p),int((cc).q))*tot[6][v]-Fr(int(c0.p),int(c0.q))*tot[0][v] for v in range(9)]
tests=[('T',[('A22','pu'),('A2','b')],None),('C',[('D4','u'),('E6','p'),('A2','b')],None),
       ('D',[('D4','u')],1)]
from sympy import nsimplify
for j in (0,2,4):
    rows=[]
    for K in (16,18,20,22,26):
        for name,test,ext in tests:
            for ders in product(range(6),repeat=len(test)):
                r=contract(j,test,ders,K,ext)
                if r is not None and any(r): rows.append(r)
    Mx=Matrix([[Rational(x.numerator,x.denominator) for x in r] for r in rows])
    if j>0: Mx=Mx[:,:8]
    ns=Mx.nullspace()
    print('j',j,'rows',len(rows),'rank',Mx.rank(),'nullity',len(ns))
    for v in ns:
        v=list(v)
        if j==0: v=[x/v[-1] for x in v]
        print('  ',v)
    if j==4:
        # test whether Y-3(P-Q) vanishes on the solution space: functional (0,3,-3,-1,0,0,0,0) in rowspace?
        f=Matrix([[0,3,-3,-1,0,0,0,0]])
        print('  Y=3(P-Q) implied:', Mx.col_join(f).rank()==Mx.rank())
