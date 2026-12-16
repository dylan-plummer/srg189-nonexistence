"""Own generator of the linearized quartic system (Pluecker rows + isotropy, optional mod-9 polar rows).
Writes int8 dense matrix (rows x ncols) with quartic columns first, 406 quadratic columns last."""
import numpy as np, itertools, sys
n=28
i_in=int(sys.argv[1]); nrows=int(sys.argv[2]); seed=int(sys.argv[3]); polar=len(sys.argv)>4 and sys.argv[4]=='polar'
out=sys.argv[5] if len(sys.argv)>5 else f'xl_{i_in}.bin'
S=np.load(f'S_{i_in}.npy').astype(np.int64)
# reduced monomials: exponent vector with entries<=2; quartic = degree 4, quadratic = degree 2
quart=[];quad=[]
for c in itertools.combinations_with_replacement(range(n),4):
    e=np.bincount(c,minlength=n)
    if e.max()<=2: quart.append(c)
for c in itertools.combinations_with_replacement(range(n),2): quad.append(c)
assert len(quart)==30681 and len(quad)==406
col={m:k for k,m in enumerate(quart)}; col.update({m:30681+k for k,m in enumerate(quad)})
NC=30681+406
def reduce(c):
    """multiset of 4 indices -> reduced monomial key (sorted tuple) under a^3=a"""
    e=np.bincount(c,minlength=n)
    e=np.where(e>=3,e-2,e)
    return tuple(sorted(np.repeat(np.arange(n),e)))
# precompute index table for 4-tuples
idx=np.zeros((n,)*4,dtype=np.int32)
for c in itertools.combinations_with_replacement(range(n),4):
    k=col[reduce(list(c))]
    for p in set(itertools.permutations(c)): idx[p]=k
rows=[]
def iso_rows():
    R=[]
    for i in range(n):
        for j in range(i,n):
            r=np.zeros(NC,dtype=np.int64)
            for h in range(n): r[idx[i,j,h,h]]+=1
            R.append(r%3)
    r=np.zeros(NC,dtype=np.int64)
    for h in range(n): r[col[(h,h)]]+=1
    R.append(r%3); return R
def plucker(i,j,k,l):
    # B_a(a_i e_j - a_j e_i, a_k e_l - a_l e_k), B_a(x,y)=S(a,a,x,y)
    r=np.zeros(NC,dtype=np.int64)
    for (x,y,p,q,s) in ((i,k,j,l,1),(i,l,j,k,-1),(j,k,i,l,-1),(j,l,i,k,1)):
        np.add.at(r,idx[x,y].ravel(),s*S[:,:,p,q].ravel())
    return r%3
pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
fam=sys.argv[6] if len(sys.argv)>6 else 'all'
if fam=='all': allP=[(p,q) for a,p in enumerate(pairs) for q in pairs[a:]]
else: allP=[((i,j),(k,l)) for i in range(n) for j in range(i+1,n) for k in range(i,n) for l in range(max(k+1,j),n)]
print('family',fam,len(allP),file=sys.stderr)
rng=np.random.default_rng(seed)
sel=np.arange(len(allP)) if nrows<=0 else rng.choice(len(allP),size=nrows-407,replace=False)
R=iso_rows()
for s in sel:
    (i,j),(k,l)=allP[s]; R.append(plucker(i,j,k,l))
if polar:
    U=np.load(f'U_full_{i_in}.npy').astype(np.int64)%9   # integer U = V M  (mod 9)
    # monomial value matrices: for quartic reduced monomial with multiplicities, coefficient of that monomial in (va)^4 after reduction
    # compute (va)^4 coefficient tensor via idx: coeff[k] = sum over 4-tuples mapping to k of prod v
    a4=np.zeros((len(U),NC),dtype=np.int64)
    for c in itertools.combinations_with_replacement(range(n),4):
        perms=len(set(itertools.permutations(c)))
        a4[:,idx[c]]+=perms*U[:,c[0]]*U[:,c[1]]%9*U[:,c[2]]*U[:,c[3]]%9
    a4%=9
    a2=np.zeros((len(U),NC),dtype=np.int64)
    for c in itertools.combinations_with_replacement(range(n),2):
        mult=1 if c[0]==c[1] else 2
        a2[:,col[c]]+=mult*U[:,c[0]]*U[:,c[1]]
    poly=(a4-2*a2)%9
    for p in range(n):
        for q in range(p,n):
            w=U[:,p]*U[:,q]%9
            r=(w@poly)%9
            assert not (r%3).any(), 'polar coefficient not divisible by 3'
            R.append((r//3)%3)
M=np.array(R,dtype=np.int8)
print('rows',len(M),file=sys.stderr)
M.tofile(out); print(M.shape,out)
