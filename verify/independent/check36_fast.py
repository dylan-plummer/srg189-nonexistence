import sys, os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools
from psprep_lib import rref
i=36
S=np.load('S_36.npy').astype(np.int64)%3
U=np.load('U_full_36.npy')
T=os.environ['REPLAY']
F=np.loadtxt(f'{T}/points{i}',dtype=np.int64)[3360:]
R,piv=rref(S.reshape(-1,28))
print('rank of flattened S (forms in last argument):',len(R))
# kernel K of the forms
free=[c for c in range(28) if c not in piv]
K=np.zeros((28,len(free)),dtype=np.int64)
for t,c in enumerate(free):
    K[c,t]=1
    for r,pc in enumerate(piv): K[pc,t]=(-R[r,c])%3
assert not (R@K%3).any()
# squares of the forms must lie in span of own quadratic rows
quad=list(itertools.combinations_with_replacement(range(28),2))
Q=np.array([[int(c) for c in l.strip()] for l in open('q_36.txt') if l.strip()],dtype=np.int64)%3
sq=[]
for x in R:
    sq.append([(x[a]*x[b]*(1 if a==b else 2))%3 for a,b in quad])
r0=len(rref(Q)[1]); r1=len(rref(np.vstack([Q,np.array(sq)]))[1])
print('quadratic rank',r0,'with squares',r1)
assert r0==r1
d=K.shape[1]; W=(U@K%3).astype(np.float32)
size=0;mom=0;nz=0;diagpass=0
U2=(U.astype(np.float64)**2).astype(np.float32); assert (U.astype(np.int64)**2).max()*3360<2**24
Fd=np.diag(F).astype(np.float32)
allt=np.array(list(itertools.product(range(3),repeat=d)),dtype=np.float32)
for b in range(0,len(allt),50000):
    Tm=allt[b:b+50000]
    P=(W@Tm.T)%3
    cnt=(P==0).sum(0)
    Z=(P==0).astype(np.float32)
    dg=(U2.T@Z)            # diagonal second moments of U_a, exact (< 2^24)
    okd=(cnt==1092)&np.all(dg==468*Fd[:,None],axis=0)
    size+=int((cnt==1092).sum()); diagpass+=int(okd.sum())
    for j in np.flatnonzero(okd):
        a=(K@Tm[j].astype(np.int64))%3
        Y=U[(U@a)%3==0]
        if np.array_equal(Y.T@Y,468*F): mom+=1
print(f'input 36: dim {d}, vectors {len(allt)}, size-1092 {size}, all 28 diagonal moments pass {diagpass}, full moment passes {mom}')
