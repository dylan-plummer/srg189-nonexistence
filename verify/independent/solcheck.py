import numpy as np,sys
i=int(sys.argv[1]); U=np.load(f'U_full_{i}.npy')
import os
T=os.environ['REPLAY']
F=np.loadtxt(f'{T}/points{i}',dtype=np.int64)[3360:]
sols=set()
for l in open(sys.argv[2]):
    a=np.array([int(c) for c in l.strip()]); a[a==2]=-1
    k=np.flatnonzero(a)[0]
    if a[k]<0:a=-a
    sols.add(tuple(a))
size=0;mom=0
for a in sols:
    a=np.array(a); Y=U[(U@a)%3==0]
    if len(Y)==1092:
        size+=1
        if np.array_equal(Y.T@Y,468*F): mom+=1
print(f'input {i}: quadratic solutions (projective) {len(sols)}, size-1092 hits {size}, moment passes {mom}')
