import numpy as np, itertools, sys
quad=list(itertools.combinations_with_replacement(range(28),2))
Q=np.array([[int(c) for c in l.strip()] for l in open(sys.argv[1]) if l.strip()],dtype=np.int64)%3
p=int(sys.argv[2])
ss=[k for k,(i,j) in enumerate(quad) if i>=p and j>=p]
def rref(A):
    A=A.copy()%3;r=0;piv=[]
    for j in range(A.shape[1]):
        pr=np.flatnonzero(A[r:,j])
        if not len(pr):continue
        h=r+pr[0];A[[r,h]]=A[[h,r]];A[r]=A[r]*A[r,j]%3
        nz=np.flatnonzero(A[:,j]);nz=nz[nz!=r];A[nz]=(A[nz]-A[nz,j,None]*A[r])%3
        piv.append(j);r+=1
        if r==A.shape[0]:break
    return A[:r],piv
# left nullspace of Q[:,ss]: rref of [Q[:,ss] | I]
aug=np.concatenate([Q[:,ss],np.eye(len(Q),dtype=np.int64)],1)
R,piv=rref(aug)
N=R[[t for t,pv in enumerate(piv) if pv>=len(ss)],len(ss):]
N=np.vstack([N,R[len(piv):,len(ss):]]) if False else N
Qp=(N@Q)%3
assert not Qp[:,ss].any()
Qp,_=rref(Qp)
print(len(Q),len(Qp),file=sys.stderr)
with open(sys.argv[3],'w') as f:
    print(p,len(Qp),len(Q),file=f)
    for M in (Qp,Q):
        for row in M: print(''.join(map(str,row)),file=f)
