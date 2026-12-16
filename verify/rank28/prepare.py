"""Verify the 36 inputs and tabulate the tensors used in the ternary sieve."""
from itertools import combinations_with_replacement as comb
from pathlib import Path
import numpy as np
from sympy import Matrix
import sys

here=Path(__file__).resolve().parent
ids=[i for i in range(1,39) if i not in [34,35]]
def data(i):
    with np.load(here/('l%d.npz'%i)) as D:
        G,V=D['G'].astype('i8'),D['V'].astype('i8')
    return G,V

# sqrt-free Fincke-Pohst in the integral LDL coordinates from leading minors
def rootfree(G):
    m=Matrix(G.tolist())
    U=G.copy().astype(object)
    n=len(U)
    prev=1
    for j in range(n):
        c=U[j,j]
        assert c>0
        R=U[j+1:,j+1:]*c-U[j+1:,j:j+1]*U[j:j+1,j+1:]
        assert not np.any(R%prev)
        U[j+1:,j+1:]=R//prev
        prev=c
    assert prev==1 and m.det(method='domain-ge')==1
    inv=np.array(m.inv().tolist(),dtype='i8')
    assert np.array_equal(G@inv,np.eye(n,dtype=int))
    return inv,U

def orthogonalize(H,V):
    # Use an orthonormal basis mod 3. V consists of coordinate ROWS,
    # so we change the basis on covectors, whose form is H=G^{-1}.
    rng=np.random.default_rng(189)
    S=[]
    for k in range(27):
        while True:
            a=rng.integers(-1,2,28)
            for b in S:a=(a-(b@H@a)*b+1)%3-1
            if a@H@a%3==1:break
        S.append(a)
    # The last line also has norm 1 since det H = 1.
    for a in np.eye(28,dtype=int):
        for b in S:a=(a-(b@H@a)*b+1)%3-1
        if a@H@a%3==1:break
    S.append(a)
    M=np.array(S).T
    F=M.T@H@M
    assert np.array_equal(F%3,np.eye(28))
    W=V@M
    assert abs(W).max()<1000 and abs(F).max()<100000
    return F,W

def validate(i,G,V):
    H,U=rootfree(G)
    # write out the scaled LDL decomposition for an integer-only search
    with open("ldl%d"%i,'w') as f:
        for k in range(28):print(*U[k,k:],file=f)
    assert abs(G).max()<=128 and abs(V).max()<=128 and abs(H).max()<1000
    assert V.shape==(3360,28) and G.shape==(28,28)
    assert np.array_equal(G,G.T)
    assert np.all(((V@G)*V).sum(1)==12)
    assert len(np.unique(np.vstack([V,-V]),axis=0))==6720
    even=(V%2==0).all(1)
    assert even.sum()==1120 and np.all((V[~even]@G-G.diagonal())%2==0)
    assert np.array_equal(V.T@V,1440*H)
    W=V[even]//2
    D=((W@G@W.T)!=0).astype('f')
    # All floats here and in the tensor contractions are exact nonnegative integers
    # below 2^24, including partial sums.
    fingerprint=tuple(np.bincount((D@D).astype(int).ravel()))
    H,V=orthogonalize(H,V)
    np.savetxt('points%d'%i,np.vstack((V,H)),fmt='%d')
    return fingerprint,V

if __name__=='__main__':
    seen=set()
    for i in ids:
        G,V=data(i)
        fp,V=validate(i,G,V)
        seen.add(fp)

    assert len(seen)==36
    print('36 distinct fingerprints, all supplied norm-three pairs checked')
