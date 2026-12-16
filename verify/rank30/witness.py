"""Independent certificate check for the seven axes requiring the last test.

The text file gives 945 multipliers per axis.  Points are sorted
lexicographically by their coordinates multiplied by d, and the blocks
are H, its entrywise square, and 3I+B, in that order.
"""
import numpy as np
from pathlib import Path
import sys,gzip
root=Path(__file__).resolve().parent
cases={610673:[1],613541:[0,1],614915:[0,1],614917:[0,1]}
p=101

def shell(d,t,x):
    # Coordinate products and norm in the basis of the standard neighbour.
    # Enumerate the whole shell in M* by cyclic residues, then impose N.
    m=(x@x)//d
    g=(m*(d+1)//2 if d%2 else (m+t*d)//2)%d
    h=x.copy()
    h[0]-=d*g
    s=[]
    def visit(i,remaining):
        if i==30:
            if remaining==0 and not ((v@h)%(d*d)):
                s.append(v.copy())
            return
        for cost,a in opts[i]:
            if cost>remaining: break
            v[i]=a
            visit(i+1,remaining-cost)
    for k in range(d):
        r=k*x%d
        base=np.minimum(r,d-r)**2
        room=3*d*d-base.sum()
        if room<0:continue
        opts=[sorted((a*a-u,a) for a in range(y-2*d,2*d,d) if a*a-u<=room)
              for y,u in zip(r,base)]
        v=np.zeros(30,dtype=int)
        visit(0,room)
    assert len(set(map(tuple,s)))==len(s)
    return np.array(sorted(map(tuple,s)))

def instances():
    for line in gzip.open(root/'b.txt.gz','rt'):
        if int(line.split(' ',1)[0]) not in cases:continue
        i,d,t,n,*raw=map(int,line.split())
        x,c,b=np.reshape(raw,(3,30))
        W=shell(d,t,x)
        for j in cases[i]:
            v=W[(W@c==d*d)&(W@b==(1-2*j)*d*d)]
            assert v.shape==(315,30)
            H=3*((v@v.T)//(d*d))-1
            A=np.vstack([H,H**2,3*np.eye(len(v),dtype=int)+(H==-4)])
            f=np.repeat([0,432,3],315)
            yield i,j,A,f

def solve(A,f):
    # Solve A^t x=0 with f^t x=1, using modular row reduction.
    M=np.vstack((A.T,f))%p
    U=np.zeros((316,946),dtype=int)
    U[:,:945]=M
    U[-1,-1]=1
    r=0;ind=[]
    for i in range(945):
        nz=np.flatnonzero(U[r:,i])
        if len(nz)==0:continue
        k=r+nz[0]
        U[[k,r]]=U[[r,k]]
        U[r]=U[r]*pow(int(U[r,i]),-1,p)%p
        K=np.flatnonzero(U[:,i])
        K=K[K!=r]
        U[K,i:]=(U[K,i:]-U[K,i,None]*U[r,i:])%p
        ind.append(i);r+=1
    z=np.zeros(945,dtype=int);z[ind]=U[:r,-1]
    return z

if __name__=="__main__":
    create=sys.argv[1:]==['--generate']
    if not create:
        W={tuple(s[:2]):s[2:] for s in np.loadtxt(root/"witness.txt",dtype=int)}
    seen=set()
    for i,j,A,f in instances():
        x=solve(A,f) if create else W[i,j]
        assert np.all((x@A)%p==0) and (x@f)%p==1
        if create:print(i,j,*x)
        seen.add((i,j))
    assert seen=={(i,j) for i in cases for j in cases[i]}
    if not create:print('Seven exact left certificates over F_101 checked.')
