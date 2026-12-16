from prepare import *
from itertools import combinations,permutations
ALL=np.array([s for s in comb(range(28),6) if all(s[i]!=s[i+2] for i in range(4))],dtype='b')
def sw(v):
    n=28
    V=(v%3).astype('f')
    # T stored by cubes
    c=np.array([a for a in comb(range(n),3) if a[0]!=a[2]])
    X=(V[:,c[:,0]] * V[:,c[:,1]] * V[:,c[:,2]]).astype(int)%3
    X=X.astype('f')
    D=(X.T@X).astype('i')%3
    B=np.full((n,n,n),len(c),dtype=int)
    for p in permutations(range(3)):
        B[tuple(c[:,p].T)]=np.arange(len(c))
    D=np.pad(D,((0,1),(0,1)))
    def t(a,b,c,d,e,f):
        return D[B[a,b,c],B[d,e,f]]
    S=np.zeros((n,)*4,dtype='b')
    def put(a,b,c,d,x):
        for p in permutations((a,b,c,d)):S[p]=x%3
    for a,b,c,d in combinations(range(n),4):
        i=next(i for i in range(n)if i not in (a,b,c,d))
        put(a,b,c,d,t(a,b,c,d,i,i))
    for a,b in combinations(range(n),2):
        y=[i for i in range(n)if i!=a and i!=b]
        i,j,k=y[:3]
        w=(t(a,b,i,i,j,j)+t(a,b,i,i,k,k)-t(a,b,j,j,k,k))*2%3
        put(a,b,i,i,w)
        for h in y[1:]:put(a,b,h,h,t(a,b,i,i,h,h)-w)
    def edge(i,j,k):return int(t(i,i,j,j,k,k))
    # Add a common scalar to all S_iijj to set S_0011=0.
    # get x_02-x_01 with shared vertex 0 and auxiliaries 3,4
    # t023-t013 = x02-x01+x23-x13; use 04 & 34 for the other pair sums.
    def diff(a,b,c):
        i,j=[k for k in range(n)if k not in (a,b,c)][:2]
        return (edge(a,b,i)-edge(a,c,i)+edge(a,b,j)-edge(a,c,j)-edge(i,b,j)+edge(i,c,j))*2%3
    for j in range(2,n):put(0,0,j,j,diff(0,j,1))
    for i,j in combinations(range(1,n),2):put(i,i,j,j,edge(0,i,j)-S[0,0,i,i]-S[0,0,j,j])
    # verify equality on all multisets with multiplicities at most 2
    d=ALL
    y=t(*d.T).copy()
    for k in range(5):
        u=d[d[:,k]==d[:,k+1]]
        y[d[:,k]==d[:,k+1]]-=S[tuple(np.delete(u,[k,k+1],1).T)]
    print('check',np.unique(y%3,return_counts=True),flush=True)
    assert not np.any(y%3)
    return S
if __name__=='__main__':
 import sys
 for i in map(int,sys.argv[1:]):
    G,V=data(i)
    V=np.loadtxt('points%d'%i,dtype=int)[:3360]
    c,d=np.triu_indices(28)
    P=((V[:,c]*V[:,d])%3).astype("f")
    assert not np.any((P.T@P).astype(int)%3)
    S=sw(V)
    if i in (37,38):
        from polar import mat
        mat(V).astype('b').tofile('s%d.p'%i)
    S.tofile('s%d'%i)
