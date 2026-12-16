from prepare import *
def mat(V):
 x=V%9
 pairs=np.array(list(comb(range(28),2)))
 a,b=pairs.T
 W=(x[:,a]*x[:,b]%9).astype('f')
 # (univariate v.q)^4 in reduced ternary variables, valid for q=-1,0,+1
 Z=(W**2*(a==b)+4*(x[:,a]**3*x[:,b]+x[:,a]*x[:,b]**3)*(a!=b)-2*W*(1+(a!=b)))%9
 C=np.array([s for s in comb(range(28),4)if s[0]!=s[2]and s[1]!=s[3]])
 blocks=[W.T@Z.astype('f')]
 for j in range(0,len(C),512):
    l=C[j:j+512]
    m=24//(2**(l[:,1:]==l[:,:-1]).sum(1))
    y=(x[:,l[:,0]]*x[:,l[:,1]]*x[:,l[:,2]]*x[:,l[:,3]]*m)%9
    blocks.append(W.T@y.astype('f'))
 B=np.column_stack(blocks).astype('i')
 assert not (B%3).any()
 B=B//3%3
 # Check coefficient order and the reduction by x^3=x using direct evaluation.
 rng=np.random.default_rng(736)
 for _ in range(3):
    q=rng.integers(-1,2,28)
    z=np.r_[q[a]*q[b],q[C].prod(1)]
    Y=V[V@q%3==0]
    assert not np.any(((Y.T@Y)[a,b]-3*(B@z))%9)
 return B
