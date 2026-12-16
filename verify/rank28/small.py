from prepare import *
def reduce3(M):
 M=M.copy()%3
 r=0;p=[]
 for j in range(M.shape[1]):
    a=np.flatnonzero(M[r:,j])
    if not len(a):continue
    h=r+a[0];M[[r,h]]=M[[h,r]]
    M[r]=M[r]*M[r,j]%3
    x=np.flatnonzero(M[:,j]);x=x[x!=r]
    M[x]=(M[x]-M[x,j,None]*M[r])%3
    p.append(j);r+=1
 return M[:r],p
def null(M):
 B,p=reduce3(M)
 I=np.delete(np.arange(M.shape[1]),p)
 X=np.zeros((M.shape[1],len(I)),dtype=int)
 X[I]=np.eye(len(I),dtype=int)
 X[p]=-B[:,I]
 return X%3
def equations(i,s='q'):
 C=np.array([list(map(int,l.strip()))for l in open('s%d.%s'%(i,s))])
 return C
def setup(i):
 V=np.loadtxt('points%d'%i,dtype=int)
 F,V=V[3360:],V[:3360]
 return F,V
def check36():
 i=36;F,V=setup(i)
 S=np.fromfile('s36','b').reshape(28,-1).T.astype(int)
 R,p=reduce3(S)
 K=null(R)
 assert K.shape==(28,14) and np.all(R@K%3==0)
 np.savetxt("ker36",K,fmt="%d")
 a,b=np.triu_indices(28)
 B=equations(i)
 M=B.copy()
 for x in R:
    t=x[a]*x[b]*(1+(a!=b))
    M=np.vstack([M,t])
 print('R',R.shape, 'ranks',len(reduce3(B)[1]),len(reduce3(M)[1]),np.sum(K.T@K%3))
 assert len(reduce3(B)[1])==len(reduce3(M)[1])
 # ternary Fourier sum w(v)(zeta^(v q)+zeta^(-v q)), zeta^3=1.
 V0=(V@K%3)@(3**np.arange(K.shape[1]))
 n=3**K.shape[1]
 def sums(u):
    P=np.bincount(V0,weights=u,minlength=n).astype('i8')
    Q=np.zeros_like(P)
    for j in range(K.shape[1]):
        x,y,z=P.reshape(-1,3,3**j).transpose(1,0,2)
        d,e,f=Q.reshape(-1,3,3**j).transpose(1,0,2)
        h=np.stack([x+y+z,x-e+f-z,x-f+e-y],axis=1)
        k=np.stack([d+e+f,d+y-e-z,d+z-f-y],axis=1)
        P,Q=h.ravel(),k.ravel()
    return 2*P-Q
 U=np.flatnonzero(sums(np.ones(len(V),int))==3*1092-len(V))
 print('size',len(U),flush=True)
 for j in range(5):
    u=V[:,j]**2
    U=U[sums(u)[U]==3*468*F[j,j]-sum(u)]
    print('sq',len(U),flush=True)
    if len(U)<1000:break
 for l in U:
    a=K@(l//(3**np.arange(K.shape[1]))%3)
    Y=V[V@a%3==0];assert len(Y)==1092
    assert not np.array_equal(Y.T@Y,F*468)
if __name__=='__main__':check36()
