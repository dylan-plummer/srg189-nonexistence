from small import *
import sys
def split(i,n,f):
    Z=equations(i,f)
    a,b=np.triu_indices(28)
    M=null(Z[:,a>=n].T)
    Q=M.T@Z%3
    assert len(Q) and not Q[:,a>=n].any()
    A=np.zeros((len(Q)+len(Z),28,28),int)
    A[:,a,b]=np.vstack((Q,Z))
    with open('split%d'%i,'w') as out:
        print(n,len(Q),len(Z),file=out)
        for r in A:print(''.join(map(str,r.ravel())),file=out)
if __name__=='__main__':split(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
