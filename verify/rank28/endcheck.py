from small import *
import sys
def verify(i):
 H,V=setup(i)
 hits=0
 for line in open("out%d"%i):
    if line.startswith('end '):
        print(line.strip(),flush=True)
        assert int(line.split()[-1])==hits
        return
    assert line.startswith('test ')
    q=np.fromiter(map(int,line.split()[1]),int)
    Y=V[V@q%3==0]
    assert len(Y)==1092
    if (Y[:,0]@Y[:,0]==468*H[0,0]) and np.array_equal(Y.T@Y,468*H):
         raise ValueError((i,q))
    hits+=1
 raise ValueError('incomplete')
if __name__=='__main__':verify(int(sys.argv[1]))
