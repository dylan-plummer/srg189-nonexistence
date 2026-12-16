"""Use the paper's transformed rows U (points file) but verify U=VM, M valid; then own S."""
import numpy as np, sys, os
from sympy import Matrix
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from r28_indep import tensor_checks
import os
T=os.environ['REPLAY']
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','rank28')
for i in map(int,sys.argv[1:]):
    P=np.loadtxt(f'{T}/points{i}',dtype=np.int64); U,F=P[:3360],P[3360:]
    z=np.load(f'{D}/l{i}.npz'); G=z['G'].astype(np.int64); V=z['V'].astype(np.int64)
    # pick 28 independent rows of V, solve M exactly
    idx=[];r=0
    for k in range(3360):
        if Matrix(V[idx+[k]].tolist()).rank()>len(idx): idx.append(k)
        if len(idx)==28: break
    Mq=Matrix(V[idx].tolist()).inv()*Matrix(U[idx].tolist())
    assert all(x.q==1 for x in Mq), 'M not integral'
    M=np.array(Mq.tolist(),dtype=np.int64)
    assert np.array_equal(V@M,U), 'U != V M'
    assert int(Matrix(M.tolist()).det())%3!=0
    Dp=Matrix(M.T.tolist())*Matrix(G.tolist()).inv()*Matrix(M.tolist())
    assert all(x.q==1 for x in Dp) and np.array_equal(np.array(Dp.tolist(),dtype=np.int64),F)
    assert np.array_equal(F%3,np.eye(28,dtype=np.int64))
    assert np.array_equal(U.T@U,1440*F)
    S=tensor_checks(U)
    np.save(f'S_{i}.npy',S.astype(np.int8)); np.save(f'U_full_{i}.npy',U)
    print(i,'their-basis ok: U=VM, D=M^T G^-1 M == F, F=I mod 3, U^TU=1440F, own S verified',flush=True)
