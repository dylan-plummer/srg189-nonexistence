import numpy as np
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
