"""Independent checks of the rank-28 inputs (own code; uses only G and V from the npz files).
1) G unimodular, min 3, 1120 norm-3 lines; no char vector of norm 4; E* norm-3 lines = 3360,
   recomputed with PARI and compared with supplied V (as line sets).
2) pairwise distinct own fingerprint.
3) own mod-3 diagonalization M, U=VM; T2=T4=0; S by recipe; T6 = sym(I*S) on random tuples."""
import numpy as np, subprocess, sys, os, hashlib, itertools
from sympy import Matrix
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','rank28')
GP='gp'  # PARI/GP 2.15 on PATH
rng=np.random.default_rng(7)
def gp(cmd):
    p=subprocess.run([GP,'-q','-D','parisizemax=2G'],input=cmd,capture_output=True,text=True)
    if p.returncode: raise RuntimeError(p.stderr)
    return p.stdout
def gpmat(A): return 'Mat('+str([list(map(int,r)) for r in A]).replace('], [','; ').replace('[[','[').replace(']]',']')+')'
def enum(G):
    out=gp(f'''G={gpmat(G)};
 c=lift(Mod(G^-1*vector(28,i,G[i,i])~,2));
 P=mathnf(matconcat([2*matid(28),c]));Q=P~*G*P;
 A=qfminim(G,3,,2); W=qfminim(Q,12,,2);
 print(matdet(G)); print(qfminim(G,2,,2)[1]); print(A[1]);
 R=List(); for(k=1,#W[3], my(w=P*W[3][,k],n=w~*G*w); if(n%8==4 && w%2!=0, listput(R,[n,w~])));
 print(#R); for(k=1,#R, print(R[k][1]," ",R[k][2])); for(k=1,#A[3], print(3," ",2*A[3][,k]~));''')
    L=out.split('\n')
    det,n2,n3,nr=int(L[0]),int(L[1]),int(L[2]),int(L[3])
    rows=[];chars={}
    for l in L[4:]:
        if not l.strip(): continue
        n,vec=l.split(' ',1); vec=list(map(int,vec.strip('[]').split(',')))
        if int(n)==3: rows.append(vec)
        else: chars[int(n)]=chars.get(int(n),0)+1; 
        if int(n)==12: rows.append(vec)
    return det,n2,n3,chars,np.array(rows)
def canon(R):
    R=np.array(R); s=np.sign(R[np.arange(len(R)),(R!=0).argmax(1)]); return {tuple(r) for r in R*s[:,None]}
def diag_mod3(Q):
    """return M (integer, invertible mod 3) with M^T Q M = I mod 3"""
    n=len(Q); Q=Q%3; M=np.eye(n,dtype=np.int64); A=Q.copy()
    basis=[]
    # Gram-Schmidt on vectors (columns of M) w.r.t. form A
    vecs=[np.eye(n,dtype=np.int64)[:,i] for i in range(n)]
    out=[]
    while vecs:
        # find anisotropic vector
        cand=None
        for v in vecs:
            if v@Q@v%3: cand=v;break
        if cand is None:
            done=False
            for a,b in itertools.combinations(range(len(vecs)),2):
                for s in (1,2):
                    w=(vecs[a]+s*vecs[b])%3
                    if w@Q@w%3: cand=w;done=True;break
                if done:break
        assert cand is not None
        q=cand@Q@cand%3
        out.append((cand,q))
        newv=[]
        for v in vecs:
            v=(v-(v@Q@cand)*pow(int(q),-1,3)*cand)%3
            if v.any(): newv.append(v)
        # reduce to a basis of complement (dimension drop 1)
        B=np.array(newv)%3
        # row reduce over F3 to independent set
        Bm=Matrix(B.tolist()); 
        R=[];
        Mx=B.copy(); r=0
        for j in range(n):
            piv=[i for i in range(r,len(Mx)) if Mx[i,j]%3]
            if not piv: continue
            Mx[[r,piv[0]]]=Mx[[piv[0],r]]
            Mx[r]=Mx[r]*Mx[r,j]%3
            for i in range(len(Mx)):
                if i!=r and Mx[i,j]%3: Mx[i]=(Mx[i]-Mx[i,j]*Mx[r])%3
            r+=1
        vecs=[Mx[i] for i in range(r)]
        assert r==n-len(out)
    # now diagonal entries q in {1,2}; pair up the 2's: (u,v) with q=2,2 -> u+v, u-v have q=1 (2+2=4=1)
    ones=[c for c,q in out if q==1]; twos=[c for c,q in out if q==2]
    assert len(twos)%2==0
    for i in range(0,len(twos),2):
        u,v=twos[i],twos[i+1]; ones+= [(u+v)%3,(u-v)%3]
    M=np.array(ones).T
    assert np.array_equal(M.T@Q@M%3,np.eye(n,dtype=np.int64))
    return M
def fingerprint(Vn,G):
    X=Vn[:1120]  # doubled norm-3 vectors of N: inner products via G
    P=(X@G@X.T)//4
    prof=sorted(tuple(np.bincount(np.abs(r),minlength=4)) for r in P)
    P2=(np.abs(P)==1).astype(np.int64); T=np.diag(P2@P2@P2)
    return hashlib.sha1(str((prof,sorted(T.tolist()))).encode()).hexdigest()[:16]
def tensor_checks(U):
    n=28;U=U%3
    T2=U.T@U%3; assert not T2.any()
    T4=np.einsum('vi,vj,vk,vl->ijkl',U,U,U,U,optimize=True)%3; assert not T4.any()
    # T6 entries needed for recipe
    def T6(idx):
        p=np.ones(len(U),dtype=np.int64)
        for i in idx:p=p*U[:,i]
        return int(p.sum()%3)
    S=np.zeros((n,n,n,n),dtype=np.int64)
    def setS(idx,val):
        for perm in set(itertools.permutations(idx)): S[perm]=val%3
    # distinct i<j<k<l: S=T_{ijklhh}, h outside
    U2=U*U
    for i,j,k,l in itertools.combinations(range(n),4):
        h=next(x for x in range(n) if x not in (i,j,k,l))
        setS((i,j,k,l),int((U[:,i]*U[:,j]*U[:,k]*U[:,l]*U2[:,h]).sum()%3))
    # S_{ijkk}: for fixed i<j, pair sums S_ijkk+S_ijll=T_ijkkll, k,l outside {i,j}
    for i,j in itertools.combinations(range(n),2):
        others=[x for x in range(n) if x not in (i,j)]
        base=U[:,i]*U[:,j]
        Tkl=lambda k,l:int((base*U2[:,k]*U2[:,l]).sum()%3)
        k0,k1,k2=others[:3]
        # solve with three: s0+s1=a, s0+s2=b, s1+s2=c -> s0=(a+b-c)/2
        a,b,c=Tkl(k0,k1),Tkl(k0,k2),Tkl(k1,k2)
        s0=(a+b-c)*2%3
        setS((i,j,k0,k0),s0)
        for k in others[1:]: setS((i,j,k,k),Tkl(k0,k)-s0)
    # S_iijj: triangle sums S_iijj+S_iikk+S_jjkk=T_iijjkk, S_{0011}=0
    # unknowns s_{ij} on pairs; use s_{ij} = (t_{ijk}-s_ik-s_jk)
    t=lambda i,j,k:int((U2[:,i]*U2[:,j]*U2[:,k]).sum()%3)
    s=np.zeros((n,n),dtype=np.int64)
    # set s_{0,1}=0; s_{0,k}: free?? triangle (0,1,k): s01+s0k+s1k=t01k. Choose s0k=0 for all k (common-shift freedom is 1-dim; check consistency afterwards)
    # general solution: solve linear system over F3 for all pairs
    pairs=list(itertools.combinations(range(n),2)); pid={p:i for i,p in enumerate(pairs)}
    rows=[];rhs=[]
    for i,j,k in itertools.combinations(range(n),3):
        r=np.zeros(len(pairs),dtype=np.int64); r[pid[(i,j)]]=r[pid[(i,k)]]=r[pid[(j,k)]]=1; rows.append(r); rhs.append(t(i,j,k))
    A=np.array(rows);b=np.array(rhs)
    # solve via elimination mod 3
    Ab=np.concatenate([A,b[:,None]],1)%3; r=0; piv=[]
    for jj in range(len(pairs)):
        pr=np.flatnonzero(Ab[r:,jj]); 
        if not len(pr): continue
        h=r+pr[0]; Ab[[r,h]]=Ab[[h,r]]; Ab[r]=Ab[r]*Ab[r,jj]%3
        nz=np.flatnonzero(Ab[:,jj]); nz=nz[nz!=r]; Ab[nz]=(Ab[nz]-Ab[nz,jj,None]*Ab[r])%3
        piv.append(jj); r+=1
    assert not Ab[r:].any(), 'triangle system inconsistent'
    sol=np.zeros(len(pairs),dtype=np.int64)
    for q,jj in enumerate(piv): sol[jj]=Ab[q,-1]   # free vars = 0
    for (i,j),v in zip(pairs,sol): setS((i,i,j,j),v)
    # random multilinear test of T6 = sum_{a<b} I(x_a,x_b) S(rest)
    for trial in range(400):
        X=rng.integers(0,3,size=(6,n))
        lhs=int(np.prod(U@X.T%3,axis=1).sum()%3)
        rhs=0
        for a_,b_ in itertools.combinations(range(6),2):
            rest=[X[m] for m in range(6) if m not in (a_,b_)]
            rhs+=int(X[a_]@X[b_])*int(np.einsum('ijkl,i,j,k,l->',S,*rest))
        assert lhs==rhs%3,('T6 identity fails',trial)
    return S
if __name__=='__main__':
    ids=[int(f[1:-4]) for f in os.listdir(D) if f.endswith('.npz')]
    fps={}
    for i in sorted(ids):
        z=np.load(f'{D}/l{i}.npz'); G=z['G'].astype(np.int64); V=z['V'].astype(np.int64)
        det,n2,n3,chars,R=enum(G)
        assert det==1 and n2==0 and n3==2240, (i,det,n2,n3)
        assert 4 not in chars and chars.get(12,0)==2240, (i,chars)
        Rn=np.array(sorted(R.tolist(),key=lambda r:0))
        assert len(R)==1120+2240
        mine=canon(np.vstack([R[4480:],R[:4480]])) if False else canon(R)
        assert len(mine)==3360 and mine==canon(V), (i,'V mismatch')
        # order: 1120 doubled norm-3 first for fingerprint
        N3=np.array([r for r in R if (r%2==0).all()]); assert len(N3)==1120
        fps[i]=fingerprint(N3,G)
        M=diag_mod3(np.array(Matrix(G.tolist()).inv().tolist(),dtype=np.int64)%3)
        U=V@M
        S=tensor_checks(U)
        np.save(f'S_{i}.npy',S.astype(np.int8)); np.save(f'U_{i}.npy',(U%3).astype(np.int8)); np.save(f'M_{i}.npy',M)
        print(i,'ok fp',fps[i],flush=True)
    print('distinct fingerprints',len(set(fps.values())),'of',len(fps))
