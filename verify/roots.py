"""Check the small theta-series inputs from Cartan matrices.

An element of a dual root lattice has integral pairings r with the
basis. If the norm is <= 4, r_i^2 <= 4 G_ii, by Cauchy-Schwarz.
"""
from collections import Counter,defaultdict
from itertools import product
from math import isqrt
from sympy import Matrix
import numpy as np

def check(name,n,edges,k,zero,classes):
    G=np.eye(n,dtype=int)*2
    for i,j in edges:G[i,j]=G[j,i]=-1
    G*=k
    T=Matrix(G.tolist())
    d=int(T.det())
    D=np.array((d*T.inv()).tolist(),dtype=int)
    assert np.array_equal(G@D,d*np.eye(n,dtype=int))
    B=isqrt(4*G[0,0])
    R=np.array(list(product(range(-B,B+1),repeat=n)))
    U=R@D
    norm=(U*R).sum(1)
    terms=defaultdict(Counter)
    for i in np.flatnonzero(norm<=4*d):
        assert 3*norm[i]%d==0
        terms[tuple(U[i]%d)][3*norm[i]//d]+=1
    assert len(terms)==d
    Z=terms.pop((0,)*n)
    assert set(Z)<=set([0,6,12]) and [Z[0],Z[6],Z[12]]==zero
    c=Counter((int(min(a)),int(a[min(a)])) for a in terms.values())
    assert c==classes
    print(name,zero,dict(c))
check("A2",2,[(0,1)],1,[1,6,0],{(2,3):2})
check("A2(2)",2,[(0,1)],2,[1,0,6],{(4,3):2,(3,2):3,(1,1):6})
check("D4",4,[(0,i) for i in (1,2,3)],1,[1,24,24],{(3,8):3})
check("E6",6,[(0,1),(1,2),(2,3),(3,4),(2,5)],1,[1,72,270],{(4,27):2})
