"""Redundant checks on the residual ternary cases using the untransformed Gram matrices.

Run after the standard replay from its temporary directory. For extra
coverage the six prefix searches are repeated with the coordinate order
reversed. This script has no role in the proof.
"""
from small import *
import subprocess, tempfile, os
from split import split

def original(i):
    g,v=data(i)
    h=np.array(Matrix(g.tolist()).inv().tolist(),dtype=int)
    f,m=orthogonalize(h,np.eye(28,dtype=int))
    assert (m.T@h@m%3==np.eye(28)).all()
    assert np.array_equal(v@m,setup(i)[1])
    return g,h,v,m

def test(i):
    g,h,v,m=original(i)
    J=equations(i)
    # Reverse unknowns, including the linear functionals on rows.
    p,q=np.triu_indices(28)
    index=np.empty((28,28),int)
    index[p,q]=np.arange(len(p))
    Z=J[:,index[27-q,27-p]]
    exe=Path('split').resolve()
    with tempfile.TemporaryDirectory() as tmp:
        prev=os.getcwd()
        try:
            os.chdir(tmp)
            w=(v@m)[:,::-1]
            np.savetxt('points%d'%i,w,fmt='%d')
            np.savetxt('s%d.q'%i,Z,fmt='%d',delimiter='')
            split(i,16 if i==37 else 14,'q')
            with open("list","w") as f:
                subprocess.run([str(exe),str(i)],stdout=f,check=True)
            seen=set()
            for l in open('list'):
                if l.startswith('end'):
                    print(l.strip(),len(seen),'distinct projective size hits',flush=True)
                    return
                x=np.array(list(map(int,l.strip().split()[1])))[::-1]
                assert not (J@(x[p]*x[q])%3).any()
                b=m@x%3
                b=b*b[np.flatnonzero(b)[0]]%3
                if tuple(b) in seen:continue
                seen.add(tuple(b))
                c=h@b%3
                assert np.any(c) and c@g@c%3==0
                y=v[v@(g@c)%3==0]
                assert len(y)==1092 and not np.array_equal(y.T@y,468*h)
            raise ValueError("unfinished")
        finally:os.chdir(prev)
for i in (4,23,31,33,37,38):test(i)
