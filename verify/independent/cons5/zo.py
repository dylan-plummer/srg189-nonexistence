# independent 0/1 feasibility of slice system (4.1) from dumped H, via CP-SAT
import sys, re
from ortools.sat.python import cp_model
def load(fn):
    txt=open(fn).read().split('\n',1)
    n=int(txt[0]); rows=re.findall(r'\[([^\[\]]*)\]', txt[1].replace(';','];['))
    body=txt[1].strip()[1:-1]
    H=[[int(v) for v in r.split(',')] for r in body.split(';')]
    assert len(H)==n and all(len(r)==n for r in H); return n,H
for fn in sys.argv[1:]:  # presolve on: drop the parameter line below
    n,H=load(fn); m=cp_model.CpModel(); z=[m.NewBoolVar('') for _ in range(n)]
    for i in range(n):
        m.Add(sum(H[i][j]*z[j] for j in range(n) if H[i][j])==0)
        m.Add(sum(H[i][j]**2*z[j] for j in range(n) if H[i][j])==432)
        m.Add(3*z[i]+sum(z[j] for j in range(n) if H[i][j]==-4)==3)
    m.Add(sum(z)==189)
    s=cp_model.CpSolver(); s.parameters.num_workers=1; s.parameters.cp_model_presolve=False; s.parameters.symmetry_level=0; s.parameters.max_time_in_seconds=3600
    r=s.Solve(m); print(fn,n,s.StatusName(r),round(s.WallTime(),1),flush=True)
