"""Use only equations supported on the 406 quadratic coordinates."""
from small import *
from endcheck import verify
from split import split
import subprocess
import sys

def check(i):
    B=equations(i)
    assert B.shape[1]==406 and len(B)==len(reduce3(B)[1])
    if len(B)==406:
        return
    if i==36:
        check36()
        return
    n=15 if i==37 else 13
    split(i,n,'q')
    with open("out%d"%i,"w") as log:
        subprocess.run(["./split",str(i)],stdout=log,check=True)
    verify(i)
if __name__=='__main__':
    for i in map(int,sys.argv[1:]):check(i)
