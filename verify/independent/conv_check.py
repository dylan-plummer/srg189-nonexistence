"""Validate the (d,x,t) -> lattice convention against Gram matrices supplied in file b."""
import gzip,re,random,subprocess,sys,os
random.seed(int(sys.argv[2]) if len(sys.argv)>2 else 1)
want=int(sys.argv[1]) if len(sys.argv)>1 else 12
# reservoir-ish: pick lines with empty root system, prefer variety in d parity and t
picked=[];seen=0
with gzip.open(os.environ['CATALOGUE']+'/b.gz','rt') as f:
    for line in f:
        if '""' not in line: continue
        seen+=1
        if random.random()<want*3/616630: picked.append(line)
        if seen>=616630: break
random.shuffle(picked)
out=[]
for line in picked[:want]:
    gram=[int(v) for v in re.match(r'\[\[([-0-9,]+)\]',line).group(1).split(',')]
    v=line[line.rstrip().rstrip(']').rfind('[',0,line.rstrip().rstrip(']').rfind('[')):]
    m=re.search(r'\[(\d+),\[([0-9;]+)\],(\d+)\]\]\s*$',line)
    d=int(m.group(1));x=[int(a) for a in m.group(2).split(';')];t=int(m.group(3))
    out.append((gram,d,x,t))
gp=[]
gp.append('''
nei(d,x,t)={my(a=x*x~,g,h,G,B);
 g=if(d%2,(a\\d)*(d+1)/2,a\\(2*d)+t*d/2)%d;
 h=x/d; h[1]-=g;
 G=matrix(30,31); G[1,1]=d; for(i=2,30,G[i,i]=1;G[1,i]=-x[i]); for(i=1,30,G[i,31]=h[i]);
 B=mathnf(G*d)/d; B~*B};
cands(v)={my(L=List());
 \\\\ ordering 1: diagonal then upper triangle row-major
 my(M=matrix(30,30),k=31);for(i=1,30,M[i,i]=v[i]);for(i=1,30,for(j=i+1,30,M[i,j]=M[j,i]=v[k];k++));listput(L,M);
 M=matrix(30,30);k=31;for(i=1,30,M[i,i]=v[i]);for(j=1,30,for(i=1,j-1,M[i,j]=M[j,i]=v[k];k++));listput(L,M);
 M=matrix(30,30);k=31;for(i=1,30,M[i,i]=v[i]);for(s=1,29,for(i=1,30-s,M[i,i+s]=M[i+s,i]=v[k];k++));listput(L,M);
 L};
''')
for gram,d,x,t in out:
    gp.append(f'''{{my(v={gram},x={x},C=cands(v),G=nei({d},x,{t}),ok=0,good=0);
 for(i=1,#C, if(matdet(C[i])==1 && qfminim(C[i],2,,2)[1]==0, good++; if(qfisom(C[i],G),ok=i)));
 print("d=",{d}," t=",{t}," det(nei)=",matdet(G)," minnei=",qfminim(G,2,,2)[1]," candidate_unimod_min3=",good," isometric_ordering=",ok)}}''')
p=subprocess.run(['gp','-q','-s','2G'],input='\n'.join(gp),capture_output=True,text=True,env=dict(os.environ))
print(p.stdout[-4000:],p.stderr[-2000:])
