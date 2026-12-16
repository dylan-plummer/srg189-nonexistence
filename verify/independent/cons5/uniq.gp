chk(fn)={my(L=readvec(fn),n=L[1],H=L[2],Bm,A,bb,K,z);
 Bm=matrix(n,n,i,j,H[i,j]==-4);
 A=matconcat([H; matrix(n,n,i,j,H[i,j]^2); 3*matid(n)+Bm; vector(n,i,1)]);
 bb=concat([vector(n,i,0), vector(n,i,432), vector(n,i,3), [189]])~;
 K=matker(A); z=matinverseimage(A,bb);
 print(fn," kerdim=",#K," sol01=",#select(x->x==0||x==1,Vec(z)),"/",n," denoms=",vecmax(apply(denominator,Vec(z))), " minz=",vecmin(Vec(z))," maxz=",vecmax(Vec(z)))};
foreach(["b610978_1","b610978_2","b611391_1","b611391_2","b613992_1","b613992_2","b614918_1","b614918_2","b613993_1"],t,chk(Str(t,".sys")));
