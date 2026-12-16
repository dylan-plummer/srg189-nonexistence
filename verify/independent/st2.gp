slicetest2(G,V,e,f,p)={my(a=e~*G*V,b=f~*G*V,S,n,H,Bm,A,r1,r2,bb);
 S=Mat(List()); my(idx=List()); for(k=1,#V,if(b[k]==0&&abs(a[k])==1,listput(idx,k)));
 n=#idx; S=matrix(30,n,i,j,a[idx[j]]*V[i,idx[j]]);
 H=3*S~*G*S-matrix(n,n,i,j,1);
 Bm=matrix(n,n,i,j,H[i,j]==-4);
 A=matconcat([H; matrix(n,n,i,j,H[i,j]^2); 3*matid(n)+Bm; vector(n,i,1)]);
 bb=concat([vector(n,i,0), vector(n,i,432), vector(n,i,3), [189]])~;
 A=Mod(A,p); r1=matrank(A); r2=matrank(matconcat([A,Mod(bb,p)]));
 [n, if(r2>r1,"INC","CONS")]};
