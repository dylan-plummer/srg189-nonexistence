run(line,d,t,x)={my(GB=nei(d,x,t),G=GB[1],C,e,f,V,o1,o2);
 if(matdet(G)!=1,error("det"));
 V=qfminim(G,3,,0); if(V[2]!=3||qfminim(G,2,,0)[1]!=0, error("min"));
 C=charlines(G);
 if(#C!=2, print(line," lines ",#C); return);
 e=(C[,1]+C[,2])/2; f=(C[,1]-C[,2])/2;
 o1=slicetest2(G,V[3],e,f,1000003); o2=slicetest2(G,V[3],f,e,1000003);
 print(line," L2 ",o1[1]," ",o2[1]," ",o1[2]," ",o2[2]);};
