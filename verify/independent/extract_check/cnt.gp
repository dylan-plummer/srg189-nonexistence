cnt(line,d,t,x)={my(G=nei(d,x,t)[1]);
 if(matdet(G)!=1,error("det ",line));
 print(line," ",#charlines(G));};
