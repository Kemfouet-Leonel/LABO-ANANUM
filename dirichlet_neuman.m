clc
g =[2 0 1 0 0 1 0;
2 1 1 0 1 1 0;
2 1 0 1 1 1 0;
2 0 0 1 0 1 0
]'; 
[p,e,t]= initmesh(g,'hmax', 0.5)
pdemesh(p,e,t);
D_1= find(e(5,:)==1)
%B= find(e(5,:)==2)
%C= find(e(5,:)==3)
D_2= find(e(5,:)==2)
tD_1= e(:,D_1)
tD_2=e(:,D_2)
gamma_1= [tD_1, tD_2] 
unique(gamma_1(:))
unique(D_1(:))