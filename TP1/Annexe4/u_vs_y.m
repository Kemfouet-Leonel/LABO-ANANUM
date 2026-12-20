%fonction u_vs_y
%calcul et affiche les valeurs approchees et exactes.
%prend en entree une valeur de p , alph et bet.
%renvoie un tableau dont la deuxième colonne represente les valeurs
%ui de la solution approchee u et la troisième colonne les valeurs yi 
%de la solution exacte y, la premiere colonne contenant les xi=ih.

function A=u_vs_y(p,alph,bet)
clc;
[a,b,c,F,x,alph1,bet1]=fds(p,alph,bet);
A=zeros(length(a)+2,3);
[alpha,beta]=LUfactor(a,b,c);
u=LUsolve(alpha,beta,c,F,alph,bet);   %solution approchee
Y=y(x);                      %solution exacte
A(:,1)=x;
A(:,2)=u;
A(:,3)=Y;
return