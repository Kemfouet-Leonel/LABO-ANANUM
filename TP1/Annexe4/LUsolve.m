%resoud le systeme LUx=F
%prend en entree les vecteurs alpha, beta, c et F
%renvoie le vecteur u des ui solutions approchees
%  du probleme calculees aux points de discretisation internes xi,
%  et des valeurs aux limites u0 et u(n+1) dont on
%  connaissaient deja les valeurs

function u=LUsolve(alpha,beta,c,F,alph1,bet1)
n=length(alpha);
v=zeros(n,1);
u=zeros(n+2,1);
z=zeros(n,1);

%resolution de Lz=F 
z(1)=F(1);
for k=2:n
    z(k)=F(k)-beta(k)*z(k-1);
end

%resolution de Uv=z
v(n)=z(n)/(alpha(n));
for k=n-1:-1:1
    v(k)=(z(k)-c(k)*v(k+1))/(alpha(k));
end

%constitution du vecteur u de taille n+2, 
%  donc avec les valeurs aux limites
u(1)=alph1;
u(n+2)=bet1;
for k=2:n+1
    u(k)=v(k-1);
end

return