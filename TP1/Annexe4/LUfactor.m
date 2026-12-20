%fonction de la factorisation LU de la matrice tridiagonale A
%prend en entree les 3 diagonales a,b et c de A
%retourne les vecteurs alpha et beta, diagonales principale
%  de U et inferieure de L tels que A=LU

function [alpha,beta]=LUfactor(a,b,c)
n=length(a);
alpha=zeros(n,1);
beta=zeros(n,1);
alpha(1)=a(1);
for k=2:n
    beta(k)=b(k)/alpha(k-1);
    alpha(k)=a(k)-beta(k)*c(k-1);
end
return