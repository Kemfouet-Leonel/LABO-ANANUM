%fonction des differenceces finies d'ordre 2
%fds prend en entree l'entier p, discretise le probleme et retourne 4 vecteurs:
%a diagonale principale de la matrice tridiagonale A du probleme,
%b diagonale inferieure de la matrice tridiagonale A du probleme,
%c diagonale superieure de la matrice tridiagonale A du probleme,
%F vecteur colonne du second membre du probleme traduit sous
%  forme matricielle
%x le vecteur du maillage de l'intervalle des x
%h le pas de discretisation

function [a,b,c,F,x,h,alph1,bet1]=fds(p,alph,bet)
h=1/(2^p);%pas de discretisation
n=2^p-1; %nombre de points internes
x=linspace(0,1,n+2); %discretisation des x
alph1=alph; bet1=bet;

%initialisation des vecteurs 
a=zeros(n,1);
C=zeros(n,1);
F=zeros(n,1);
b=zeros(n,1);
c=zeros(n,1);

%calcul des Ci pour les xi internes
for i=1:n
    C(i)=d(x(i+1));
end

%calcul du vecteur colonne F, second membre du
%   probleme matricielle
F(1)=f(x(2))+alph/h^2;
F(n)=f(x(n+1))+bet/(h^2); 
for i=2:n-1
    F(i)=f(x(i+1));
end

%calcul des vecteurs b et c
for i=2:n 
    b(i)=-1/h^2;
    c(i-1)=-1/h^2;
end

%calcul du vecteur a
for i=1:n
    a(i)=(2+C(i)*h^2)/h^2;
end

return