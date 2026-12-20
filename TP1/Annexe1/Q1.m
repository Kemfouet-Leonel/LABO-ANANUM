clear all; clc;

%INITIALISATION DES PARAMETRES
c= 1;%constante à donner
a=0; b=1;
alpha=1/c; beta=1/c;
N=98;
U=zeros(N+2,1);%U aura la solution finale approchée
h=(b-a)/(N+1);%pas de discretisation
ih=(linspace(h,N*h,N))';%vecteur de discretisation de ]0,1[
 
%ASSEMBLAGE DE Ah
Ah=diag((2+c*h*h)*ones(N,1));
Ah=Ah+diag(-1*ones(N-1,1),1)+diag(-1*ones(N-1,1),-1);
Ah=(1/(h*h))*Ah;
 
%ASSEMBLAGE DE F
F=f(ih);F(1)=F(1)+alpha/(h*h); F(N)=F(N)+beta/(h*h);
 
%RESOLUTION DE Ah*X=bh PAR INVERSION
X=Ah\F;
 
%REARRANGEMENT DANS LE VECTEUR SOLUTION FINALE U
U(1)=alpha; U(N+2)=beta;U(2:N+1)=X;
