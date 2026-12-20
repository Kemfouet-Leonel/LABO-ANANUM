clear all; clc;
format long;

%INITIALISATION DES PARAMETRES
c= 6;%constante à donner
a=0; b=1;
alpha=0;
erreur=zeros(10,2);

for N=50:50:500
V=zeros(N+3,1);
U=zeros(N+2,1);%U aura la solution finale approchée
h=(b-a)/(N+1);%pas de discretisation

erreur(N/50,1)=h;
ih=(linspace(h,(N+2)*h,N+2))';%vecteur de discretisation de ]0,1+h]

%ASSEMBLAGE DE Ah
Ah=diag([(2+c*h*h)*ones(N+1,1);h*h]);
Ah=Ah+diag(-1*ones(N+1,1),1)+diag([-1*ones(N,1);0],-1);
Ah(N+2,N)=-h*h;
Ah=(1/(h*h))*Ah;
 
%ASSEMBLAGE DE F
F=f(ih);F(1)=F(1)+alpha/(h*h);F(N+2)=h;
 
%RESOLUTION DE Ah*X=bh PAR INVERSION
X=Ah\F;
 
%REARRANGEMENT DANS LE VECTEUR SOLUTION FINALE U
V(1)=alpha; V(2:N+3)=X;
U=V(1:N+2);

%CALCUL DE L'ERREUR POUR DIFFERENTES VALEURS DE h
erreur(N/50,2)=norm((U(1:N+2)-y([a;ih(1:N+1)])),inf);
end
erreur %1ere colonne h , 2eme colonne eh

%REPRESENTATION GRAPHIQUE DE LA SOLUTION POUR LE DERNIER N
figure;
plot([a;ih(1:N+1)],U,[a;ih(1:N+1)],y([a;ih(1:N+1)]));
xlabel('x'); ylabel('U(x)');
title('SOLUTION'); legend('SOLUTION APPROCHEE','SOLUTION EXACTE');

%REPRESENTATION DE LOG(eh) EN FONCTION DE log h
figure;
loglog(erreur(:,1),erreur(:,2));
xlabel('h'); ylabel('eh');
title('log(eh) en fonction de log h')

%CALCUL DE L'ORDRE DU SCHEMA
  %Cet ordre est le coefficient directeur de la droite de
  %regression de eh en fonction de h. Nous utiliserons donc
  %la fonction POLYFIT de Matlab pour recupérer ce coefficient
  %directeur
coef=polyfit(log(erreur(:,1)),log(erreur(:,2)),1);
['ordre de convergence = ' num2str(coef(1))]