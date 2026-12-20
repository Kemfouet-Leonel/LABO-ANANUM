clc;
format long

%CALCUL DE L'ERREUR INFINIE POUR p=1:17
erreur=zeros(17,2); %tableau contenant h et eh (erreur en h)
for p=1:17
    [a,b,c,F,x,h,alph1,bet1]=fds(p,alph,bet);
    [alpha,beta]=LUfactor(a,b,c);
    u=LUsolve(alpha,beta,c,F,alph,bet);
    Y=y(x);
    erreur(p,1)=h;
    erreur(p,2)=norm(u-Y,inf);
end
erreur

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