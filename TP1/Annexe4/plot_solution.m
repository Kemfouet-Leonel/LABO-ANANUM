%represente le graphe des solutions approchee et exacte pour
%les valeurs de p allant de 1 a 4.
alph=1;bet=0;
for p=1:4
    [a,b,c,F,x,alph1,bet1]=fds(p,alph,bet);
    [alpha,beta]=LUfactor(a,b,c);
    u=LUsolve(alpha,beta,c,F,alph,bet); %solution approchee
    Y=y(x);                    %solution exacte
    subplot(2,2,p);
    plot(x,Y,x,u);
    legend('solution exacte','solution approchee');
    title(['solutions approchee et exacte pour p=',num2str(p)]);
end