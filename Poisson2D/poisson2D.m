function poisson2D(h)
   %%%%% - laplacien u = f dans Omega;
   %%%%% u=0 sur le bord d'omega
%   clc
    h=0.05;
    r=Rectg(0,0,1,1);
    [p,e,t]=initmesh(r,'hmax',h);
    nt=size(t,2)
    np=size(p,2)
    ne=size(e,2)
%     i=t(1,:); j=t(2,:); k=t(3,:); % les sommets du triangle
%     xc = (p(1,i)+p(1,j)+p(1,k))/3; % centre de gravité du triangle
%     yc = (p(2,i)+p(2,j)+p(2,k))/3;
    x0=p(1,:); % abscisse des noeuds d'un element
    y0=p(2,:);  % l'ordonnée des noeuds d'un element
    f=@(x,y) 2*y*(1-y)+2*x*(1-x);
    u=@(x,y,t) x.*y.*(1-x).*(1-y);

  % REMPLISSAGE DE LA MATRICE DE RIGIDITE
      A=sparse(np,np);
   for K=1:nt
       loc2glb = t(1:3,K);
       x=p(1,loc2glb);
       y=p(2,loc2glb);
       [area,b,c]=HatGradients(x,y);
       AK = (b*b'+c*c')*area;
       A(loc2glb,loc2glb)=A(loc2glb,loc2glb)+AK;
   end
    A0 = A;

     % CALCUL DE LA MATRICE DE CHARGE
       B=sparse(np,1);
        for K=1:nt  % on parcourt les élèments
            loc2glb=t(1:3,K); % passage d'un element local à un element global
            x=p(1,loc2glb);
            y=p(2,loc2glb);
            aire=polyarea(x,y);
            B_K=(aire/3)*f(mean(x),mean(y))*ones(3,1); % vecteur de charge elementaire
            B(loc2glb)=B(loc2glb)+B_K;
        end
        bord=unique([e(1,:) e(2,:)]);
        I=eye(np);
        A(bord,:)=I(bord,:);
        B(bord)=zeros(length(bord),1);
     xi = A\B;

   subplot(1,2,1) % considere la fenetre comme un tableau 2x1 et met
                   % la figure ci dessous a la 2e cellule.
        pdesurf(p,t,xi)
        xlabel('x')
        ylabel('y')
        zlabel('u_h')
        title('Solution approchee')
   subplot(1,2,2) % considere la fenetre comme un tableau 2x1 et met
                    %   la figure ci dessous a la premiere cellule.
        pdemesh(p,e,t,u(x0,y0))
        xlabel('x')
        ylabel('y')
        zlabel('u')
        title('Solution exacte')
        pause(0.01)

    % erreur d'approximation
     e=u(x0,y0)'-xi;
    d1 = sqrt(e'*A0*e)

     M=sparse(np,np);
for K=1:nt
    loc2glb=t(1:3,K);
    x=p(1,loc2glb);
    y=p(2,loc2glb);
    area=polyarea(x,y);
    MK=[2 1 1;1 2 1; 1 1 2]/12*area;
    M(loc2glb,loc2glb)=M(loc2glb,loc2glb)+MK;
end
     d2 = sqrt(e'*M*e)
end
