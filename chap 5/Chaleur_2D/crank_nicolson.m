function crank_nicolson(t1,M)
% execution crank_nicolson(1,50)

%]0;10[ x ]0;10[ = domaine spatial
%]0;t1[ = intervalle temporel
% M = nombre d'instant ou l'on souhaite approcher la solution 

    dt=t1/M;
    T=0:dt:t1;
    r=Rectg(0,0,10,10);
    [p,e,t]=initmesh(r,'hmax',1);
    np=size(p,2);
    nt=size(t,2);
    f=@(x,y,t) (x.*y.*(10-x).*(10-y)+2*x.*(10-x)+2*y.*(10-y))*exp(t);
    u0=@(x,y,t) x.*y.*(10-x).*(10-y);
    u=@(x,y,t) x.*y.*(10-x).*(10-y)*exp(t);
    
% REMPLISSAGE DE LA MATRICE DE RIGIDITE    
    A=zeros(np);
    G=[-1 1 0;-1 0 1];
    for K=1:nt
        lg=t(1:3,K);
        x=p(1,lg);
        y=p(2,lg);
        aire=polyarea(x,y);
        C=[x(2)-x(1) x(3)-x(1);y(2)-y(1) y(3)-y(1)];
        C=C^(-1);
        C=C'*C;
        A_K=zeros(3);% remplissage de la matrice de rigidite elementaire
        for i=1:3
            for j=1:3
                A_K(i,j)=aire*(G(:,i))'*C*G(:,j);
            end
        end
        A(lg,lg)=A(lg,lg)+A_K;
    end
    
% REMPLISSAGE DE LA MATRICE DE MASSE
    Ma=zeros(np);
    for K=1:nt
        lg=t(1:3,K);
        x=p(1,lg);
        y=p(2,lg);
        aire=polyarea(x,y);
        Ma_K=(aire/12)*[2 1 1;1 2 1;1 1 2];%matrice de masse elementaire
        Ma(lg,lg)=Ma(lg,lg)+Ma_K;
    end
    
% PRISE EN COMPTE DE LA CONDITION INITIALE
    xi=(u0(p(1,:),p(2,:)))';
   
    subplot(1,2,2) % considere la fenetre comme un tableau 2x1 et met
                   % la figure ci dessous a la 2e cellule.       
    pdemesh(p,e,t,xi), axis([0 10 0 10 0 1700]) 
    xlabel('x')
    ylabel('y')
    zlabel('u_h')
    title('Solution approchee (Crank-Nicolson)')
    subplot(1,2,1) % considere la fenetre comme un tableau 2x1 et met
                   % la figure ci dessous a la premiere cellule.
    pdemesh(p,e,t,u(p(1,:),p(2,:),T(1))), axis([0 10 0 10 0 1700])
    xlabel('x')
    ylabel('y')
    zlabel('u')
    title('Solution exacte')
    pause(2)
     
    M0=Ma+(dt/2)*A;
% PRISE EN COMPTE DES CONDITIONS DE DIRICHLET    
    I=eye(np);
    bord=unique([e(1,:) e(2,:)]);
    M0(bord,:)=I(bord,:);
    
% RESOLUTION ET TRACAGE DE LA SOLUTION APPROCHEE AUX DIFFERENTS INSTANTS    
    for n = 2:M+1
        
    % CALCUL DE LA MATRICE DE CHARGE
       B=zeros(np,1);
        for K=1:nt
            lg=t(1:3,K);
            x=p(1,lg);
            y=p(2,lg);
            aire=polyarea(x,y);
            B_K=(aire/3)*(f(x,y,T(n-1))+f(x,y,T(n)));% vecteur de charge elementaire
            B(lg)=B(lg)+B_K';
        end
        B0=(Ma-(dt/2)*A)*xi+(dt/2)*B;
        
    %PRISE EN COMPTE DES CONDITIONS DE DIRICHLET    
        B0(bord)=zeros(length(bord),1);
        
        xi=M0\B0;
        
        subplot(1,2,2) % considere la fenetre comme un tableau 2x1 et met
                   % la figure ci dessous a la 2e cellule.       
        pdemesh(p,e,t,xi), axis([0 10 0 10 0 1700]) 
        xlabel('x')
        ylabel('y')
        zlabel('u_h')
        title('Solution approchee (Crank-Nicolson)')
        subplot(1,2,1) % considere la fenetre comme un tableau 2x1 et met
                       % la figure ci dessous a la premiere cellule.
        pdemesh(p,e,t,u(p(1,:),p(2,:),T(n))), axis([0 10 0 10 0 1700])
        xlabel('x')
        ylabel('y')
        zlabel('u')
        title('Solution exacte')
        pause(0.01)
    end
end