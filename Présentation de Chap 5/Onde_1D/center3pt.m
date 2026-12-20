function center3pt(a,b,t1,N,M)
% execution center3pt(0,10,1,9,50)

%]a;b[ = domaine spatial
%]0;t1[ = intervalle temporel
% N = nombre de points interne du maillage 
% M = nombre d'instant ou l'on souhaite approcher la solution 

    dx=(b-a)/(N+1);  % pas spatial
    dt=t1/M;          % pas temporel
    X=a:dx:b;        % maillage spatial
    T=0:dt:t1;        % subdivision temporel
    
    c=1;
    f=@(x,t) -2*(2*(pi^2)*x.*(x-10)+1).*sin(2*pi*t);
    u0=@(x) 0*x;
    v0=@(x) 2*pi*x.*(x-10);
    u=@(x,t) x.*(x-10)*sin(2*pi*t);

% CALCUL DE LA MATRICE DE MASSE
    Ma=zeros(N+2);
    Ma_E=(dx/6)*[2 1;1 2];      % matrice de masse elementaire
    for i = 1:N+1  
        Ma(i:i+1,i:i+1) = Ma(i:i+1,i:i+1) + Ma_E;
    end
    
% CALCUL DE LA MATRICE DE RIGIDITE
    A=zeros(N+2);
    A_E=(1/dx)*[1 -1;-1 1];    % matrice de rigidite elementaire
    for i = 1:N+1 
        A(i:i+1,i:i+1) = A(i:i+1,i:i+1) + A_E;
    end
    
% PRISE EN COMPTE DE LA CONDITION INITIALE
    xi_0=(u0(X))';
    
    subplot(1,2,2)
    plot(X,xi_0), axis([0 10 -30 30])
    xlabel('x')
    ylabel('u_h')
    title('Solution approchee (Euler explicte)')
    subplot(1,2,1)
    plot(X,u(X,T(1))), axis([0 10 -30 30])
    xlabel('x')
    ylabel('u')
    title('Solution exacte')
    pause(3)
    
    xi=xi_0+dt*(v0(X))';%solution a l'instant initiale t=t1=t0+dt
    
    subplot(1,2,2)
    plot(X,xi), axis([0 10 -30 30])
    xlabel('x')
    ylabel('u_h')
    title('Solution approchee (Euler explicte)')
    subplot(1,2,1)
    plot(X,u(X,T(2))), axis([0 10 -30 30])
    xlabel('x')
    ylabel('u')
    title('Solution exacte')
    pause(3)
    
%RESOLUTION ET TRACAGE DE LA SOLUTION APPROCHEE AUX DIFFERENTS INSTANTS    
    for n=3:M+1
        
    % CALCUL DE LA MATRICE DE CHARGE
        B=zeros(N+2,1);    
        for i = 1:N+1
            B_E=((dx/2)*f(X(i:i+1),T(n-1)))';
            B(i:i+1) = B(i:i+1) + B_E;
        end
        B0=(2*Ma-(c*c*dt*dt)*A)*xi-Ma*xi_0+dt*dt*B;
    
    % PRISE EN COMPTE DES CONDITIONS DE DIRICHLET    
        M0=Ma;
        I=eye(N+2);
        M0(1,:)=I(1,:);
        M0(end,:)=I(end,:);
        B0(1)=0;
        B0(end)=0;
        
        xi_0=xi; % nous voudrions calculer le nouveau xi (xi(t2)) en fonction 
% de l'ancien xi (xi(t1)) et de xi_0(xi(t0))(ce que fait la ligne 115).
%Pour calculer le prochain xi (xi(t3)), on donne alors a xi_0 l'ancienne 
% valeur de xi (xi(t1)) puis avec ce qui suit xi recevra xi(t2). 

        xi=M0\B0;
        
        subplot(1,2,2) % considere la fenetre comme un tableau 2x1 et met
                       % la figure ci dessous a la 2e cellule.       
        plot(X,xi), axis([0 10 -30 30])
        xlabel('x')
        ylabel('u_h')
        title('Solution approchee (Euler explicte)')
        subplot(1,2,1) % considere la fenetre comme un tableau 2x1 et met
                       % la figure ci dessous a la premiere cellule.
        plot(X,u(X,T(n))), axis([0 10 -30 30])
        xlabel('x')
        ylabel('u')
        title('Solution exacte')
        pause(0.1)
    end
end