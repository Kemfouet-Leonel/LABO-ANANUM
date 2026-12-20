function Runge_Kutta_4(a,b,t1,N,M)
% execution Runge_Kutta_4(0,10,1,9,50)

%]a;b[ = domaine spatial
%]0;t1[ = intervalle temporel
% N = nombre de points interne du maillage 
% M = nombre d'instant ou l'on souhaite approcher la solution 
    
    dx=(b-a)/(N+1);  % pas spatial
    dt=t1/M;         % pas temporel
    X=a:dx:b;        % maillage spatial
    T=0:dt:t1;       % subdivision temporel
    f=@(x,t) -(x.*x-10*x-2)*exp(t); % second membre
    u0=@(x) -x.*(x-10);             % solution initiale
    u=@(x,t) -x.*(x-10)*exp(t);     % solution exacte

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
    xi=(u0(X))';
    
    subplot(1,2,2)
    plot(X,xi), axis([0 10 0 70])
    xlabel('x')
    ylabel('u_h')
    title('Solution approchee (Runge Kutta 4)')
    subplot(1,2,1)
    plot(X,u(X,T(1))), axis([0 10 0 70])
    xlabel('x')
    ylabel('u')
    title('Solution exacte')
    pause(3)
 
%RESOLUTION ET TRACAGE DE LA SOLUTION APPROCHEE AUX DIFFERENTS INSTANTS    
    for n=2:M+1
        
    %CALCUL DE LA MATRICE DE CHARGE
        B1=zeros(N+2,1);
        B23=zeros(N+2,1);
        B4=zeros(N+2,1);
        for i = 1:N+1
            B1_E=(dx/2)*[f(X(i),T(n-1));f(X(i+1),T(n-1))];
            B1(i:i+1) = B1(i:i+1) + B1_E;
            B23_E=(dx/2)*[f(X(i),T(n-1)+dt/2);f(X(i+1),T(n)+dt/2)];
            B23(i:i+1) = B23(i:i+1) + B23_E;
            B4_E=(dx/2)*[f(X(i),T(n));f(X(i+1),T(n))];
            B4(i:i+1) = B4(i:i+1) + B4_E;
        end
        rho=@(Bt,x) Bt-A*x;
        N1=rho(B1,xi);
        N2=rho(B23,xi+0.5*N1);
        N3=rho(B23,xi+0.5*N2);
        N4=rho(B4,xi+0.5*N3);
        B0=Ma*xi+(dt/6)*(N1+2*N2+2*N3+N4);
        
    %PRISE EN COMPTE DES CONDITIONS DE DIRICHLET    
        M0=Ma;
        I=eye(size(M0));
        M0(1,:)=I(1,:);
        M0(end,:)=I(end,:);
        B0(1)=0;
        B0(end)=0;
                
        xi=M0\B0;
        
        subplot(1,2,2) % considere la fenetre comme un tableau 2x1 et met
                       % la figure ci dessous a la 2e cellule.       
        plot(X,xi), axis([0 10 0 70])
        xlabel('x')
        ylabel('u_h')
        title('Solution approchee (Runge Kutta 4)')
        subplot(1,2,1) % considere la fenetre comme un tableau 2x1 et met
                       % la figure ci dessous a la premiere cellule.
        plot(X,u(X,T(n))), axis([0 10 0 70])
        xlabel('x')
        ylabel('u')
        title('Solution exacte')
        pause(0.1)
    end
end