function crank_nicolson(a,b,t1,N,M)
% execution crank_nicolson(0,10,1,9,50)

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
    xi=(u0(X))';
    
    subplot(1,2,2)
    plot(X,xi), axis([0 10 -30 30])
    xlabel('x')
    ylabel('u_h')
    title('Solution approchee (Euler explicte)')
    subplot(1,2,1)
    plot(X,u(X,T(1))), axis([0 10 -30 30])
    xlabel('x')
    ylabel('u')
    title('Solution exacte')
    pause(3)
    
    eta= (v0(X))';%condition initial sur la derivee a t=t0
    
    M0=[Ma (-dt/2)*Ma;c*c*(dt/2)*A Ma];
    
    % PRISE EN COMPTE DES CONDITIONS DE DIRICHLET    
    I=eye(size(M0));
    M0(1,:)=I(1,:);
    M0(N+2,:)=I(N+2,:);
    
    M1=[Ma (dt/2)*Ma;-c*c*(dt/2)*A Ma];
    
%RESOLUTION ET TRACAGE DE LA SOLUTION APPROCHEE AUX DIFFERENTS INSTANTS    
    for n=2:M+1
        
% CALCUL DE LA MATRICE DE CHARGE
        B=zeros(N+2,1);    
        for i = 1:N+1
            B1_E=((dx/2)*f(X(i:i+1),T(n-1)))';
            B2_E=((dx/2)*f(X(i:i+1),T(n)))';
            B(i:i+1) = B(i:i+1) + B1_E+B2_E;
        end
        B0=M1*[xi;eta]+[zeros(N+2,1);(dt/2)*B];
    
    % PRISE EN COMPTE DES CONDITIONS DE DIRICHLET    
        B0(1)=0;
        B0(N+2)=0;
        
        xi1= M0\B0;
        xi=xi1(1:N+2);
        eta=xi1(N+3:end);
        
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