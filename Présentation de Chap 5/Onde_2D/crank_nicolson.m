function crank_nicolson(t1,M)
% execution crank_nicolson(1,100)
 t1=1; M=100;
%]0;10[ x ]0;10[ = domaine spatial
%]0;t1[ = intervalle temporel
% M = nombre d'instant ou l'on souhaite approcher la solution 

    dt=t1/M;
    T=0:dt:t1;
    r=Rectg(0,0,10,10);
    [p,e,t]=initmesh(r,'hmax',1);
    np=size(p,2);
    nt=size(t,2);
    
    c=1;
    f=@(x,y,t) 2*(y.*(10-y)+x.*(10-x)-2*(pi^2)*x.*y.*(10-x).*(10-y)).*sin(2*pi*t);
    u0=@(x,y) 0*(x.*y);
    v0=@(x,y) 2*pi*x.*y.*(10-x).*(10-y);
    u=@(x,y,t) x.*y.*(10-x).*(10-y).*sin(2*pi*t);
      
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
        A_K=zeros(3);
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
        Ma_K=(aire/12)*[2 1 1;1 2 1;1 1 2];
        Ma(lg,lg)=Ma(lg,lg)+Ma_K;
    end

% PRISE EN COMPTE DES CONDITIONS INITIALES
    xi=(u0(p(1,:),p(2,:)))'; %solution a l'instant initiale t=t0
   
    subplot(1,2,2) % considere la fenetre comme un tableau 2x1 et met
                   % la figure ci dessous a la 2e cellule.       
    pdemesh(p,e,t,xi), axis([0 10 0 10 -750 750])
    xlabel('x')
    ylabel('y')
    zlabel('u_h')
    title('Solution approchee (Crank Nicolson)')
    subplot(1,2,1) % considere la fenetre comme un tableau 2x1 et met
                   % la figure ci dessous a la premiere cellule.
    pdemesh(p,e,t,u(p(1,:),p(2,:),T(1))), axis([0 10 0 10 -750 750])
    xlabel('x')
    ylabel('y')
    zlabel('u')
    title('Solution exacte')
    pause(2)
    
    eta= (v0(p(1,:),p(2,:)))';%condition initial sur la derivee a t=t0
 
    M0=[ Ma (-dt/2)*Ma;c*c*(dt/2)*A Ma];
    M1=[ Ma (dt/2)*Ma;-c*c*(dt/2)*A Ma];

% RESOLUTION ET TRACAGE DE LA SOLUTION APPROCHEE AUX DIFFERENTS INSTANTS       
    for n=2:M+1     
        
    % REMPLISSAGE DU SECOND MEMBRE    
        B=zeros(np,1);
        for K=1:nt
            lg=t(1:3,K);
            x=p(1,lg);
            y=p(2,lg);
            aire=polyarea(x,y);
            B_K1=(aire/3)*f(x,y,T(n));
            B_K2=(aire/3)*f(x,y,T(n-1));
            B(lg)=B(lg)+(B_K1+B_K2)';
        end
        B0=M1*[xi;eta]+[zeros(np,1);(dt/2)*B];
        
    % PRISE EN COMPTE DES CONDITIONS DE DIRICHLET    
        M2=M0;
        I=eye(2*np);
        bord=unique([e(1,:) e(2,:)]);
        M2(bord,:)=I(bord,:);
        B0(bord)=zeros(length(bord),1);
        
        xi1= M2\B0;
        xi=xi1(1:np);
        eta=xi1(np+1:end);
        
        subplot(1,2,2) % considere la fenetre comme un tableau 2x1 et met
                   % la figure ci dessous a la 2e cellule.       
        pdemesh(p,e,t,xi), axis([0 10 0 10 -750 750])
        xlabel('x')
        ylabel('y')
        zlabel('u_h')
        title('Solution approchee (Crank Nicolson)')
        subplot(1,2,1) % considere la fenetre comme un tableau 2x1 et met
                       % la figure ci dessous a la premiere cellule.
        pdemesh(p,e,t,u(p(1,:),p(2,:),T(n))), axis([0 10 0 10 -750 750])
        xlabel('x')
        ylabel('y')
        zlabel('u')
        title('Solution exacte')
        pause(0.01)
    end
end
