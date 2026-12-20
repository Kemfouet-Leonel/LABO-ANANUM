function bistable_euler(ep,T,M)
% execution bistable_euler(0.01,25,150)

%]0;1[ x ]0;1[ = domaine spatial
%]0;t1] = intervalle temporel
% M = nombre d'instant ou l'on souhaite approcher la solution 
     ep=0.01; T=25; M=150;
    dt=T/M;
    %T=0:dt:t1;
    r=Rectg(0,0,1,1);
    [p,e,t]=initmesh(r,'hmax',0.025);
    np=size(p,2);
    nt=size(t,2);
    f=@(x) x-x.^3;
    u0=@(x,y) cos(2*pi*(x.^2)).*cos(2*pi*(y.^2));
    tolerance=10e-9;
    
% REMPLISSAGE DE LA MATRICE DE RIGIDITE    
    A=zeros(np);
    for K=1:nt
        lg=t(1:3,K);
        x=p(1,lg);
        y=p(2,lg);
        aire=polyarea(x,y);
        b=[y(2)-y(3); y(3)-y(1); y(1)-y(2)]/2/aire;
        c=[x(3)-x(2); x(1)-x(3); x(2)-x(1)]/2/aire;
        AK =aire*(b*b'+c*c');
        A(lg,lg) = A(lg,lg)+AK;
    end
    A=ep*A;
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
    
    pdemesh(p,e,t,xi),axis([0,1,0,1,-1,1]), pause(.1);
    xlabel('x')
    ylabel('y')
    zlabel('u_h')
    title('Schema de Euler implicite')
    
    M0=Ma+dt*A; 
   
% RESOLUTION ET TRACAGE DE LA SOLUTION APPROCHEE AUX DIFFERENTS INSTANTS    
    for n = 2:M+1    
        d=1;
        k=0;
        xi_pre=xi;
        xi_0=xi_pre;
        while(d>tolerance && k<10^5)
            % CALCUL DE LA MATRICE DE CHARGE
            B=zeros(np,1);
            for K=1:nt
                lg=t(1:3,K);
                x=p(1,lg);
                y=p(2,lg);
                aire=polyarea(x,y);
                B_K=(aire/3)*f(xi_0(lg)); % vecteur de charge elementaire
                B(lg)=B(lg)+B_K;
            end 
            %B=Ma*(xi_0-xi_0.^3);
            B0=Ma*xi_pre+dt*B;
            xi_0=xi;
            xi=M0\B0;
            d=norm(xi-xi_0);
            k=k+1;
        end
        pdemesh(p,e,t,xi), axis([0,1,0,1,-1,1]) 
        xlabel('x')
        ylabel('y')
        zlabel('u_h')
        title('Schema de Euler implicite')
        pause(.1)
    end
end