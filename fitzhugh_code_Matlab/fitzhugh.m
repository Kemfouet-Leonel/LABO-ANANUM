function fitzhugh()
   clc
 % Paramètres du système
    lambda = 1.;
    delta = 5e-3;
    beta = 0.15;
    gamma = 0.025;
    d1 = 1.;
    d2 = 0;
    dt = 1e-3;
    T = 20; 
    m = T/dt; % nombre de points temporelle
   
  % Maillage
     h = 0.5;
     r=Rectg(-1,-1,1,1);
     [p,e,t]=initmesh(r,'hmax',h);
  %   pdemesh(p,e,t);
     np=size(p,2);
     nt=size(t,2);
     f=@(x) x.*(1-x).*(x-beta);
 u0=@(x,y) (x.^2-1).*(y.^2-1); 
 v0=@(x,y) 0.*x.*y;
   
   % Remplissage des matrices de rigidité et de masse 
     Ka=sparse(np,np);
     M=sparse(np,np);
    for k=1:nt
        lg=t(1:3,k);
        x=p(1,lg);
        y=p(2,lg);
        aire=polyarea(x,y);
        b=[y(2)-y(3); y(3)-y(1); y(1)-y(2)]/2/aire;
        c=[x(3)-x(2); x(1)-x(3); x(2)-x(1)]/2/aire;
        AK=aire*(b*b'+c*c'); % Matrice de rigidité elementaire
        Ka(lg,lg) = Ka(lg,lg)+AK; % Matrice de rigidité global
        
        MK=(aire/12).*[2 1 1;1 2 1;1 1 2]; % Matrice de masse elementaire
        M(lg,lg)=M(lg,lg)+MK; % Matrice de masse global 
    end
    
 % Matrice du système bloc par bloc
    A11 = (1/dt).*M+(d1/2).*Ka; 
    A12 = lambda.*M;
    A22 = (1/dt).*M+(d2/2).*Ka+(lambda*gamma).*M;
    
    b11 = (1/dt).*M-(d1/2).*Ka ; 
    b21 = (lambda*delta).*M;
    b22 = (1/dt).*M-(d2/2).*Ka;
    
 % Condition aux bords
      bord = unique([e(1,:) e(2,:)]);
      I = eye(np);
      A22(bord,:) = I(bord,:); 
      A11(bord,:) = I(bord,:);
           
 % RESOLUTION ET TRACAGE DE LA SOLUTION APPROCHEE AUX DIFFERENTS INSTANTS
      % Conditions initiales
        u00 = ( u0(p(1,:),p(2,:)) )';
        v00 = ( v0(p(1,:),p(2,:)) )';   
     
      % Appel de u1chap
        u1chap = uchapeau(dt,lambda,delta,gamma,...
                         d1,d2,p,e,t,np,nt,u0,v0,f);
        
        u_old = u00;  u_new=sparse(np,1);
        v_old = v00;  v_new=sparse(np,1);
    for n = 1:m+1        
         F = sparse(np,1);
         for k=1:nt
            lg=t(1:3,k);
            x=p(1,lg); 
            y=p(2,lg);
            aire=polyarea(x,y);
            FK=(lambda*aire/3)*f(u1chap(lg));
            F(lg)=F(lg)+FK;
         end
        c2 = b21*u_old+b22*v_old;
        c2(bord) = zeros(length(bord),1);
        v_new = A22\c2;
        c1 = b11*u_old+F-A12*v_new;
        c1(bord) = zeros(length(bord),1);
        u_new = A11\c1;
                
        uchap = (1/2).*(3.*u_new-u_old);
        u1chap = uchap; 
        u_old = u_new;
        v_old = v_new; 
    end
    
 % Représentation de la solution
   figure; 
    pdesurf(p,t,u_new); colorbar;
    xlabel('x')
    ylabel('y')
    zlabel('uh')
    title('Solution approchée de uh à T=20')

   figure;
    pdesurf(p,t,v_new); colorbar;
    xlabel('x')
    ylabel('y')
    zlabel('vh')
    title('Solution approchée de vh à T=20') 
end