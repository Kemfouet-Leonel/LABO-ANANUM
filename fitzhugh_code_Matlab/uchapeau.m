function  u1chap=uchapeau(dt,lambda,delta,gamma,d1,d2,...
                                 p,e,t,np,nt,u0,v0,f)
    clc
%  Paramètres du système
%    lambda = 1.;
%    delta = 5e-3;
%    beta = 0.15;
%    gamma = 0.025;
%    d1 = 1;
%    d2 = 0;
%    dt = 1e-3;
%        
%   % Maillage
%     h = 20;
%    r=Rectg(-100,-100,100,100); 
%    [p,e,t]=initmesh(r,'hmax',h);
%     np=size(p,2);
%     nt=size(t,2);
%     f=@(x) x.*(1-x).*(x-beta);
%     u0=@(x,y) (x.^2-1).*(y.^2-1);
%     v0=@(x,y) 0.*x.*y;
    
   % Condition initiale
    u00 = ( u0(p(1,:),p(2,:)) )';
    v00 = ( v0(p(1,:),p(2,:)) )';
  %  pdesurf(p,t,u00);
   
   % REMPLISSAGE DE LA MATRICE DE RIGIDITE ET DE LA MATRICE DE MASSE   
    Ka = sparse(np,np);
    M = sparse(np,np);
    F = sparse(np,1);
    for k=1:nt
        lg=t(1:3,k);
        x=p(1,lg);
        y=p(2,lg);
        aire=polyarea(x,y);
        b=[y(2)-y(3); y(3)-y(1); y(1)-y(2)]/2/aire;
        c=[x(3)-x(2); x(1)-x(3); x(2)-x(1)]/2/aire;
        AK =aire*(b*b'+c*c'); % Matrice de rigidité elementaire
        Ka(lg,lg) = Ka(lg,lg)+AK; % Matrice de rigidité global
        
        MK=(aire/12).*[2 1 1;1 2 1;1 1 2]; % Matrice de masse elementaire
        M(lg,lg)=M(lg,lg)+MK; % Matrice de masse global
        
        FK=(lambda*aire/3)*f(u00(lg)); % second membre elmentaire
        F(lg)=F(lg)+FK; % Second membre global
    end
    
  % Matrice du système bloc par bloc
     A11 = (2/dt).*M+d1.*Ka; 
     A12 = lambda.*M;
     A22 = (1/dt).*M+(d2/2).*Ka+(lambda*gamma).*M;
    
     b11 = (2/dt).*M ; 
     b21 = (lambda*delta).*M;
     b22 = (1/dt).*M-(d2/2).*M;
     
     b1 = b11*u00+F;
     b2 = b21*u00+b22*v00;
      
  % Condition aux bords
     bord=unique([e(1,:) e(2,:)]);
     I=eye(np);
     A22(bord,:)=I(bord,:);
     b2(bord)=zeros(length(bord),1);
     v1 = A22\b2;
     b = b1 - A12*v1;
     A11(bord,:)=I(bord,:);
     b(bord)=zeros(length(bord),1);
     u1chap = A11\b;
             
 % Représentation de la solution
%    figure; 
%     pdesurf(p,t,u00)
%     xlabel('x')
%     ylabel('y')
%     zlabel('u0')
%     title('Solution initiale de u0')
% 
%    figure;
%     pdesurf(p,t,v00)
%     xlabel('x')
%     ylabel('y')
%     zlabel('v0')
%     title('Solution initiale de v0')
%     
%    figure; 
%     pdesurf(p,t,u1chap)
%     xlabel('x')
%     ylabel('y')
%     zlabel('u_{1chap}')
%     title('Solution approchée de u1chap')
%     
%    figure; 
%     pdesurf(p,t,v1)
%     xlabel('x')
%     ylabel('y')
%     zlabel('v1')
%     title('Solution approchée de v1 à T=1') 
end