function thermo_elasticity(alpha,lambda,mu,h) % thermo_elasticity(0.2,1,1,0.1)
    r=Rectg(0,0,1,1);
    [p,e,t]=initmesh(r,'hmax',h);
    np=size(p,2);
    nt=size(t,2);
    f=@(x,y) [-4-y -2-x]'; % f=(f1,f2)
    gD=@(x,y) zeros(2*length(x),1);% gD=(gD1,gD2)
    T=@(x,y) y.*x;
    T0=@(x,y) 0;
    A=zeros(2*np);
    F=zeros(2*np,1);
    D=[lambda+2*mu 0  lambda; 0 mu 0; lambda 0 lambda+2*mu];
    MK=[2 1 1 0 0 0
        1 2 1 0 0 0
        1 1 2 0 0 0
        0 0 0 2 1 1
        0 0 0 1 2 1
        0 0 0 1 1 2]; 
    a=alpha*(3*lambda+2*mu);
    for K=1:nt
        lg=t(1:3,K);
        x=p(1,lg);
        y=p(2,lg);
        aire=polyarea(x,y);
        b=[y(2)-y(3); y(3)-y(1); y(1)-y(2)]/2/aire;
        c=[x(3)-x(2); x(1)-x(3); x(2)-x(1)]/2/aire;
        BK=[b' zeros(1,3); c' b'; zeros(1,3) c'];
        AK=aire*BK'*D*BK;
        FK=(aire/12)*MK*f(x,y);
        xK=[mean(x) mean(y)];
        GK=a*aire*(T(xK(1),xK(2))-T0(xK(1),xK(2)))*[b;c];
        A([lg;lg+np],[lg;lg+np])=A([lg;lg+np],[lg;lg+np])+AK;
        F([lg;lg+np])=F([lg;lg+np])+FK+GK;
    end
    A0=A;
    
    % PRISE EN COMPTE DE LA CONDITION DE NEUMANN    
    A1=find(e(5,:)==3);
    B1=find(e(5,:)==4);
    eN=e(:,[A1 B1]);
    for E=1:size(eN,2)
        lg=eN(1:2,E);
        x=p(1,lg);
        y=p(2,lg);
        r_E=norm([x(2)-x(1);y(2)-y(1)])/2*gN(x,y);
        F([lg;lg+np])=F([lg;lg+np])+r_E;
    end
    
    % PRISE EN COMPTE DE LA CONDITION DE DIRICHLET
    A1=find(e(5,:)==1);
    B1=find(e(5,:)==2);
    bordD=unique([e(1,[A1 B1]) e(2,[A1 B1])]);
    I=eye(2*np);
    A([bordD bordD+np],:)=I([bordD bordD+np],:);
    F([bordD bordD+np])=gD(p(1,bordD),p(2,bordD));
    
    % RESOLUTION DU PROBLEME ET REPRESENTATION GRAPHIQUE DES SOLUTIONS
    U=A\F;
    X=p(1,:)';
    Y=p(2,:)';
    er1= sqrt((U(1:np)-Y.*(X-1))'*A0(1:np,1:np)*(U(1:np)-Y.*(X-1)));
    er2= sqrt((U(np+1:2*np)-2*Y.*(X-1))'*A0(np+1:2*np,np+1:2*np)*(U(np+1:2*np)-2*Y.*(X-1)));
    disp([er1 er2])
    subplot(2,2,3), pdesurf(p,t,2*Y.*(X-1)), title('u_2'), axis([0 1 0 1 -2.5 0])
    subplot(2,2,4), pdesurf(p,t,U(np+1:2*np)), title('(u_h)_2'), axis([0 1 0 1 -2.5 0])
    subplot(2,2,1), pdesurf(p,t,Y.*(X-1)), title('u_1')
    subplot(2,2,2), pdesurf(p,t,U(1:np)), title('(u_h)_1')
end
function z=gN(x,y)
   z1=zeros(length(x),1);
   z2=zeros(length(x),1);
   for i=1:length(x)  
       if y(i)==1
           z1(i)=x(i)+1;
           z2(i)=7*x(i)-5;
       elseif x(i)==0
           z1(i)=-3*y(i)+2;
           z2(i)=-2*y(i)+1;
       end
   end
   z=[z1;z2];
end