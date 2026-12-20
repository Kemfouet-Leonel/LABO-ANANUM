function elasto_dynamic(h,t1,m)
    % DONNEES
    lambda=1;
    mu=1;
    rho=1;
    f=@(x,y,t) sin(t)*[y.*(1-x)-4 2*y.*(1-x)-2]';
    gD=@(x,y,t) zeros(2*length(x),1);
    u0=@(x,y) zeros(2*length(x),1);
    v0=@(x,y) [y.*(x-1) 2*y.*(x-1)]';
    u1=@(x,y,t)  sin(t)*y.*(x-1);% solution exacte u1
    u2=@(x,y,t)  2*sin(t)*y.*(x-1);% solution exacte u2
    % MAILLAGE
    dt=t1/m;
    T=0:dt:t1;
    r=Rectg(0,0,1,1);
    [p,e,t]=initmesh(r,'hmax',h);
    np=size(p,2);
    nt=size(t,2);
    % ASSEMBLAGE
    A=zeros(2*np);
    M=zeros(2*np);
    D=[lambda+2*mu 0  lambda; 0 mu 0; lambda 0 lambda+2*mu];
    MK=[2 1 1 0 0 0 
        1 2 1 0 0 0
        1 1 2 0 0 0
        0 0 0 2 1 1
        0 0 0 1 2 1
        0 0 0 1 1 2];
    for K=1:nt
        lg=t(1:3,K);
        x=p(1,lg);
        y=p(2,lg);
        aire=polyarea(x,y);
        b=[y(2)-y(3); y(3)-y(1); y(1)-y(2)]/2/aire;
        c=[x(3)-x(2); x(1)-x(3); x(2)-x(1)]/2/aire;
        BK =[b' zeros(1,3); c' b'; zeros(1,3) c'];
        AK=aire*BK'*D*BK;
        A([lg;lg+np],[lg;lg+np])=A([lg;lg+np],[lg;lg+np])+AK;
        M([lg;lg+np],[lg;lg+np])=M([lg;lg+np],[lg;lg+np])+(aire/12)*MK;
    end
    % PRISE EN COMPTE DES CONDITIONS INITIALES
    eta=u0(p(1,:),p(2,:));     
    subplot(2,2,1), pdemesh(p,e,t,eta(1:np))
    title('(u_h)_1'), axis([0 1 0 1 -1 0])
    subplot(2,2,2), pdemesh(p,e,t,u1(p(1,:),p(2,:),T(1)))
    title('u_1'), axis([0 1 0 1 -1 0])
    subplot(2,2,3), pdemesh(p,e,t,eta(np+1:2*np))
    title('(u_h)_2'), axis([0 1 0 1 -2.5 0])
    subplot(2,2,4), pdemesh(p,e,t,u2(p(1,:),p(2,:),T(1)))
    title('u_2'),axis([0 1 0 1 -2.5 0])
    
    xi=v0(p(1,:),p(2,:));
    A0=[rho*M -dt*rho*M;dt*A rho*M];
    M0=rho*[M zeros(2*np);zeros(2*np) M];
 
%RESOLUTION ET TRACAGE DE LA SOLUTION APPROCHEE AUX DIFFERENTS INSTANTS    
    for n=2:m+1       
        B=zeros(2*np,1);
        for K=1:nt
            lg=t(1:3,K);
            x=p(1,lg);
            y=p(2,lg);
            aire=polyarea(x,y);
            BK=(aire/12)*MK*f(x,y,T(n));
            B([lg;lg+np])=B([lg;lg+np])+BK;
        end
        % PRISE EN COMPTE DE LA CONDITION DE NEUMANN    
        fron1=find(e(5,:)==3);
        fron2=find(e(5,:)==4);
        eN=e(:,[fron1 fron2]);
        for E=1:size(eN,2)
            lg=eN(1:2,E);
            x=p(1,lg);
            y=p(2,lg);
            r_E=norm([x(2)-x(1);y(2)-y(1)])/2*gN(x,y,T(n));
            B([lg;lg+np])=B([lg;lg+np])+r_E;
        end
        B0=M0*[eta;xi]+[zeros(2*np,1);dt*B];
        
        % PRISE EN COMPTE DE LA CONDITION DE DIRICHLET
        fron1=find(e(5,:)==1);
        fron2=find(e(5,:)==2);
        bordD=unique([e(1,[fron1 fron2]) e(2,[fron1 fron2])]);
        I=eye(4*np);
        A0([bordD bordD+np],:)=I([bordD bordD+np],:);
        B0([bordD bordD+np])=gD(p(1,bordD),p(2,bordD));    
       
        eta_xi_new= A0\B0;
        eta=eta_xi_new(1:2*np);
        xi=eta_xi_new(2*np+1:end);
        subplot(2,2,1), pdemesh(p,e,t,eta(1:np))
        title('(u_h)_1'), axis([0 1 0 1 -1 0])
        subplot(2,2,2), pdemesh(p,e,t,u1(p(1,:),p(2,:),T(n)))
        title('u_1'), axis([0 1 0 1 -1 0])
        subplot(2,2,3), pdemesh(p,e,t,eta(np+1:2*np))
        title('(u_h)_2'), axis([0 1 0 1 -2.5 0])
        subplot(2,2,4), pdemesh(p,e,t,u2(p(1,:),p(2,:),T(n)))
        title('u_2'),axis([0 1 0 1 -2.5 0])
        pause(0.1)
    end
end
function z=gN(x,y,t)
   z1=zeros(length(x),1);
   z2=zeros(length(x),1);
   for i=1:length(x)  
       if y(i)==1
           z1(i)=x(i)+1;
           z2(i)=6*x(i)-5;
       elseif x(i)==0
           z1(i)=-3*y(i)+2;
           z2(i)=-2*y(i)+1;
       end
   end
   z=[z1;z2]*sin(t);
end