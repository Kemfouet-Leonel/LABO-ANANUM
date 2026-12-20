function elasto_dynamic2(h)
    % DONNEES
    lambda=15/26;
    mu=10/26;
    u0=@(x,y) zeros(2*length(x),1);
    %v0=@(x,y) [y.*(x-1) 2*y.*(x-1)]';
    % MAILLAGE
    [p,e,t]=initmesh(domain_A,'hmax',h);
    hold on
    for E=1:size(e,2)
        lg=e(1:2,E);
        x=p(1,lg);
        y=p(2,lg);
        plot(x,y,'r'), pause(0.01), axis([0 5 0 5])
    end
    hold off
    pause(5)
    %r=Rectg(0,0,1,1);
    %[p,e,t]=initmesh(r,'hmax',h);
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
    % PRISE EN COMPTE DE LA CONDITION DE DIRICHLET
    A1=find(e(5,:)==7);
    B1=find(e(5,:)==6);
    bordD=unique([e(1,[A1 B1]) e(2,[A1 B1])]);
    I=eye(2*np);
    A([bordD bordD+np],:)=I([bordD bordD+np],:);
    M([bordD bordD+np],:)=zeros(2*length(bordD),2*np);
    
    [V,w]=eigs(A,M,10,'SM');
    
     % PRISE EN COMPTE DES CONDITIONS INITIALES
    eta=u0(p(1,:),p(2,:));     
    subplot(1,2,1), pdemesh(p,e,t,eta(1:np))
    title('(u_h)_1'), axis([0 5 0 5 -0.2 0.2])
    subplot(1,2,2), pdemesh(p,e,t,eta(np+1:2*np))
    title('(u_h)_2'), axis([0 5 0 5 -0.2 0.2])
    pause(3)
    for n=1:10       
        if w(n,n)>0
            subplot(1,2,1), pdemesh(p,e,t,V(1:np,n))
            title('(u_h)_1'), axis([0 5 0 5 -0.2 0.2])
            subplot(1,2,2), pdemesh(p,e,t,V(np+1:2*np,n))
            title('(u_h)_2'), axis([0 5 0 5 -0.2 0.2])
            pause(1)
        end
    end
end