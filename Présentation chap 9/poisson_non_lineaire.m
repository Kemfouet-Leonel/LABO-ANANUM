function poisson_non_lineaire   
% Probleme 
% -div(a(u)grad(u)) = f dans (0;1)^2
% u = 0 sur le bord de (0;1)^2
    r=Rectg(0,0,1,1);
    [p,e,t]=initmesh(r,'hmax',0.1);
    np=size(p,2);
    nt=size(t,2);
    
    u=zeros(np,1);
    d=ones(np,1);
    n=0;
    it_max=1e5;
    
    xc=(p(1,t(1,:))+p(1,t(2,:))+p(1,t(3,:)))/3;
    yc=(p(2,t(1,:))+p(2,t(2,:))+p(2,t(3,:)))/3;
    ep=1e-9;
    while n<it_max && norm(d)>ep
        uc=(u(t(1,:))+u(t(2,:))+u(t(3,:)))/3;
        ac=a(uc);
        dac=(a(uc+ep)-ac)/ep;
        fc=f(xc,yc);
        [ux,uy]=pdegrad(p,t,u);
        J=zeros(np);
        r=zeros(np,1);
        
        for K=1:nt
            lg=t(1:3,K);
            x=p(1,lg);
            y=p(2,lg);
            aire=polyarea(x,y);
            b=[y(2)-y(3); y(3)-y(1); y(1)-y(2)]/2/aire;
            c=[x(3)-x(2); x(1)-x(3); x(2)-x(1)]/2/aire;
            r_K=(fc(K)*ones(3,1)/3-ac(K)*(ux(K)*b+uy(K)*c))*aire;
            J_K=(ac(K)*(b*b'+c*c')+dac(K)*(ux(K)*b+uy(K)*c)*ones(1,3)/3)*aire;
            J(lg,lg)=J(lg,lg)+J_K;
            r(lg)=r(lg)+r_K;
        end
        
        bord=unique([e(1,:) e(2,:)]);
        I=eye(np);
        J(bord,:)=I(bord,:);
        r(bord)=zeros(length(bord),1);
        d=J\r;
        u=u+d;
        n=n+1;
    end
    disp(n)
    norm(d)
    subplot(1,2,2)        
    pdemesh(p,e,t,u), axis([0 1 0 1 0 0.065]) 
    xlabel('x')
    ylabel('y')
    zlabel('u_h')
    title('Solution approchee')

    subplot(1,2,1)
    pdemesh(p,e,t,sol(p(1,:),p(2,:))), axis([0 1 0 1 0 0.065])
    xlabel('x')
    ylabel('y')
    zlabel('u')
    title('Solution exacte')

end

function z=sol(x,y)
    z=x.*y.*(1-x).*(1-y);
end
function z=a(u)
    z=1+u;
end
function z=f(x,y)   
    %u=x.*y.*(1-x).*(1-y);
    %ux=(-2*x+1).*(1-y).*y;
    %uy=(-2*y+1).*(1-x).*x;
    %uxx=-2*y.*(1-y);
    %uyy=-2*x.*(1-x);
    %z= -(ux.^2+uy.^2+(1+u).*(uxx+uyy));
    z=-(((-2*x+1).*(1-y).*y).^2 + ((-2*y+1).*(1-x).*x).^2 +(1+x.*y.*(1-x).*(1-y)).*(-2*y.*(1-y)-2*x.*(1-x)));
end