function L2_projection(a,b,N)
    h=(b-a)/(N-1);
    MI=(h/6)*[2 1; 1 2]; 
    M = zeros(N,N); 
    for i = 1:N-1  
        M(i,i) = M(i,i) + MI(1,1); 
        M(i,i+1) = M(i,i+1) + MI(1,2);
        M(i+1,i) = M(i+1,i) + MI(2,1);
        M(i+1,i+1) = M(i+1,i+1) + MI(2,2);
    end
    X=0:h:1;
    f=@(x) 2*x.*sin(2*pi*x)+3;
    B = zeros(N,1);
    for i = 1:N-1
        BI=(h/2)*[f(X(i)) f(X(i+1))];
        B(i) = B(i) +BI(1);
        B(i+1) = B(i+1) + BI(2);
    end
    P=M\B;
    Xa=0:1/1000:1;
    Y=f(Xa);
    plot(Xa,Y,'b',X,P,'r');
    legend('f(x)=2xsin(2pix)+3','L2-projection de f');
    title('APPROXIMATION PAR LA L2-PROJECTION');
end