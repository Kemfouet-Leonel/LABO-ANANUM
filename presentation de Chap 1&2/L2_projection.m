function L2_projection(a,b,N)
   a=0; b=1; N=50;
    h=(b-a)/(N-1);
    MI=(h/6)*[2 1; 1 2]; 
    M = zeros(N,N); 
    for i = 1:N-1  
        M(i,i) = M(i,i) + MI(1,1); 
        M(i,i+1) = M(i,i+1) + MI(1,2);
        M(i+1,i) = M(i+1,i) + MI(2,1);
        M(i+1,i+1) = M(i+1,i+1) + MI(2,2);
    end
    X=0:1/1000:1;
    Xa=0:h:1;
    f=@(x) 2*x.*sin(2*pi*x)+3;
    B = zeros(N,1);
    for i = 1:N-1
        BI=(h/2)*[f(Xa(i)) f(Xa(i+1))];
        B(i) = B(i) +BI(1);
        B(i+1) = B(i+1) + BI(2);
    end
    P=M\B;
    Ya=f(Xa);
    Y=f(X);
    plot(X,Y,'b',Xa,Ya,'r-*',Xa,P,'g');
    xlabel('x')
    ylabel('y') 
    legend('fonction f(x)=2xsin(2pix)+3', 'interpolation polynomiale','L2-projection');
    title('APPROXIMATION PAR UN POLYNOME LINEAIRE PAR MORCEAUX');
    Ya;
end