function fem3(a,b,N)
   a=0; b=1; N=50;
    h=(b-a)/(N-1);
    X=a:h:b;
    f=@(x) 0;
    a0=@(x) 1+x;
     
    A = zeros(N,N);
    B = zeros(N,1);
    for i = 1:N-1  
        AI=(a0((X(i+1)+X(i))/2)/h)*[1 -1; -1 1];
        A(i,i) = A(i,i) + AI(1,1); 
        A(i,i+1) = A(i,i+1) + AI(1,2);
        A(i+1,i) = A(i+1,i) + AI(2,1);
        A(i+1,i+1) = A(i+1,i+1) + AI(2,2);
    end
    
    
    for i = 1:N-1
        BI=(h/2)*[f(X(i)) f(X(i+1))];
        B(i) = B(i) +BI(1);
        B(i+1) = B(i+1) + BI(2);
    end
    
    X1=a:1/1000:b;
    sol=2*log(1+X1);
    A(1,:)=eye(1,N);
    B(1)=sol(1);
    B(N)=B(N)+a0(b);
    
    U=A\B;
    
    
    plot(X,U,'r',X1,sol,'b');
    xlabel('x')
    ylabel('y') 
    %legend('Solution exacte','Solution approchee');
    title('APPROXIMATION PAR LA METHODE DES ELEMENTS FINIS EN DIMENSION UN');
end