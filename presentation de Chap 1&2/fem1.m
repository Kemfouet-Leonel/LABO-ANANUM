function fem1(a,b,N)
    a=0; b=1; N=50;
    h=(b-a)/(N-1);
    X=a:h:b;
    f=@(x) -2;
    AI=(1/h)*[1 -1; -1 1]; 
    A = zeros(N,N);
    B = zeros(N,1);
    for i = 1:N-1  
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
    B(1)=0;
    B(N)=0;
    A(1,:)=eye(1,N);
    A(N,:)=zeros(1,N);
    A(N,N)=1;
    U=A\B;
    
    X1=a:1/1000:b;
    sol=X1.*(X1-1);
    plot(X1,sol,'b',X,U,'r');
    xlabel('x')
    ylabel('y') 
    legend('Solution exacte','Solution approchee');
    title('APPROXIMATION PAR LA METHODE DES ELEMENTS FINIS EN DIMENSION UN');
end