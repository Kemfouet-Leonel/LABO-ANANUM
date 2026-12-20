function MINRES(A,x,b,N) % A est symétrique 
     close all; 
     clear all; 
     clc
     
  %exemple de valeurs d'entrées
    n = 100; 
    e = ones(n,1); 
    A = spdiags([-2*e 4*e -2*e],-1:1,n,n);
    b = ones(n,1);
    x = ones(n,1);
    N = 1e5; %Nombre d'itérations maximale
    r = b - A*x; % le résidu
    eps = 1e-8;  % tolérance
    p=r;  
    s=A*p;
    k=1;
    d=1;
    while (k<=N & d>eps)
        alpha=(r'*s)/(s'*s);
        x=x+alpha*p;
        r=r-alpha*s;
   
        d=norm(r); 
        beta=(s'*r)/(r'*r);
        p=p-beta*p;
        s=A*r;
        k=k+1;
    end
     k
     d
   minres(A,b,eps,N);
end