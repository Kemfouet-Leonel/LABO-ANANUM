function Jacobi(A,b,x,N,eps)
     close all; 
     clc
     
  % Exemple de valeurs d'entrées
   e=ones(50,1);
   A=spdiags([-e 2*e -e],-1:1,50,50);
    x = zeros(50,1);
    b = ones(50,1);
    M = diag(diag(A));
    K = M-A;
    N = 1e5; 
     
     eps = 1e-8; % précision
     d=1;
     k=1;
   while ( k<=N && d>eps)
       x = inv(M)*K*x + inv(M)*b;
       r = b-A*x;
       d = norm(r);
       k = k+1;
     end 
     k
     d
end