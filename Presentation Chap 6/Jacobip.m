function Jacobip(A,b,x,N,eps)
     close all;  
     clc
     
  % Exemple de valeurs d'entrées
   e=ones(50,1);
   A=spdiags([-e 2*e -e],-1:1,50,50);
     x = zeros(50,1);
     b = ones(50,1);
  % Précondictionnement de Jacobi D^-1Ax=D^-1b  
     D = diag(diag(A));
     A1 = D\A;
     b1 = D\b;
     
     M = diag(diag(A1));
     K = M-A1;
     N = 1e5; 
     
     eps = 1e-8; % précision
     d=1;
     k=1;
    while ( k<=N && d>eps)
       x = M\K*x + M\b1;
       r = b1-A1*x;
       d = norm(r);
       k = k+1;
    end 
end