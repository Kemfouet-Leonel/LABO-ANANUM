function  seidel(A,b,x,N,eps)
     close all;
     clc
  % Exemple de valeurs d'entrées
     s=50;
     e=ones(s,1);
     A=spdiags([-e 2*e -e],-1:1,s,s);
     x = zeros(s,1);
     b = ones(s,1);
     M = tril(A);
     K = M - A;
     N = 1e5; 
     
     eps = 1e-6; % précision
     r=b-A*x;
     d=1;
     k=1;
   while (k<=N && d>eps)
      x = M\K*x + M\b ;
      r = b-A*x;
      d = norm(r);
      k = k+1;
   end 
  % k
  % d
end