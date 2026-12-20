function x=Richardson(A,x,b,N,alpha) 
     close all; 
     clc
     
  %exemple de valeurs d'entrées
   % s = 50;
   % e = ones(s,1);
   % A = spdiags([-e 2*e -e],-1:1,s,s);
   % x = zeros(s,1);
   % b = ones(s,1);
   %  N = 1e+5; 
   % alpha = 0.5;
     
     eps = 1e-6; % précision
     d = 1;
     k=1;
   while (k<=N && d>eps)
      r = b - A*x;
      d = norm(r); 
      x = x + alpha*r;
      k = k+1;
   end
end