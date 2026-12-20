function projection(A,x,b,N,eps)
     close all; 
     clc
     
  % Exemple de valeurs d'entrées
     e=ones(100,1);
     A=spdiags([-e 2*e -e],-1:1,100,100);
     x = ones(100,1);
     b = ones(100,1);
     N = 1e5; %Nombre d'itérations maximale
     
     eps = 1e-8;  
     d=1; 
     k=1;
   while ( k<=N && d>=eps)
      r = b - A*x; % le résidu
      alpha = r'*r/(r'*A*r);
      x = x + alpha*r;
      d = norm(r);
      k = k+1;
   end
  % d
  % k
end