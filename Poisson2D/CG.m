function  x=CG(A,x,B) % A est SDP
     close all;  
     clc
     
  % Exemple de valeurs d'entrées
   % s = 100;
   % e=ones(s,1);
   % A=spdiags([-e 2*e -e],-1:1,s,s);
   % B = ones(s,1);
   % x = zeros(s,1);
    N = 1e8; %Nombre d'itérations maximale
     
     eps = 1e-8; % précision
     r0 = B - A*x;
     p = r0;
     d=1;   k=1;
   while ( k<=N && d>eps)
       t = A*p;
       alpha = (r0'*r0)/(p'*t);
       x = x + alpha*p;
       r = r0 - alpha*t;
       beta = (r'*r)/(r0'*r0);
       p = r + beta*p;
       r0 = r;
       d = norm(r);
       k = k+1;
   end
d
k
%vérification boite noire
% pcg(A,B,eps,N); 
end