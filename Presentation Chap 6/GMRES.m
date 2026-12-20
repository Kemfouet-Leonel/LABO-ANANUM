function GMRES(A,b,x)  
    close all;
    clc
  
   % Exemple de valeurs d'entrées
     s = 100;
     X = hilb(10);
     I = eye(10);
     A = kron(X,I);
    
     n = size(A,1);
     x0 = zeros(s,1);
     b = ones(s,1);
     N = 1e1;  % Nombre d'itération maximale
   
     eps = 1e-8; % Précision
     r0 = b-A*x0;
     beta = norm(r0);
  if beta~=0
     q = r0/beta;
     m=2; d=1; 
    while (m<=N && d>eps)
     e1 = eye(m+1,1);
     y0 = ones(m,1);
     [Q,H] = Arnoldi(A,q,m,n); 
     fun = @(y)norm(beta*e1-H*y);
     y = fminsearch(fun, y0); %permet de minimiser la fonctionnelle 
     % fun avec y0 pour condition initiale
     % y=(H'*H)\(H'*beta*e1);
      x = x0+Q(:,1:m)*y; 
      r = b-A*x;
     % r = Q(:,1:m+1)*(beta*e1-H*y);
      q = r/norm(r);
      d = norm(r)/beta;
      m = m+1;
    end  
   m-1;  % Nombre d'itération
   d;
  end
  % Vérification boîte noire
  % gmres(A,b,10,eps,N)
end