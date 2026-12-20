function  FOM()  
     clc
     
  % Exemple de valeurs d'entrées
    s = 100;
    e = ones(s,1);
    A = spdiags([-2*e 4*e -2*e],-1:1,s,s);
    b = ones(s,1);
    x0 = ones(s,1);
    N = 1e6; %Nombre d'itérations maximale
     
    n = size(A,1);
    r = b - A*x0;
    beta = norm(r);
    q=r/beta;   
    eps = 1e-8; % Précision
     m = 2;  d=1;    
   while ( m<=N && d>eps)
       [Q,H] = Arnoldi(A,q,m,n);
       e1 = eye(m,1);
       Hm = H(1:m,1:m);
       [L,U]=lu(Hm); %boîte noire
       z = L\(beta*e1);
       y = U\z;
      % y = Hm\(beta*e1);
       x = x0 + Q*y;
       r = b - A*x;
       q=r/norm(r);
       d = norm(r)/beta;
       m=m+1;
   end
  m
  d
end