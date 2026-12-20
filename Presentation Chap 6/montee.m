 % Méthode des descentes Ux=b 
% où U est une matrice triangulaire 
% supérieure

function x=montee(A,b,x)
  clc
 % Exemple de valeurs d'entrées 
 % n=3;
 % B=[1 4 5;2 10 16;3 20 42];
 % b=[-1 2 10]';
 % [L,U]=factolu(B);
 % A=U;  x=zeros(n,1);
   
   if A(n,n)~=0
     x(n)=b(n)/A(n,n);
   end
   
  for i=1:n-1
      k=0;
      for j=2:n
       k=k+A(n-i,n+2-j)*x(n+2-j)
      end
    if A(n-i,n-i)~=0
       x(n-i)=(b(n-i)-k)/A(n-i,n-i);
    end
  end