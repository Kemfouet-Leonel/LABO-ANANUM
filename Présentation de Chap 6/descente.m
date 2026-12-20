% Méthode des descentes Lx=b 
% où L est une matrice triangulaire 
% inferieure

function x = descente(A,b,x)
  clc    
% Exemple de valeurs d'entrées  
%  n=3;
%  B=[1 4 5;2 10 16;3 20 42];
%  [L,U]=factolu(B);
%  A=L;
%  b=[-1 2 19]';
%  x=zeros(n,1);

  if A(1,1)~=0
    x(1)=b(1)/A(1,1);
  end
  
  for i=2:n
      k=0;
      for j=1:i-1
         k=k+A(i,j)*x(j)
      end
      if A(i,i)~=0
         x(i)= (b(i)-k)/A(i,i);
      end
  end
end