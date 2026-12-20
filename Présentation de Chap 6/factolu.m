function [L,U]=factolu(B)
  clc
 B=[1 4 5;2 10 16;3 20 42];
  n=size(B,1);
  U = B;
  L = eye(n);
for k=1:n-1
    p = U(k,k);
    for i=k+1:n
        q=U(i,k);
        U(i,k)=0;
        L(i,k)=q/p;
        for j=k+1:n
            U(i,j)=U(i,j)-q*U(k,j)/p;
        end
    end
end