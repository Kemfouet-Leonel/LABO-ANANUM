function[L1,U1]=factoL1U1(A)
   clc
 A=[3 5; 6 7]
  n=size(A,1);
  U1=zeros(n);
  L1=eye(n);
  U1(1,:)=A(1,:);
for i=2:n
    for j=1:i-1
        L1(i,j)=(A(i,j)-L1(i,1:i-1)*U1(1:i-1,j))/U1(j,j)
    end
    for j=i:n
        U1(i,j)=A(i,j)-L1(i,1:i-1)*U1(1:i-1,j)
    end
  end
end
