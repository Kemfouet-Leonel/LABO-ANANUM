function rotgivens(m,H)
clc
m=6;
H = 5*ones(m+1,m);
for i=1:m-1
  G=eye(m);
  G(i,i)=H(i,i)/sqrt( H(i,i)^2 + H(i+1,i)^2 );
  G(i+1,i+1)=H(i,i)/sqrt( H(i,i)^2 + H(i+1,i)^2 );
  G(i,i+1)=H(i+1,i)/sqrt( H(i,i)^2 + H(i+1,i)^2 );
  G(i+1,i)=-H(i+1,i)/sqrt( H(i,i)^2 + H(i+1,i)^2 );
  B=G;
  B=B*G
end 
end   