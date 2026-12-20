% Algorithm 2.5 Code to compute Jacobian matrices for any triangular mesh. The inputs
% are defined in the same way as the outputs of Algorithm 2.4. The outputs are Jks, invJks,
% three-dimensional arrays containing the 2 × 2 matrices Jk and Jk?1 and detJks, a vector
% containing the determinants det(Jk).
 function [Jks,invJks,detJks]=get_jac_info(xv,yv,ne,elt2vert)
  clc
  Jks=zeros(ne,2,2); % Matrice jacobienne
  invJks=zeros(ne,2,2); % inverse de la matrice jacobienne
  % all vertices of all elements
  x1=xv(elt2vert(:,1)); x2=xv(elt2vert(:,2)); x3=xv(elt2vert(:,3));
  y1=yv(elt2vert(:,1)); y2=yv(elt2vert(:,2)); y3=yv(elt2vert(:,3));
  % Jk matrices,determinants and inverses
  Jks(:,1,1)=x2-x1;Jks(:,1,2)=y2-y1; Jks(:,2,1)=x3-x1;Jks(:,2,2)=y3-y1;
  detJks=(Jks(:,1,1).*Jks(:,2,2))-(Jks(:,1,2).*Jks(:,2,1));
  invJks(:,1,1)=(1./detJks).*(y3-y1);invJks(:,1,2)=(1./detJks).*(y1-y2);
  invJks(:,2,1)=(1./detJks).*(x1-x3);invJks(:,2,2)=(1./detJks).*(x2-x1);

 %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 % [xv,yv,elt2vert,nvtx,ne,h]=uniform_mesh_info(4);
 % [Jks, invJks detJks]=get_jac_info(xv,yv,ne,elt2vert);
 % squeeze(Jks(6,:,:))
 end
 