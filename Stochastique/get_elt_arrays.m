% Algorithm 2.2 Subroutine to compute element arrays (with r = 1) for the BVP (2.3)–(2.4)
% with piecewise constant p,q, f . The inputs p,q and f are as in Algorithm 2.1, h is the mesh
% width and ne is the number of elements. The outputs are Kks and Mks, the element diffusion
% and mass matrices and bks, the element vectors.
function [Kks,Mks,bks]=get_elt_arrays(h,p,q,f,ne)
  Kks = zeros(ne,2,2); 
  Mks=zeros(ne,2,2);
  Kks(:,1,1)=(p./h); 
  Kks(:,1,2)=-(p./h);
  Kks(:,2,1)=-(p./h); 
  Kks(:,2,2)=(p./h);
  Mks(:,1,1)=(q.*h./3); 
  Mks(:,1,2)=(q.*h./6);
  Mks(:,2,1)=(q.*h./6); 
  Mks(:,2,2)=(q.*h./3);
  bks=zeros(ne,2); 
  bks(:,1)= f.*(h./2);
  bks(:,2) = f.*(h./2);
end