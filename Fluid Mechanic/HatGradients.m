function [area,b,c]=HatGradients(x,y)
      L = linspace(0,2.*pi,9);
      x = 1.2*cos(L)';
      y = 1.2*sin(L)'; 
      area=polyarea(x,y); %permet de calculer 
      %l'aire d'une surface
      b=[y(2)-y(3);y(3)-y(1);y(1)-y(2)]/2/area;
      c=[x(3)-x(2);x(1)-x(3);x(2)-x(1)]/2/area;
end