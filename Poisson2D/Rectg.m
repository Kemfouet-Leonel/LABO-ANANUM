function g=Rectg(xmin,ymin,xmax,ymax)
    xmin=0; ymin=0; xmax=1; ymax=1;
    h = 0.1;
    g=[2 xmin xmax ymin ymin 1 0;
       2 xmax xmax ymin ymax 1 0;
       2 xmax xmin ymax ymax 1 0;
       2 xmin xmin ymax ymin 1 0]';
   [p,e,t]=initmesh(g,'hmax',h);
  % pdemesh(p,e,t)
  % np=size(p,2) 
  % nt=size(t,2)
end
