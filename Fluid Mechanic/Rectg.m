 function squareg=Rectg(xmin,ymin,xmax,ymax)
    xmin=-1; ymin=-1; xmax=1; ymax=1;
    squareg=[2 xmin xmax ymin ymin 1 0;
       2 xmax xmax ymin ymax 1 0;
       2 xmax xmin ymax ymax 1 0;
       2 xmin xmin ymax ymin 1 0]';
   [p,e,t]=initmesh(squareg,'hmax',1)
   pdemesh(p,e,t)
end
