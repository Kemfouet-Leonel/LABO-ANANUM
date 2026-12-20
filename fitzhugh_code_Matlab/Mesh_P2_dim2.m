
function r = Rectg(xmin,ymin,xmax,ymax)
%xmin=-1; ymin=-1; xmax=1; ymax=1;
r=[2 xmin xmax ymin ymin 1 0;
2 xmax xmax ymin ymax 1 0;
2 xmax xmin ymax ymax 1 0;
2 xmin xmin ymax ymin 1 0]';
%[p,e,t] = initmesh(r,'hmax',0.1);
%pdemesh(p,e,t)
end

model = createpde(1);
r=Rectg(-1,-1,1,1);
geometryFromEdges(model,r);
generateMesh(model,'hmax',0.1);
pdeplot(model);
[p e t]= meshToPet(model.Mesh)