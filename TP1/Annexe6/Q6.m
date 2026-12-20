clear all; clc;

%INITIALISATION DES PARAMETRES
a=1;
N=30;
U=zeros(N+2,N+2);%solution finale et 2D
X=zeros(N*N,1); %solution detachée en 1D
bh=zeros(N*N,1); %second membre
h=a/(N+1);
ih=linspace(h,N*N*h,N*N);
jh=ih;
%[Pi,Pj]=meshgrid(ih);

%CONSTRUCTION DE Ah
In=-1*eye(N,N);
Ah=zeros(N*N,N*N);
Tn=diag(4*ones(N,1))+diag(-1*ones(N-1,1),-1)+diag(-1*ones(N-1,1),1);
i=1; j=N+1;
while (i<=(N-1)*N)&&(j<=(N)*N)
    Ah(i:i+N-1,j:j+N-1)=In;% ajout de In en diagonale sup
    Ah(j:j+N-1,i:i+N-1)=In;% ajout de In en diagonale inf
    Ah(i:i+N-1,i:i+N-1)=Tn;% ajout de Tn en diagonale
    i=i+N; j=j+N;
end
Ah(i:i+N-1,i:i+N-1)=Tn;%ajout de dernier bloc diagonal
%Ah

%CONSTRUCTION DE bh
for i=1:N*N
bh(i)=f(ih(i),jh(i));
end

%RESOLUTION DE Ah*X=bh PAR INVERSION
X=Ah\bh;

%REARRANGEMENT DANS LA MATRICE SOLUTION FINALE U
i=N+1;j=1;
while (i>=2)
    U(i,2:N+1)=X(j:j+N-1)';
    i=i-1;j=j+N;
end

%AFFICHAGE DE LA SURFACE SOLUTION
surf(U)
xlabel('x'); ylabel('y'); zlabel('U(x,y)');
