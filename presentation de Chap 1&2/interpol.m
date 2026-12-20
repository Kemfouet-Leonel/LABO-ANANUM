function interpol(a,b,N)
   a=0; b=1; N=20;
    h=(b-a)/N;
    X=0:1/1000:1;
    Y=2*X.*sin(2*pi*X)+3;
    Xa=0:h:1;
    Ya=2*Xa.*sin(2*pi*Xa)+3;
    plot(X,Y,'b',Xa,Ya,'r');
end
