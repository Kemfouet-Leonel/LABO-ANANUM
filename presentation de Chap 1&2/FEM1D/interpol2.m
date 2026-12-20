function z=interpol2(a,b,N,x0)
    h=(b-a)/(N-1);
    X=a:h:b;
    f= @(x) 2*x.*sin(2*pi*x)+3;
    hold on
    for i=1:N-1
        hi=X(i+1)-X(i);
        P = @(x) (f(X(i))*(X(i+1)-x)+f(X(i+1))*(x-X(i)))/hi;
        plot([X(i) X(i+1)], P([X(i) X(i+1)]),'r');
        if (x0 >= X(i)) && (x0<=X(i+1))
            z=P(x0);
        end
    end
    plot(a:1/1000:b,f(a:1/1000:b),'b');
    legend('interpolation de f(x) = 2xsin(2pix)+3');
    title('APPROXIMATION PAR INTERPOLATION');
    hold off
end