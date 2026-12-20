function z=interpol1(X,Y,x0)
   X=rand(5); Y=rand(5); x0 = 5;
    hold on
    for i=1:length(X)-1
        hi=X(i+1)-X(i);
        P = @(x)(Y(i)*(X(i+1)-x)+Y(i+1)*(x-X(i)))/hi;
        plot([X(i) X(i+1)], P([X(i) X(i+1)]));
        if (x0 >= X(i)) && (x0<=X(i+1))
            z=P(x0);
        end
    end
    hold off
end