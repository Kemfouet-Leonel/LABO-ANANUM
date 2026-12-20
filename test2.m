function [ U sumx ] = test2(N, maxx)
P=[0.1 0.7 0.2];
W=[0 1 2];
%P = [0.01 0.05 0.119 0.221 0.522 0.72 0.88 0.965 1];

%W = [50 150 250 350 450 550 650 750 850 950];
[m, n] = size(P);
U = zeros(N, N);
sum1 = 0;
 sum2 = 0;
 umin = 0;
 sumx = zeros(N,N);
for k = N
    J = sum1;
    
    for x=0:maxx
        sum(k,x+1) = 0;
        for i=1:n
          
            sum(k,x+1) = sum(k,x+1) +((x-W(i))^2+J)*P(i);
                
           
        end
        sum1(k,x+1) = sum(k,x+1);
         umin=0; 
       % if x == maxx
          %  sum3(x+1)=sum1
       % else
       
        
         for u = 1:maxx-x
             sum(k,x+1) = 0;
             for i = 1:n
              
                 sum(k,x+1) = sum(k,x+1)+((x+u-W(i))^2+J)*P(i);
             end
                sum2(k,x+1) = sum(k,x+1) + u;
             if sum2(k,x+1) < sum1(k,x+1)
                umin = u;
                sum1(k,x+1) = sum2(k,x+1);
             end 
             sum3(k,x+1) = sum1(k,x+1);
         end
         U(k,x+1) = umin
         
        %end 
         sumx(k,x+1) = sum1(k,x+1)
      % U = umin
    end
U(k,x+1) = umin
end








for k = N-1:-1:1
    %J(k+1,x+1) = sumx(k+1,x+1)
    J=sumx;
    for x=0:maxx
        sum(k,x+1) = 0;
        for i=1:n
            a=x-W(i);
            s1=max(0,a);
          
            sum(k,x+1) = sum(k,x+1) +((x-W(i))^2+J(k+1,s1+1))*P(i);
        
               
        end
        umin=0 ;
        sum1(k,x+1) = sum(k,x+1);
       % if x == maxx
          %  sum3(x+1)=sum1
       % else
       
        
         for u = 1:maxx-x
             sum(k,x+1) = 0;
             for i = 1:n
                 b=x+u-W(i);
                 s3=max(0,b);
                
                    sum(k,x+1) = sum(k,x+1)+((x+u-W(i))^2+J(k+1,s3+1))*P(i);
               
             end
                sum2(k,x+1) = sum(k,x+1) + u;
             if sum2(k,x+1) < sum1(k,x+1)
                umin = u;
                sum1(k,x+1) = sum2(k,x+1);
             end 
             sum3(k,x+1) = sum1(k,x+1);
         end
         U(k,x+1) = umin
        %end 
         sumx(k,x+1) = sum1(k,x+1)
       
    end
U(k,x+1) = umin
end
end

