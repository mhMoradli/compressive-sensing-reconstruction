function [x_trunc] = my_IDCT(X,N)
%MY_IDCT Summary of this function goes here
%   Detailed explanation goes here
x_trunc = zeros(1, N);
for n = 1:N 
    temp = 0;
    for k = 1:N
        expr = X(k) * cos(pi * (k-1) * (2*(n-1)+1) / (2*N));
        if k == 1
            expr = expr * (1/sqrt(2));
        end
        temp = temp + expr;
    end
    x_trunc(n) = sqrt(2/N) * temp ;
end
end

