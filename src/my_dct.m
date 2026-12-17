function [X] = my_DCT(input_signal,N)
%MY_DCT Summary of this function goes here
%   Detailed explanation goes here
X = zeros(1, N);
for k = 1:N 
    temp = 0;
    for n = 1:N
        temp = temp + input_signal(n) * cos(pi * (k-1) * (2*(n-1)+1) / (2*N));
    end
    if k == 1
        X(k) = sqrt(2/N) * (1/sqrt(2)) * temp;
    else
        X(k) = sqrt(2/N) * temp;
    end
end
end

