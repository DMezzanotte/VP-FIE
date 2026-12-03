function M = mom_log_legendre(m,y)

% This program computes the modified moments
%            1
%   M_i(t)=  | p_i(x) log|x-y| dx,      i=0,...,m
%            -1
% where p_i is the orthonormal Legendre polynomial of degree i
%
% y must be a column vector
%
% M is a l x (m+1) matrix where l is the length of vector y
% M is constructed row-by-row: the k-th row contains the modified moments 
% M_i(y) i=0,...,m evaluated at y(k) k=1,...,l
%
% Last update: 10/07/2025

    l = length(y);
    M = zeros(l,m+1);

    M(:,1)=((1-y).*log(1-y)+(1+y).*log(1+y)-2)/sqrt(2);
   
    M(:,2)=sqrt(3)/2*y.*M(:,1)+sqrt(3/2)/2*((1-y).*log(1-y)-(1+y).*log(1+y));

    M(:,3)=sqrt(5/3)*y.*M(:,2)+2/3*sqrt(5/2);
    
    for i=2:m-1
        M(:,i+2)=sqrt(2*i+3)/(i+2)*(sqrt(2*i+1)*y.*M(:,i+1)-(i-1)/sqrt(2*i-1)*M(:,i));
    end
    
    
end
