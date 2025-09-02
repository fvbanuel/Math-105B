function [F] = NewDiv(X,Y)
%UNTITLED2 Summary of this function goes here
%   Creates n+1 x n+1 matrix whose entries are the coefficients

n=length(X)-1;

F=zeros(n+1)
for i=1:n+1
    F(i,1)=Y(i);
end

    
for i=1:n
    for j=1:i
        F(i+1,j+1)=(F(i+1,j)-F(i,j))/X(i+1)-X(i-j+1);
    end
end
end

