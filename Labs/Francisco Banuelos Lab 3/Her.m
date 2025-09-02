function[Q,Z]=Her1(X,Y,YP)

n=length(X)-1;
Z=zeros(1,2*n+2);
for i=1:n+1
    Z(2*i-1)=X(i);
    Z(2*i)=X(i);
    
    Q(2*i-1,1)=Y(i);
    Q(2*i,1)=Y(i);
    Q(2*i,2)=YP(i);
    
    if i~=2
        Q(2*i-1,2)=(Q(2*i-1,1)-Q(2*i,1))/Z(2*i-1)-Z(2*i);
    end
end

for i=2:2*n+1
    for j=2:i
        Q(i+1,j+1)=(Q(i+1,j)-Q(i,j))/(Z(i+1)-Z(i-j+1));
    end
end
end

function [P]=HerP(Z,z,Q,X)
% Construct the Hermite Polynomial at z
n=length(X)-1;
P = Q(2*n+2,2*n+2);
 for i = 2*n+1:-1:1
    P = P*(z-Z(i)) + Q(i,i);
 end
end

    
    