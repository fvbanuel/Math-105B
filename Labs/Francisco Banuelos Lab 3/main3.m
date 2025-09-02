X=[1,2,3];
Y=[1.105170918,1.491824698,2.459603111];
YP=[0.2210341836,0.5967298792,1.475761867];

X1=[1,2];
Y1=[1.105170918,1.491824698];
YP1=[0.2210341836,0.5967298792];

[C,Z]=Her1(X,Y,YP) % coefficient matrix and Z nodes fOr H5

H5=HerP(Z,1.25,C,X) %H5  at z=1.25

[C1,Z1]=Her1(X1,Y1,YP1) %  for H3 

H3=HerP(Z1,1.25,C1,X1) %H3 at 1.25

E5=abs(H5-1.169)
E3=abs(H3-1.169)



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

    