X1=[0.0,0.1,0.3,0.6,1];
Y1=[-6.0,-5.89483,-5.65014,-5.17788,-4.28172];

F1=NewDiv(X1,Y1);
P1=NewDivP(X1,0.05,F1) %evalute polynomial at x=0.5

% New Point at x=1.1, f(1.1)=-3.99583
X2=[0.0,0.1,0.3,0.6,1,1.1];
Y2=[-6.0,-5.89483,-5.65014,-5.17788,-4.28172,-3.99583];
F2=NewDiv(X2,Y2);
P2=NewDivP(X2,1.05,F2) % evaluate polynomial at x=1.05

% Error Analysis
% P3, P6 both approximate f at 0.05
% P4, P5 both approximate f at 1.05

% for x=0.05
X3=[0.0,0.1,0.3,0.6];% nodes for 3rd degree approximation
Y3=[-6.0,-5.89483,-5.65014,-5.17788];
F3=NewDiv(X3,Y3);
P3=NewDivP(X3,0.05,F3) % 3rd degree approximation

X6=[0.0,0.1,0.3]; % nodes for 2nd degree approximation
Y6=[-6.0,-5.89483,-5.65014];
F6=NewDiv(X6,Y6);
P6=NewDivP(X6,0.05,F6)

% for x=1.05
X4=[0.1,0.3,0.6,1];  % nodes for 3rd degree approximation
Y4=[-5.89483,-5.65014,-5.17788,-4.28172];
F4=NewDiv(X4,Y4);
P4=NewDivP(X4,1.05,F4) % 3rd degree approxiamtion

X5=[0.1,0.3,0.6,1,1.1]; % nodes for 4th degree approximation
Y5=[-5.89483,-5.65014,-5.17788,-4.28172,-3.99583];
F5=NewDiv(X5,Y5);
P5=NewDivP(X5,1.05,F5) % 4th degree approximation 

%Largest Errors
E1=abs(P6-P1) %x=0.05

E2=abs(P4-P2) %x=1.05





 
function [P]=NewDivP(X,x,F)
% Construct the Lagrange Polynomial at x
n=length(X)-1;
P = F(n+1,n+1);
 for i = n-1:-1:1
    P = P*(x-X(i)) + F(i,i);
 end
end


function [F] = NewDiv(X,Y)
%Creates n+1 x n+1 lower triangular matrix whose non-zero entries are the coefficients

n=length(X)-1;

F=zeros(n+1);
for i=1:n+1
    F(i,1)=Y(i);
end

    
for i=1:n
    for j=1:i
        F(i+1,j+1)=(F(i+1,j)-F(i,j))/X(i+1)-X(i-j+1);
    end
end
end