y=@(x)exp(x);
% Coefficients
D=Cheby(y,6,4)


function y = y1(x)
y = -1*(x < 0) +0.*(x==0)+ (1)*(x > 0);
end


function[I1]=SimpsonC(a,b,n,f,g)
%Approximate integral of function fg from a to b using Composite Simpson's Rule
h=(b-a)/n;
I=zeros(n,3);
I(n,1)=f(a)*g(a)+f(b)*g(b);
I(n,2)=0;
I(n,3)=0;
for i=1:n-1
    x=a+i*h;
    if mod(i,2)==0
        I(n,3)=I(n,3)+f(x)*(g(x));
    else
        I(n,2)=I(n,2)+f(x)*(g(x));
    end
end
I1=(h/3)*(I(n,1)+2*I(n,3)+4*(I(n,2)));
end

function T = cheby1(N)
% Compute the first kind Chebyshev polynomial T_N(x)
syms x
if N == 0
  T = 1;
elseif N == 1
  T = x;
else
  T0 = 1;
  T1 = x;
  for n = 2:N
    T = expand(2*x*T1 - T0);
    T0 = T1;
    T1 = T;
  end
end
end


function[a]=Cheby(f,N,n)
% Calculates the Chebyshev polynomial coeffiecients of degree N
% for a given function f on [-1,1]. n is the number of sub-itervals
% Composite Simpson Rule


a=zeros(N+1,1);
f1=@(theta)f(cos(theta));
T=@(x)1;
a(1)=(SimpsonC(acos(-1),acos(1),4,f1,T)/(SimpsonC(acos(-1),acos(1),4,T,T)));







for i=1:N
    f1=@(theta)f(cos(theta));
    T=matlabFunction(cheby1(i));
    g1=@(theta)T(cos(theta));

    a(i+1)=(SimpsonC(acos(-1),acos(1),n,f1,g1)/(SimpsonC(acos(-1),acos(1),n,g1,g1)));
end


end
 
