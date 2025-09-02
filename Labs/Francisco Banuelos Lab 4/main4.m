X1=[-2.4061,-1.0830,-0.6440,-0.4068,-0.2448,-0.1158,0,0.1158,0.2448,0.4068,0.6440,1.0830,2.4061];
Y1=[-0.3984,-0.7611,-0.9688,-0.9791,-0.7899,-0.4397,0,0.4397,0.7899,0.9791,0.9688,0.7611,0.3984];
n=length(X1);
for i=1:n-1
    h(i)=X1(i+1)-X1(i);
end
Z=linspace(-2,2,10);
C=Spline(X1,Y1) % The coefficient matrix

pp=mkpp(X1,C); % make piece-wise function

X2=linspace(-2,2,10);

Y2=ppval(pp,X2); % evaluate piece-wise function

for i=1:10
    YL(i)=f_lagrange(X1,Y1,Z(i)); % ordinates of Lagrange Interpolant
end
subplot(3,1,1)
plot(X2,YL)
title('Lagrange Interpolation')

f=@(x) x./(0.25 +x.^2);
g=@(x)x.^4;

B=arrayfun(g,h);
m=max(B) % for the theoretical error bound

subplot(3,1,2)
plot(X2,Y2)
title('Cubic Spline Interpolation')

Yf=f(X2); % ordinates of original function f
subplot(3,1,3)
plot(X2,Yf)
title('f(x)')

ME=max(abs(Yf-Y2)) % maximum error between function and Spline

MEL=max(abs(YL-Y2))  % maximum error between Lagrange and Spline Interpolation

function[M]=Spline(X,Y)
% computes spline coefficients through matrix M
n=length(X);
a=Y;

for i=1:n-1
    h(i)=X(i+1)-X(i);
end

for i=1:n-2
    alpha(i)=3*(Y(i+2)-Y(i+1))/(h(i+1))-3*(Y(i+1)-Y(i))/(h(i));
end

l(1)=1;
mu(1)=0;
z(1)=0;

for i=2:n-1
    l(i)=2*(X(i+1)-X(i-1))-h(i-1)*mu(i-1);
    mu(i)=h(i)/l(i);
    z(i)=(alpha(i-1)-h(i-1)*z(i-1))/l(i-1);
end
l(n)=1;
mu(n)=0;
c(n)=0;


for k=n-1:-1:1
    c(k)=z(k)-mu(k)*c(k+1);
    b(k)=(a(k+1)-a(k))/(h(k))-h(k)*(c(k+1)+2*c(k))/3;
    d(k)=(c(k+1)-c(k))/(3*h(k));
end
M=zeros(n-1,4);
for i=1:n-1
    M(i,1)=a(i);
end
for j=1:n-1
    M(j,2)=b(j);
end
for k=1:n-1
    M(k,3)=c(k);
end
for l=1:n-1
    M(l,4)=d(l);
end

end

function [P] = f_lagrange(X,Y,x)
%Implementation of Lagrange Polynomial

P = 0;

for j = 1:length(X)
    u = 1;
    l = 1;
    for k = 1:length(X)
        if k ~= j
            u = u * (x - X(k));
            l = l * (X(j) - X(k));
        end
    end
    P= P + u / l * Y(j);
end

end