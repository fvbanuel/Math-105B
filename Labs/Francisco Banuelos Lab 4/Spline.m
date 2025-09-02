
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

