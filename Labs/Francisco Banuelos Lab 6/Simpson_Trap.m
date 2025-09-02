function[I1]=SimpsonC(a,b,n,f)
%Approximate integral of function f from a to b using Simpson's Rule
h=(b-a)/n;
I=zeros(n,3);
I(n,1)=f(a)+f(b);
I(n,2)=0;
I(n,3)=0;
for i=1:n-1
    x=a+i*h;
    if mod(i,2)==0
        I(n,3)=I(n,3)+f(x);
    else
        I(n,2)=I(n,2)+f(x);
    end
end
I1=(h/3)*(I(n,1)+2*I(n,3)+4*(I(n,2)));
end

function[I1]=TrapezoidalC(a,b,n,f)
%Approximate integral of function f from a to b using Composite Trapezoidal Rule
h=(b-a)/n;
I=zeros(n,2);
I(n,1)=f(a)+f(b);
I(n,2)=0;
for i=1:n-1
    x=a+i*h;
    I(n,2)=I(n,2)+f(x);
    
end
I1=(h/2)*(I(n,1)+2*I(n,2));
end

