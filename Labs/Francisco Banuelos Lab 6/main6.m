fun=@(x)x.*log(x).^1
I=integral(fun,1,2)% True value of the integral
% Trapezoidal Estimation and Error (Non-composite)
T=((2-1)/2)*(log(1)+2*log(2));
ET=abs(T-I);
%Simpson Estimation and error(Non-composite)
S=(1/3)*(log(1)+4*1.5*log(1.5)+2*log(2));
ES=abs(S-I);

h1=1/10; %n=10
h2=1/20;% n=20
h3=1/50; % n=50
h4=1/100; %n=100

% Composite approximations
A=SimpsonC(1,2,10,fun);
B=SimpsonC(1,2,20,fun);
C=SimpsonC(1,2,50,fun);
D=SimpsonC(1,2,100,fun);

E=TrapezoidalC(1,2,10,fun);
F=TrapezoidalC(1,2,20,fun);
G=TrapezoidalC(1,2,50,fun);
H=TrapezoidalC(1,2,100,fun);

figure(1)
N=[10,20,50,100];
S=[A,B,C,D];
T=[E,F,G,H];
plot(N,S)
xlabel('N')
ylabel('Quadrature')
hold on
plot(N,T)
title('N vs Quadrature of f')
legend('Simpson','Trapezoidal')

%Plotting N vs Errors
figure(2)
E1=[abs(A-I),abs(B-I),abs(C-I),abs(D-I)]; %Error vector for Simpson Rule
E2=[abs(E-I),abs(F-I),abs(G-I),abs(H-I)]; % Error vector for Trapezoidal Rule
plot(N,E1)
xlabel('N')
ylabel('Error')
hold on
plot(N,E2)
title('N vs Errors')
legend('Simpson','Trapezoidal')


function[I1]=SimpsonC(a,b,n,f)
%Approximate integral of function f from a to b using Composite Simpson's Rule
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


