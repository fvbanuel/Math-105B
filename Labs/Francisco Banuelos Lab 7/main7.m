
f=@(x)cos(2*x).*exp(-x.^1)
c=ASS1(0,2*pi,f,0.5*1e-4,20)

A=integral(f,0,2*pi)

h1=2*pi/10;
h2=2*pi/20;
h3=2*pi/50;
h4=2*pi/100;


B=SimpsonC(0,2*pi,10,f)
C=SimpsonC(0,2*pi,20,f)
D=SimpsonC(0,2*pi,50,f)
E=SimpsonC(0,2*pi,100,f)

figure(1)
N=[10,20,50,100];
%Error Estimates for Non-Adaptive Composite Simpson
S=[abs(B-A),abs(C-A),abs(D-A),abs(E-A)];
plot(N,S)
xlabel('N')
ylabel('Errors of Quadrature')
title(' Errors of Quadrature of f vs N')
legend('Simpson')

function[APP]=ASS1(AA,BB,F,EPS,N)

    
 % To approximate I = integral of f(x)  from a to b to within
 % a given tolerance TOL:
 
 
 
% STEP 1
 APP = 0;
 I = 1;
 TOL = zeros(1,N);
 A = zeros(1,N);
 H = zeros(1,N);
 FA = zeros(1,N);
 FC = zeros(1,N);
 FB = zeros(1,N);
 S = zeros(1,N);
 L = zeros(1,N);
 FD = zeros(1,N);
 FE = zeros(1,N);
 V = zeros(1,7);
 TOL(I) = 10*EPS;
 A(I) = AA;
 H(I) = 0.5*(BB-AA);
 FA(I) = F(AA);
 FC(I) = F((AA+H(I)));
 FB(I) = F(BB);
% Approximation from Simpson's method for entire interval.
 S(I) = H(I)*(FA(I)+4*FC(I)+FB(I))/3;
 L(I) = 1;
% STEP 2
 while I > 0 
% STEP 3
 FD = F((A(I)+0.5*H(I)));
 FE = F((A(I)+1.5*H(I)));

% Approximations from Simpson's method for halves of intervals
 S1 = H(I)*(FA(I)+4*FD+FC(I))/6;
 S2 = H(I)*(FC(I)+4*FE+FB(I))/6;
% Save data at this level
 V(1) = A(I);
 V(2) = FA(I);
 V(3) = FC(I);
 V(4) = FB(I);
 V(5) = H(I);
 V(6) = TOL(I);
 V(7) = S(I);
 LEV = L(I);
% STEP 4
% Delete the level
 I = I-1;
% STEP 5
 if abs(S1+S2-V(7)) < V(6) 
 APP = APP+(S1+S2);
 else
 if LEV >= N
     disp('Number of Levels exceeds N')
 return
% procedure fails
 else
% Add one level
% Data for right half subinterval
 I = I+1;
 A(I) = V(1)+V(5);
 FA(I) = V(3);
 FC(I) = FE;
 FB(I) = V(4);
 H(I) = 0.5*V(5);
 TOL(I) = 0.5*V(6);
 S(I) = S2;
 L(I) = LEV+1;
% Data for left half subinterval
 I = I+1;
 A(I) = V(1);
 FA(I) = V(2);
 FC(I) = FD;
 FB(I) = V(3);
 H(I) = H(I-1);
 TOL(I) = TOL(I-1);
 S(I) = S1;
 L(I) = L(I-1);
 end
 end
 end
end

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
