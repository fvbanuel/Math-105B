
N=[11,21,51,101];
h1=10/11;
h2=10/21;
h3=10/51;
h4=10/101;

f=@(x)1/(1+x.^2)



for i=0:11
    x1(i+1)=-5+i*h1;
end
for i=0:21
    x2(i+1)=-5+i*h2;
end
for i=0:51
    x3(i+1)=-5+i*h3;
end
for i=0:101
    x4(i+1)=-5+i*h4;
end

Y1=arrayfun(f,x1);
Y2=arrayfun(f,x2);
Y3=arrayfun(f,x3);
Y4=arrayfun(f,x4);

dy1=forward(Y1,x1);
dy2=forward(Y2,x2);
dy3=forward(Y3,x3);
dy4=forward(Y4,x4);

dy5=backward(Y1,x1);
dy6=backward(Y2,x2);
dy7=backward(Y3,x3);
dy8=backward(Y4,x4);

dy9=centered(Y1,x1);
dy10=centered(Y2,x2);
dy11=centered(Y3,x3);
dy12=centered(Y4,x4);
% Plots of Forward differences
figure(1)
subplot(2,2,1)
plot(x1,dy1)
title( 'forward, n=11')

subplot(2,2,2)
plot(x2,dy2)
title('forward,n=21')

subplot(2,2,3)
plot(x3,dy3)
title('forward,n=51')

subplot(2,2,4)
plot(x4,dy4)
title('forward,n=101')

% Plots of Backward differences
figure(2)
subplot(2,2,1)
plot(x1,dy5)
title( 'backward, n=11')


subplot(2,2,2)
plot(x2,dy6)
title('backward,n=21')

subplot(2,2,3)
plot(x3,dy7)
title('backward,n=51')

subplot(2,2,4)
plot(x4,dy8)
title('backward,n=101')

%Plots of centered difference

figure(3)
subplot(2,2,1)
plot(x1,dy9)
title( 'centered, n=11')


subplot(2,2,2)
plot(x2,dy10)
title('centered,n=21')

subplot(2,2,3)
plot(x3,dy11)
title('centered,n=51')

subplot(2,2,4)
plot(x4,dy12)
title('centered,n=101')


fp=@(x)-2*x./((1+x.^2)).^2 % Derivative

Y5=arrayfun(fp,x1);
Y6=arrayfun(fp,x2);
Y7=arrayfun(fp,x3);
Y8=arrayfun(fp,x4);
% Errors for Forward differences
M1=max(abs(dy1-Y5));
M2=max(abs(dy2-Y6));
M3=max(abs(dy3-Y7));
M4=max(abs(dy4-Y8));
 %Errors for backard differences
M5=max(abs(dy5-Y5));
M6=max(abs(dy6-Y6));
M7=max(abs(dy7-Y7));
M8=max(abs(dy8-Y8));



%Errors for centered difference
M9=max(abs(dy9-Y5));
M10=max(abs(dy10-Y6));
M11=max(abs(dy11-Y7));
M12=max(abs(dy12-Y8));
 
%Errors Plots vs N
figure(4)
subplot(3,1,1)
A=[M1,M2,M3,M4];
plot(N,A)
title('Forward Difference Max Error vs N')

subplot(3,1,2)
B=[M5,M6,M7,M8];
plot(N,B)
title('Backward Difference Max Error vs N')

subplot(3,1,3)
C=[M9,M10,M11,M12];
plot(N,C)
title('Centered Difference Max error vs N')


% 2nd Derivative

dy13=sndcentered (Y1,x1);
dy14=sndcentered(Y2,x2);
dy15=sndcentered(Y3,x3);
dy16=sndcentered(Y4,x4);

figure(5)
subplot(2,2,1)
plot(x1,dy13)
title('2nd Centered,N=11')

subplot(2,2,2)
plot(x2,dy14)
title('2nd centered, N=21')

subplot(2,2,3)
plot(x3,dy15)
title('2nd centered,N=51')

subplot(2,2,4)
plot(x4,dy16)
title('2nd centered,N=101')

fpp=@(x)2*(3*x.^2-1)./((x.^2+1)^3) %2nd Deriavtive

Y9=arrayfun(fpp,x1);
Y10=arrayfun(fpp,x2);
Y11=arrayfun(fpp,x3);
Y12=arrayfun(fpp,x4);
% Errors for 2nd derivative centered difference
M13=max(abs(dy13-Y9));
M14=max(abs(dy14-Y10));
M15=max(abs(dy15-Y11));
M16=max(abs(dy16-Y12));

% 2nd Deriavtive Errors Plots vs N
figure(6)
D=[M13,M14,M15,M16];
plot(N,D)
title('2nd Deriative Centered Difference Max Error vs N')


%f'0)
h=(f(10^-1)-f(0))/(10^-1);
j=(f(10^-2)-f(0))/(10^-2);
k=(f(10^-5)-f(0))/(10^-5);
l=(f(10^-10)-f(0))/(10^-10);
z=(f(10^-20)-f(0))/(10^-20);
v=(f(10^-40)-f(0))/(10^-40);

figure(7)
q1=[h,j,k,l,z,v];
N2=[1,2,5,10,20,40];
plot(N2,q1)
title( ' Forward difference at 0 vs N2')

function[a]=forward(Y,x)
a=zeros(1,length(x));
for i=1:length(x)-1
    a(i)=(Y(i+1)-Y(i))/(x(i+1)-x(i));
end
end

function[a]=backward(Y,x)
a=zeros(1,length(x));
for i=2:length(x)
    a(i-1)=(Y(i)-Y(i-1))/(x(i)-x(i-1));
end

end

function[a]=centered(Y,x)
a=zeros(1,length(x));
for i=1:length(x)-2
    a(i)=(Y(i+2)-Y(i))/(x(i+2)-x(i));
end
end

function[a]=sndcentered(Y,x)
a=zeros(1,length(x));
for i=2:length(x)-1
    a(i-1)=(Y(i-1)-2*Y(i)+Y(i+1))/(x(i+1)-x(i))^2;
end
end

