n=3;
X=linspace(1,2.9,n);
Y=1./X;
x=linspace(1,3,100);
for i=1:100
    y(i)=f_lagrange(X,Y,x(i));
end

d=1/3-f_lagrange(X,Y,3) %difference f(3)-P(3) when n=3
d0=abs(d); % absolute difference

X1=linspace(1,2.9,4);
Y1=1./X1;
d1=abs(1/3-f_lagrange(X1,Y1,3));% difference |f(3)-P(3)| when n=4

X2=linspace(1,2.9,5);
Y2=1./X2;
d2=abs(1/3-f_lagrange(X2,Y2,3)); % difference |f(3)-P(3)| when n=5

X3=linspace(1,2.9,6);
Y3=1./X3;
d3=abs(1/3-f_lagrange(X3,Y3,3)); % difference |f(3)-P(3)| when n=6

D=[d0;d1;d2;d3];
N=[3;4;5;6];

subplot(2,1,1)
plot(N,D,'O')
title ('Absolute Difference |f(3)-P(3)| vs N')
xlabel('N')
ylabel('|f(3)-P(3)|')


subplot(2,1,2)
n = [3 4 6];
for q = 1:3
    X = linspace(1,2.9,n(q))';
    Y = 1./X;
    x = linspace(1,3,100)';
    for i = 1:100
        y(i) = f_lagrange(X,Y,x(i));
    end  
    if q == 1
        plot(x,y,'linewidth',2,'color','b')
        hold on
    end
    if q == 2
        plot(x,y,'linewidth',2,'color','g')
        hold on
    end
    if q == 3
        plot(x,y,'linewidth',2,'color','k')
        hold on
    end
end
plot(x,1./x,'-r','linewidth',2)
legend('n=3','n=4','n=6','actual');
title('The Exact Function f(x)=1/x and the Lagrange Interpolants');
xlabel('x');
ylabel('function values')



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