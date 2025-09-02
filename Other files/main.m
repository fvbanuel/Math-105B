clear all
close all
clc

% %%%%%%%%%%%%%%%%%%%  plot the picture for f(x)-p(x)%%%%%%%%%%%%%%%%%%%%%%%%
subplot(2,1,1)

d = linspace(3,6,4);
for w = 1:4
    n = d(w);
    xx = linspace(1,2.9,n)';
    yy = 1./xx;
    Abs_Error(w) = abs((1/3)-f_lagrange(xx,yy,3));
end
Abs_Error(1)

plot(d,Abs_Error,'O')
title ('Difference |f(3)-P(3)| Versus n')
xlabel (' n')
ylabel ('|f(3)-P(3)| ')
%%%%%%%%%%%%%%%%%%%% plot showing the exact function and the Lagrange
%%%%%%%%%%%%%%%%%%%% interpolants using n=3, 4 and 6.%%%%%%%%%%%%%%%%%%%
subplot(2,1,2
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
ylabel('function values');




