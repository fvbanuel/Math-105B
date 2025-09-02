function[a]=forward(Y,x) 
%Forward diffrence
a=zeros(1,length(x));
for i=1:length(x)-1
    a(i)=(Y(i+1)-Y(i))/(x(i+1)-x(i));
end
end

function[a]=backward(Y,x)
%Backward difference
a=zeros(1,length(x));
for i=2:length(x)
    a(i-1)=(Y(i)-Y(i-1))/(x(i)-x(i-1));
end

end

function[a]=centered(Y,x)
%centered difference
a=zeros(1,length(x));
for i=1:length(x)-2
    a(i)=(Y(i+2)-Y(i))/(x(i+2)-x(i));
end
end

function[a]=sndcentered(Y,x)
%centered difference for second derivative
a=zeros(1,length(x));
for i=2:length(x)-1
    a(i-1)=(Y(i-1)-2*Y(i)+Y(i+1))/(x(i+1)-x(i))^2;
end
end
