function [P] = f_lagrange1(X,Y,x)
%Implements Lagrange Interpolation
%   X- Equally spaced points
% Y- Function values for points in X
% x- Interpolation Points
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

