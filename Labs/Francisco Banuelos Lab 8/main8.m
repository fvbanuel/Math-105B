S=0;
level=0;


h=@(x)sin(10./x)./x;
Y=Gauss1(h,1,3); % Gaussian Quadrature
D=integral(h,1,3); % Actual Value
S1=GaussAd(h,S,1,3,level,100,1e-7); % Approximation with adaptive quadrature

disp(S1);

function[G]=Gauss1(f,a,b)
% Returns the Gaussian quadrature for n=2 for the integral of f from a to b
fp=@(t)f(((b-a)*t+b+a)/2)*(b-a)/2;
G=fp(sqrt(3)/3)+fp(-sqrt(3)/3);
end

function S = GaussAd(f,S,a,b,level,N,tol)
level=level+1;

One_Gauss=Gauss1(f,a,b);
c=(a+b)/2;
Two_Gauss=Gauss1(f,a,c)+Gauss1(f,c,b);
if level>N
    T='Error: Max Depth Error Reached';
    disp(T);
else
   if abs(One_Gauss-Two_Gauss)<tol
    S=S+Two_Gauss;
%    fprintf('The sum is %s at level %d on this iteration.\n',S,level)
    disp(level);
    disp([a b]);
    else
    S=GaussAd(f,S,a,c,level,N,tol);
    S=GaussAd(f,S,c,b,level,N,tol);
   end
end

end
 