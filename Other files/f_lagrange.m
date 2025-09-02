%%%%%%%%%%%%%%%%%%           funtion of lagrange                   %%%%%%%%%%%%%%%%%%%
function Px=f_lagrange(X,Y,a)% a is a constant

Px=0;
 for k=1:length(X)
     L(k)=1;
       for j=1:length(X)
           if j~=k
               L(k)=L(k)*(a-X(j))/(X(k)-X(j));
           end
       end
       Px=Px+Y(k)*L(k);
 end
 
end
