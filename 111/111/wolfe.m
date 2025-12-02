function [xk,f1,g1,s,j1,j11] = wolfe(x, d, f, gd, n,z,j1,j11,sigma,rho)
alpha = 1;
a = 0;
b = 10;
j=0;
[g1,j11] = G(x,n,z,j11);
maxj=100;
while j<maxj
    s = alpha * d;
    xk = x + s;
    [f1,j1] = F(xk,n,z,j1);
    if f1 <= f + rho*alpha*gd
        [g1,j11] = G(xk,n,z,j11);
        if abs(g1'*d) <= -sigma*gd
            break;
        else
            a = alpha;
            alpha = min([2*alpha, (b+alpha)/2]);
            j=j+1;
        end
    else
        b = alpha;
        alpha = (alpha+a)/2;
        j=j+1;
    end

end
