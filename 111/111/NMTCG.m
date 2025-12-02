function [f,opt,k,j1,j11,t]=NMTCG(x,n,z)
h = cputime;
mu= 2.4;
rho = 0.1;
sigma = 0.9;
T = 1e3;
j1=0;
j11=0;
[f,j1] = F(x,n,z,j1);
[g,j11] = G(x,n,z,j11);
k=0;
d=-g;
while 1
    opt=norm(g);
    if opt<=1e-6||k>2000
        break
    end
    gd=g'*d;
    [x,f,g1,s,j1,j11] = wolfe2(x, d, f, gd, n,z,j1,j11,sigma,rho);

    y=g1-g;
    ngg=norm(g1);
    nd=norm(d);
%       tt = min((s'*y)/norm(s)^2,T);
%     tt=min(norm(y)^2/(s'*y),T);
      tt = min(1 + sqrt(1+norm(y)^2/norm(s)^2),T);
    if g1'*g<0
        p = max(opt^2,nd*opt);
        beta =(g1'*y)/p-tt*(g1'*s)/p;
        delta1=(-g1'*d)/p;
    else
        p = max(mu*ngg*nd,opt^2);
        w1=ngg^2-(ngg/opt)*(g'*g1);
        beta = w1/p - tt *(g1'*s)/p;
        delta1=(-g1'*y)/p;
    end
     g=g1;
    d=-g+beta*d+delta1*y;
    k=k+1;
   
end
t=cputime - h;
