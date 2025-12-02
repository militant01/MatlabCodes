function [f,opt,k,j1,j11,t]=GSTDLCG(x,n,z)
h = cputime;
M1=0.001;

rho = 0.001;
sigma = 0.9;
j1=0;
j11=0;
[f,j1] = F(x,n,z,j1);
[g,j11]=G(x,n,z,j11);
k=0;
d=-g;
while 1
    opt=norm(g);
    if opt<=1e-6||k>2000
        break
    end
    gd=g'*d;
    [x,f,g1,s,j1,j11] = wolfe(x, d, f, gd, n,z,j1,j11,sigma,rho) ; %计算步长alpha

    y=g1-g;


    t=norm(y)^2/(s'*y);
    a1=abs(g1'*y+(1-t)*g1'*s)/(g1'*y-(norm(y)^2*g1'*s)/(s'*y));
    w=min(a1,M1);
    beta1=(w*g1'*y-g1'*s)/(d'*y);
    beta=max(beta1,0);
    delta1=-(w*g1'*s)/(y'*s);
    d=-g1+beta*d+delta1*y;
    k=k+1;
    g=g1;
end
t=cputime - h;