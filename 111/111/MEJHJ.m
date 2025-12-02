function [f,opt,k,j1,j11,t]=MEJHJ(x,n,z)
h = cputime;
rho = 0.001;
sigma = 0.9;
j1=0;
j11=0;
[f,j1] = F(x,n,z,j1);
[g,j11] = G(x,n,z,j11);
k=0;
opt=norm(g);
d=-g;
tic;
while 1
    if opt<=1e-6||k>2000
        break
    end
    gd=g'*d;
    [x,f,g1,s,j1,j11] = wolfe(x, d, f, gd, n,z,j1,j11,sigma,rho);%步长alpha

    y=g1-g;
    t = norm(y)^2/(s'*y);
    opt1=norm(g1);
    if g1'*d<=0||d'*y<=opt^2
        a=max(opt^2,d'*y);
        beta=(opt1^2-max(opt1*g1'*g/opt,0))/a-t*g1'*s/a;
    else
        beta=max(g1'*y/(d'*y),0)-t*g1'*s/(d'*y);
    end
    d=-g1+beta*d;
    k=k+1;
    g=g1;
    opt = opt1;
end
t=cputime - h;