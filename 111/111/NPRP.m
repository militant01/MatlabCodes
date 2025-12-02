function [f,opt,k,j1,j11,t]=NPRP(x,n,z)
u1=2.4;
rho = 0.001;
sigma = 0.9;
j1=0;
j11=0;
[f,j1] = F(x,n,z,j1);
[g,j11] = G(x,n,z,j11);
k=0;
d=-g;
h = cputime;
while 1
    opt=norm(g);
    if opt<=1e-6||k>2000
        break
    end
    gd=g'*d;
    [x,f,g1,~,j1,j11] = wolfe2(x, d, f, gd, n,z,j1,j11,sigma,rho);

    dd=norm(g1).^2-norm(g1)*g1'*g/norm(g1);
    ee=max(opt.^2,u1*norm(g1)*norm(d));
    d=-g1+(dd/ee)*d;
    k=k+1;
    g=g1;
end
t=cputime - h;
