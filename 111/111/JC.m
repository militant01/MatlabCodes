function [f,opt,k,j1,j11,t]=JC(x,n,z)
h = cputime;
eta = 1e-3;
rho = 0.001;
sigma = 0.9;
etao = 10;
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
    [x,f,g1,~,j1,j11] = wolfe(x, d, f, gd, n,z,j1,j11,sigma,rho);

    y=g1-g;
    dy = d'*y;
    bh = (y'*g1)/dy - norm(y)^2*(d'*g1)/dy^2;
    sita1 = bh * dy/(y'*g1);
%     sita1 = (s'*g1 - bh*dy)/(y'*g1);
    sita = 1;
    if   (sita1<etao)&&(0.25+eta <sita1)
        sita = sita1;
    end
    g=g1;
    d=-sita*g+bh*d;
    k=k+1;

end
t=cputime - h;
