function [f,opt,k,j1,j11,t]=GSPRP(x,n,z)
h = cputime;
rho = 0.001;
sigma = 0.1;
p = 0.001;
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
    r = 1;
    if opt<1
        r = 3;
    end
    y=g1-g;
    zz = y + p * (opt^r)*s;
    sg1 = s'* g1;
    g1z = zz'* g1;
    dz = zz' * d;
    t = (s'*zz)/norm(s)^2;
    sitaGSPRP = max(2,(t*sg1)/g1z+dz/opt^2);
    opt1=norm(g1);
    g1d = g1'*d;
    beta=0;
    if abs(g1d)<=opt^2
        beta = g1z/opt^2;
    end
    
    d=-sitaGSPRP*g1+beta*d;

    if abs(g1z)>=1.2*opt1^2
        d = -g1;
    end
    k=k+1;
    g=g1;
    opt = opt1;
end
t=cputime - h;