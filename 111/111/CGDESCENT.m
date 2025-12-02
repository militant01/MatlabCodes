function [f,opt,k,j1,j11,t]=CGDESCENT(x,n,z)
% count the number of iterations
h = cputime;
%% 初值设置
j11 = 0;
j1=0;
rho = 0.1;
sigma = 0.9;
eta = 0.01;
[f,j1] = F(x,n,z,j1);
[g,j11]= G(x,n,z,j11);
d =-g;
k = 0;
norm_g=norm(g);
while 1
opt=norm_g;
    if opt<1e-6||k>2000     %终止条件
        break
    end
    gd=g'*d;
    [x,f,g1,~,j1,j11] = wolfe2(x, d, f, gd, n,z,j1,j11,sigma,rho) ; %步长alpha
    
    y = g1-g;
    gy= g1'*y;
    gd1=g1'*d;
    
    yd = y'*d;
    betak_N = gy/yd-2*norm(y)^2*gd1/yd^2;
    etak = -1/(norm(d)*min(eta,norm_g));
    betak_barN = max(betak_N,etak);
    d = -g1+betak_barN*d;
    g = g1;
    k = k+1;
    norm_g=norm(g);
end
t=cputime - h;
