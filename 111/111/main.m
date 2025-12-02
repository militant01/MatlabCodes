clc;clear;
A=1:76;
sn=length(A);
f=zeros(1,sn);opt=zeros(1,sn);k=zeros(1,sn);
j11=zeros(1,sn);j1=zeros(1,sn);t=zeros(1,sn);
%%--------1-76高维测试函数，77-80 2维度，81-84 3维度，85-87 4维度----------
for i=1:76
    if A(i)==43 || A(i)==44 ||A(i)==45 ||A(i)==46
    n=900; 
    else
        n=1000; %各个函数的维度1000\60000\10000自行设置
    end
    z=A(i);
    if z==1
        x=0.5*ones(n,1);
        x(2:2:end)=-2;
    elseif z==2
        x=0.2*ones(n,1);
    elseif z==3
        x=-1.2*ones(n,1);
        x(2:2:end)=1;
    elseif z==4
        x=-1.2*ones(n,1);
        x(2:2:end)=1;
    elseif z==5
        x=1*ones(n,1);
        x(2:2:end)=0.8;
    elseif z==6
        x = linspace(1,n,n)';
    elseif z==7
        x=0.5*ones(n,1);
    elseif z==8
        x=1*ones(n,1);
    elseif z==9
        x=1*ones(n,1);
    elseif z==10
        x=1*ones(n,1);
    elseif z==11
        x=1*ones(n,1);
        for j=1:n
            x(i)=1/j;
        end
    elseif z==12
        x=1*ones(n,1);
    elseif z==13
        x=1*ones(n,1);
    elseif z==14
        x=2*ones(n,1);
    elseif z==15
        x=2*ones(n,1);
    elseif z==16
        x=0.1*ones(n,1);
    elseif z==17
        x=-1*ones(n,1);
    elseif z==18
        x=1*ones(n,1);
    elseif z==19
        x=1.1*ones(n,1);
    elseif z==20
        x=1*ones(n,1);
    elseif z==21
        x=3*ones(n,1);
        x(2:2:end)=0.1;
    elseif z==22
        x=3*ones(n,1);
        x(2:2:end)=0.1;
    elseif z==23
        x=3*ones(n,1);
        x(2:2:end)=0.1;
    elseif z==24
        x=0.1*ones(n,1);
    elseif z==25
        x=1.1*ones(n,1);
        x(2:2:end)=0.1;
    elseif z==26
        x=0*ones(n,1);
        x(2:2:end)=-1;
    elseif z==27
        x=0.5*ones(n,1);
    elseif z==28
        x=-3*ones(n,1);
        x(2:2:end)=-1;
    elseif z==29 
        x=0*ones(n,1);
    elseif z==30 
        x=1*ones(n,1);
    elseif z==31
        x=1*ones(n,1);
    elseif z==32
        x=1*ones(n,1);
    elseif z==33
        x=0.5*ones(n,1);
    elseif z==34
        x=1.5*ones(n,1);
    elseif z==35
        x=1*ones(n,1);
    elseif z==36
        x=1*ones(n,1);
    elseif z==37
        x=1*ones(n,1);
    elseif z==38
        x=1*ones(n,1);
    elseif z==39
        x=-1*ones(n,1);
    elseif z==40
        x=1*ones(n,1);
        x(2:2:end)=-1;
    elseif z==41
        x=3*ones(n,1);
    elseif z==42
        x=1*ones(n,1);
    elseif z==43
        x=2*ones(n,1);
    elseif z==44
        x=2*ones(n,1);
    elseif z==45
        x=2*ones(n,1);
    elseif z==46
        x=2*ones(n,1);
    elseif z==47
        x=0.5*ones(n,1);
    elseif z==48
        x=-1*ones(n,1);
    elseif z==49
        x=0.5*ones(n,1);
    elseif z==50
        x=0.5*ones(n,1);
    elseif z==51
        x=0*ones(n,1);
    elseif z==52
        x=0*ones(n,1);
        x(2:2:end)=2;
    elseif z==53
        x=1*ones(n,1);
    elseif z==54
        x=4*ones(n,1);
    elseif z==55
        x=1*ones(n,1);
    elseif z==56
        x=-1*ones(n,1);
    elseif z==57
        x=2*ones(n,1);
    elseif z==58
        x=2*ones(n,1);
    elseif z==59
        x=2*ones(n,1);
    elseif z==60
        x=1*ones(n,1);
    elseif z==61
        x=2*ones(n,1);
        x(2:2:end)=0;
    elseif z==62
        x=0.1*ones(n,1);
    elseif z==63
        x=0*ones(n,1);
    elseif z==64
        x=1.5*ones(n,1);
        x(2:2:end)=2;
    elseif z==65
        x=1*ones(n,1);
    elseif z==66
        x=1*ones(n,1);
    elseif z==67
        x=1*ones(n,1);
    elseif z==68
        x=1*ones(n,1);
    elseif z==69
        x=3*ones(n,1);
        x(2:2:end)=0.1;
    elseif z==70
        x=1*ones(n,1);
    elseif z==71
        x=1*ones(n,1);
    elseif z==72
        x=0.01*ones(n,1);
        x(2:2:end)=0.001;
    elseif z==73
        x=0.5*ones(n,1);
    elseif z==74
        x=1.5*ones(n,1);
    elseif z==75
        x=1.5*ones(n,1);
    elseif z==76
        x=1*ones(n,1);
        elseif z==77
       x = [-1.2,1]';
   elseif z==78
       x = [0.5,-2]';
   elseif z==79
       x = [1,1]';
   elseif z==80
       x = [0.3,0.4]';
   elseif z==81
       x = [-1,0,0]';
   elseif z==82
        x = [1,1,1]';
   elseif z==83
       x = [0.4,1,0]';
   elseif z==84
       x = [0,10,20]';
   elseif z==85
       x = [3,-1,0,1]';
   elseif z==86
        x = [-3,-1,-3,-1]';
   elseif z==87
       x = [0.25,0.39,0.415,0.39]';
    end
    
    
    [f(z),opt(z),k(z),j1(z),j11(z),t(z)] = NMTCG(x,n,z);   %%测试算法 
    if k(z)>=2000                        
        f(z)=nan;
        opt(z)=nan;
        k(z)=nan;
        j11(z)=nan;
        j1(z)=nan;
        t(z)=nan;
    end
    
end

a=[f',opt',k',j1',j11',t'];
sum(sum(~isnan(f)))
fid=fopen('C:\Users\lixia\Desktop\王修改论文\NMTCG.txt','wt');            %%写入文件路径

matrix=a;                                                                %input_matrix为待输出矩阵

[m,n]=size(matrix);

for i=1:1:m
    
    for j=1:1:n
        
        if j==n
            
            fprintf(fid,'%g\n',matrix(i,j));
            
        else
            
            fprintf(fid,'%g\t',matrix(i,j));
            
        end
        
    end
    
end
fclose(fid);

