function [f,j1] = F(x,n,z,j1)
%fun 函数
j1 = j1 + 1;
if z ==1  % Extended Freudenstein & Roth
    f = 0;
    for i=1:n/2
        t1=-13+x(2*i-1)+5*x(2*i)*x(2*i)-x(2*i)^3-2*x(2*i);
        t2=-29+x(2*i-1)+x(2*i)^3+x(2*i)^2-14*x(2*i);
        f = f + t1*t1 + t2*t2;  
    end
elseif z==2 % Extended Trigonometric Function
    s=n;
    temp=zeros(n,1);
    for i=1:n
        s = s - cos(x(i));
    end
    for i=1:n
        temp(i) = s + i*(1-cos(x(i))) - sin(x(i));
    end
    f = 0;
    for i=1:n
        f = f + temp(i)^2;
    end
elseif z==3 % Extended Rosenbrock function
    c=100;
    f=0;
    for i=1:n/2
        f = f + c*(x(2*i)-x(2*i-1)^2)^2 + (1-x(2*i-1))^2;
    end
elseif z==4 % Extended White & Holst function
    c=100;
    f=0;
    for i=1:n/2
        f = f + c*(x(2*i)-x(2*i-1)^3)^2 + (1-x(2*i-1))^2;
    end
elseif z==5 %Extended Beale Function  BEALE (CUTE)
    f=0;
    j=1;
    for i=1:n/2
        t1=1.5-x(2*i-1)+x(2*i-1)*x(2*i);
        t2=2.25 -x(2*i-1)+x(2*i-1)*x(2*i)*x(2*i);
        t3=2.625-x(2*i-1)+x(2*i-1)*x(2*i)*x(2*i)*x(2*i);
        f = f + t1*t1 + t2*t2 + t3*t3;
        j=j+2;
    end
elseif z==6 % Extended Penalty Function  U52 (MatrixRom)
    temp1=0;
    for i=1:n
        temp1 = temp1 + x(i)^2;
    end
    f = (temp1 - 0.25)^2;
    for i=1:n-1
        f = f + (x(i)-1)^2;
    end
elseif z==7 %Perturbed Quadratic function
    temp1=0;
    for i=1:n
        temp1=temp1 + x(i);
    end
    f = temp1*temp1/100;
    for i=1:n
        f = f + i*x(i)^2 ;
    end
elseif z==8 % Raydan 1 Function
    f=0;
    for i=1:n
        f = f +i* (exp(x(i))-x(i)) / 10;
    end
elseif z==9 % Raydan 2 Function
    f=0;
    for i=1:n
        f = f + exp(x(i)) - x(i);
    end
elseif z==10 % Diagonal1 Function
    f=0;
    for  i=1:n
        f = f + exp(x(i)) - x(i)*i;
    end
elseif z==11 % Diagonal2 Function
    f=0;
    for i=1:n
        f = f + exp(x(i)) - x(i)/i;
    end
elseif z==12 % Diagonal3 Function
    f=0;
    for i=1:n
        f = f + exp(x(i)) - i*sin(x(i));
    end
elseif z==13 % Hager Function
    f=0;
    for i=1:n
        f = f + exp(x(i)) - x(i)*sqrt(i);
    end
elseif z==14 % Generalized Tridiagonal-1 Function
    f=0;
    u=zeros(n,1);
    v=zeros(n,1);
    for i=1:n-1
        u(i) = x(i) + x(i+1) - 3;
        v(i) = x(i) - x(i+1) + 1;
    end
    for i=1:n-1
        f = f + u(i)^2 + v(i)^4;
    end
elseif z==15 %    Extended Tridiagonal-1 Function
    f=0;
    u=zeros(n,1);
    v=zeros(n,1);
    for i=1:n/2
        u(i) = x(2*i-1) + x(2*i) - 3;
        v(i) = x(2*i-1) - x(2*i) + 1;
    end
    for i=1:n/2
        f = f + u(i)^2 + v(i)^4;
    end
elseif z==16 %   Extended Three Exponential Terms
    f=0;
    j=1;
    for i=1:n/2
        t1=x(j) + 3*x(j+1) - 0.1;
        t2=x(j) - 3*x(j+1) - 0.1;
        t3=-x(j) - 0.1;
        f = f + exp(t1) + exp(t2) + exp(t3);
    end
elseif z==17 %   Generalized Tridiagonal-2
    f = 0;
    u=zeros(n,1);
    v=zeros(n,1);
    u(1) = 5*x(1)-3*x(1)^2-x(1)^3-3*x(2)+1;
    for i=2:n-1
        u(i)=5*x(i)-3*x(i)^2-x(i)^3-x(i-1)-3*x(i+1)+1;
    end
    u(n)=5*x(n)-3*x(n)^2-x(n)^3-x(n-1)+1;
    for i=1:n
        f = f + u(i)^2;
        v(i) = 5 -6*x(i) -3*x(i)^2;
    end
elseif z==18 % Diagonal4 Function
    c=100;
    f=0;
    for i=1:n/2
        f = f + (x(2*i-1)^2 + c*x(2*i)^2)/2;
    end
elseif z==19 % Diagonal5 Function  (MatrixRom)
    f = 0;
    for i=1:n
        f = f + log( exp(x(i)) + exp(-x(i)) );
    end
elseif z==20 % Extended Himmelblau Function
    f=0;
    for i=1:n/2
        u1 = x(2*i-1)^2 + x(2*i) - 11;
        v1 = x(2*i-1)+ x(2*i)^2 - 7;
        f = f + u1*u1 + v1*v1;
    end
elseif z==21 % Generalized PSC1 Function
    f=0;
    for i=1:n-1
        f=f+(x(i)^2 +x(i+1)^2 +x(i)*x(i+1))^2 +(sin(x(i)))^2 +(cos(x(i+1)))^2;
    end
elseif z==22 % Extended PSC1 Function
    f = 0;
    for i=1:n/2
        f = f+(x(2*i-1)^2 +x(2*i)^2 +x(2*i-1)*x(2*i))^2 + (sin(x(2*i-1)))^2 + (cos(x(2*i)))^2;
    end
elseif z==23 %  Extended Powell
    f=0;
    for  i=1:n/4
        t1= x(4*i-3) + 10*x(4*i-2);
        t2= x(4*i-1) - x(4*i);
        t3= x(4*i-2) - 2*x(4*i-1);
        t4= x(4*i-3) - x(4*i);
        f = f + t1*t1 + 5*t2*t2 + t3^4 + 10*t4^4;
    end
elseif z==24 % Extended Block Diagonal BD1 Function
    f = 0;
    for i=1:n/2
        t1 = x(2*i-1)^2 + x(2*i)^2 - 2;
        t2 = exp(x(2*i-1)) - x(2*i);
        f = f + t1*t1 + t2*t2;
    end
elseif z==25 % Extended Maratos Function
    c=100;
    f=0;
    for  i=1:n/2
        t1 = x(2*i-1)^2 + x(2*i)^2 - 1;
        f = f + (x(2*i-1) + c*t1*t1);
    end
elseif z==26 % Extended Cliff  CLIFF (CUTE)
    f=0;
    for i=1:n/2
        temp1=(x(2*i-1)-3)/100;
        f = f+temp1*temp1-(x(2*i-1)-x(2*i))+exp(20*(x(2*i-1)-x(2*i)));
    end
elseif z==27 % Quadratic Diagonal Perturbed Function
    temp1 = 0;
    for i=1:n
        temp1 = temp1 + x(i);
    end
    f = temp1*temp1;
    for i=1:n
        f = f + (i/100) * x(i)^2;
    end
elseif z==28 % Extended Wood Function
    f=0;
    for i=1:n/4
        f=f+100*(x(4*i-3)^2-x(4*i-2))^2 +(x(4*i-3)-1)*2+90*(x(4*i-1)^2-x(4*i))^2+(1-x(4*i-1))^2+10.1*(x(4*i-2)-1)^2+10.1*(x(4*i)-1)^2+19.8*(x(4*i-2)-1)*(x(4*i)-1);
    end
elseif z==29 %  Extended Hiebert Function
    c1=10;
    c2=500;
    f=0;
    for i=1:n/2
        f = f + (x(2*i-1)-c1)^2 + (x(2*i-1)*x(2*i)-c2)^2;
    end
elseif z==30 % Quadratic Function QF1
    f = 0;
    for i=1:n
        f = f + i*x(i)*x(i);
    end
elseif z==31 %Extended Quadratic Penalty QP1 Function
    t1=0;
    for i=1:n
        t1 = t1 + x(i)*x(i);
    end
    f = 0;
    for i=1:n-1
        f = f + (x(i)*x(i) - 2)^2;
    end
elseif z==32 % Extended Quadratic Penalty QP2 Function
    t1=0;
    for i=1:n
        t1 = t1 + x(i)*x(i);
    end
    t1 = t1 - 100;
    f = 0;
    for i=1:n-1
        f = f + (x(i)*x(i) - sin(x(i)))^2;
        f = f + t1*t1;
    end
elseif z==33 % A Quadratic Function QF2
    f=0;
    for i=1:n
        f = f + i*(x(i)^2 - 1)^2;
    end
    f = f/2.d0;
    f = f - x(n);
elseif z==34 % Extended EP1 Function
    f=0;
    for i=1:n/2
        t1=exp(x(2*i-1)-x(2*i)) - 5;
        t2=x(2*i-1)-x(2*i);
        t3=x(2*i-1)-x(2*i)-11;
        f = f + t1*t1 + (t2*t2)*(t3*t3);
    end
elseif z==35 % Extended Tridiagonal-2 Function
    c=0.1;
    f=0;
    for i=1:n-1
        f = f + (x(i)*x(i+1)-1)^2 + c*(x(i)+1)*(x(i+1)+1);
    end
elseif z==36 % BDQRTIC (CUTE)
    n4=n-4;
    f=0;
    temp=zeros(n,1);
    for i=1:n4
        temp(i)=x(i)^2 + 2*x(i+1)^2+3*x(i+2)^2+4*x(i+3)^2 + 5*x(n)^2;
    end
    for i=1:n4
        f = f + (-4*x(i)+3)^2 + temp(i)^2;
    end
elseif z==37 %  TRIDIA  (CUTE)
    alpha=2;
    beta=1;
    gamma=1;
    delta=1;
    f=gamma*(delta*x(1)-1.d0)^2;
    for i=2:n
        f = f +i*(alpha*x(i)-beta*x(i-1))^2;
    end
elseif z==38 % ARWHEAD  (CUTE)
    f=0;
    for i=1:n-1
        f = f + (-4.d0*x(i)+3.d0) + (x(i)^2+x(n)^2)^2;
    end
elseif z==39 % NONDIA (Shanno-78)  (CUTE)
    c=100;
    f=(x(1)-1)^2 + c*(x(1)-x(1)^2)^2;
    for i=2:n
        f = f + c*(x(1)-x(i)^2)^2;
    end
elseif z==40 % NONDQUAR  (CUTE)
    f=(x(1)-x(2))^2 +(x(n-1)+x(n))^2;
    for i=1:n-2
        f = f + (x(i)+x(i+1)+x(n))^4;
    end
elseif z==41 % DQDRTIC
    c=100;
    d=100;
    f=0;
    for i=1:n-2
        f = f + (x(i)^2 + c*x(i+1)^2 + d*x(i+2)^2);
    end
elseif z==42 % EG2 (CUTE)

    f=0.5*sin(x(n)*x(n));
    for i=1:n-1
        f = f + sin(x(1)+x(i)*x(i)-1);
    end
elseif z==43 % DIXMAANA (CUTE)
    alpha = 1;
    beta  = 0;
    gamma = 0.125;
    delta = 0.125;
    k1 = 0;
    k2 = 0;
    k3 = 0;
    k4 = 0;
    m = n/3;
    f = 1;
    for i=1:n
        f = f + alpha * x(i)*x(i)* ((i/n)^k1);
    end
    for i=1:n-1
        f = f + beta*x(i)*x(i)*((x(i+1)+x(i+1)*x(i+1))^2)*((i/n)^k2);
    end
    for i=1:2*m
        f = f + gamma * x(i)*x(i) * (x(i+m)^4) *( (i/n)^k3);
    end
    for i=1:m
        f = f + delta * x(i) * x(i+2*m) * ((i/n)^k4);
    end
elseif z==44 % DIXMAANB (CUTE)
    alpha = 1;
    beta  = 0.0625;
    gamma = 0.0625;
    delta = 0.0625;
    k1 = 0;
    k2 = 0;
    k3 = 0;
    k4 = 0;
    m = n/3;
    f = 1;
    for i=1:n
        f = f + alpha * x(i)*x(i)* ((i/n)^k1);
    end
    for i=1:n-1
        f = f + beta*x(i)*x(i)*((x(i+1)+x(i+1)*x(i+1))^2)*((i/n)^k2);
    end
    for i=1:2*m
        f = f + gamma * x(i)*x(i) * (x(i+m)^4)*((i/n)^k3);
    end
    for i=1:m
        f = f + delta * x(i) * x(i+2*m) * ((i/n)^k4);
    end
elseif z==45 % DIXMAANC  (CUTE)
    alpha = 1;
    beta  = 0.125;
    gamma = 0.125;
    delta = 0.125;
    k1 = 0;
    k2 = 0;
    k3 = 0;
    k4 = 0;
    m = n/3;
    f = 1;
    for i=1:n
        f = f + alpha * x(i)*x(i)* ((i/n)^k1);
    end
    for i=1:n-1
        f = f + beta*x(i)*x(i)*((x(i+1)+x(i+1)*x(i+1))^2)*((i/n)^k2);
    end
    for i=1:2*m
        f = f + gamma * x(i)*x(i) * (x(i+m)^4)* ((i/n)^k3);
    end
    for i=1:m
        f = f + delta * x(i) * x(i+2*m) * ((i/n)^k4);
    end
elseif z==46 %  DIXMAANE  (CUTE)
    alpha = 1;
    beta  = 0;
    gamma = 0.125;
    delta = 0.125;
    k1 = 1;
    k2 = 0;
    k3 = 0;
    k4 = 1;
    m = n/3;
    f = 1;
    for i=1:n
        f = f + alpha * x(i)*x(i)* ((i/n)^k1);
    end
    for i=1:n-1
        f = f + beta*x(i)*x(i)*((x(i+1)+x(i+1)*x(i+1))^2)*((i/n)^k2);
    end
    for i=1:2*m
        f = f + gamma * x(i)*x(i) * (x(i+m)^4)*((i/n)^k3);
    end
    for i=1:m
        f = f + delta * x(i) * x(i+2*m)*((i/n)^k4);
    end
elseif z==47 % Partial Perturbed Quadratic
    temp=zeros(n,1);
    temp(1) = x(1) + x(2);
    for i=2:n-1
        temp(i) = temp(i-1) + x(i+1);
    end
    f=x(1)*x(1);
    for i=2:n
        f = f + i*x(i)*x(i) + temp(i-1)*temp(i-1)/100;
    end
elseif z==48 % Broyden Tridiagonal
    temp=zeros(n,1);
    temp(1) = 3*x(1) - 2*x(1)*x(1);
    for i=2:n-1
        temp(i) = 3*x(i)-2*x(i)*x(i)-x(i-1)-2*x(i+1)+1;
    end
    temp(n) = 3*x(n)-2*x(n)*x(n)-x(n-1)+1;
    f = 0;
    for i=1:n
        f = f + temp(i)*temp(i);
    end
elseif z==49 % Almost Perturbed Quadratic
    f = 0.01*(x(1)+x(n))^2;
    for i=1:n
        f = f +i*x(i)*x(i);
    end
elseif z==50 % Tridiagonal Perturbed Quadratic
    temp=zeros(n,1);
    for i=1:n-2
        temp(i) = x(i) + x(i+1) + x(i+2);
    end
    f = x(1)*x(1);
    for i=2:n-1
        f = f + (i)*x(i)*x(i) + temp(i-1)^2;
    end
elseif z==51 % EDENSCH Function  (CUTE)
    f = 16;
    for i=1:n-1
        f = f + (x(i)-2.d0)^4 +(x(i)*x(i+1)-2*x(i+1))^2 + (x(i+1)+1)^2;
    end
elseif z==52 %  HIMMELBHA
    f=0;
    for i=1:n/2
        f=f+(-3*x(2*i-1)-2*x(2*i)+2+x(2*i-1)^3+x(2*i)^3)* (exp(-x(2*i-1)-x(2*i)));
    end
elseif z==53 % STAIRCASE S1
    f=0;
    for i=1:n-1
        f = f + (x(i)+x(i+1)-(i))^2;
    end
elseif z==54 %   LIARWHD (CUTE)
    f=0;
    for i=1:n
        f = f + 4*(x(i)*x(i) - x(1))^2 + (x(i)-1)^2;
    end
elseif z==55 % DIAGONAL 6
    f = 0;
    for i=1:n
        f = f + exp(x(i)) - (1+x(i));
    end
elseif z==56 % DIXON3DQ  (CUTE)
    f=(x(1)-2)^2;
    for i=1:n-1
        f = f + (x(i)-x(i+1))^2;
    end
    f = f + (x(n)-1)^2;
elseif z==57 %  ENGVAL1 (CUTE)
    t=zeros(n,1);
    for i=1:n-1
        t(i) = x(i)*x(i) + x(i+1)*x(i+1);
    end
    f = 0;
    for i=1:n-1
        f = f + t(i)*t(i) + (-4*x(i) + 3);
    end
elseif z==58 %  DENSCHNA (CUTE)
    f =0;
    for i=1:n/2
        f = f + x(2*i-1)^4 + (x(2*i-1)+x(2*i))^2 +(-1+exp(x(2*i)))^2;
    end
elseif z==59 %  DENSCHNC  (CUTE)
    f=0;
    for i=1:n/2
        f = f + (-2+x(2*i-1)^2+x(2*i)^2)^2 +(-2+exp(x(2*i-1)-1)+x(2*i)^3)^2;
    end
elseif z==60 % DENSCHNB  (CUTE)
    f=0;
    for i=1:n/2
        f = f + (x(2*i-1)-2)^2 +((x(2*i-1)-2)^2)*(x(2*i)^2) + (x(2*i)+1)^2;
    end
elseif z==61 %   DENSCHNF  (CUTE)
    f=0;
    for i=1:n/2
        f=f+(2*(x(2*i-1)+x(2*i))^2+(x(2*i-1)-x(2*i))^2-8)^2+(5*x(2*i-1)^2+(x(2*i)-3)^2-9)^2;
    end
elseif z==62 %  SINQUAD (CUTE)
    f=(x(1)-1)^4 + (x(n)^2-x(1)^2)^2;
    t=zeros(n,1);
    for i=1:n-2
        t(i) = sin(x(i+1)-x(n)) - x(1)^2 + x(i+1)^2;
        f = f + t(i)*t(i);
    end
elseif z==63 % BIGGSB1 (CUTE)
    f=(x(1)-1)^2 + (1-x(n))^2;
    for i=2:n
        f = f + (x(i)-x(i-1))^2;
    end
elseif z==64 %  Extended Block-Diagonal BD2
    f=0;
    for i=1:n/2
        f = f + (x(2*i-1)^2 + x(2*i)^2 - 2)^2 + (exp(x(2*i-1)-1) + x(2*i)^3 - 2)^2;
    end
elseif z==65 % Generalized quartic GQ1 function
    f=0;
    for i=1:n-1
        f = f + x(i)*x(i) + (x(i+1)+x(i)*x(i))^2;
    end
elseif z==66 %   Diagonal 7
    f=0;
    for i=1:n
        f = f + exp(x(i)) - 2*x(i) - x(i)*x(i);
    end
elseif z==67 % Diagonal 8
    f=0;
    for i=1:n
        f = f + x(i)*exp(x(i)) - 2*x(i) - x(i)*x(i);
    end
elseif z==68 %  Full Hessian
    sum=0;
    for i=1:n
        sum = sum + x(i);
    end
    f = sum*sum;
    for i=1:n
        f = f + x(i)*exp(x(i)) - 2*x(i) - x(i)*x(i);
    end
elseif z==69 %    SINCOS
    f=0;
    for i=1:n/2
        f = f + (x(2*i-1)^2 + x(2*i)^2 + x(2*i-1)*x(2*i))^2 +(sin(x(2*i-1)))^2 + (cos(x(2*i)))^2 ;
    end
elseif z==70 % Generalized quartic GQ2 function
    f= (x(1)*x(1)-1)^2;
    for i=2:n
        f = f + (x(i)*x(i) - x(i-1) - 2)^2;
    end
elseif z==71 % EXTROSNB (CUTE)
    f = (x(1)-1)^2;
    for i=2:n
        f = f + 100*(x(i)-x(i-1)^2)^2;
    end
elseif z==72 %  ARGLINB (CUTE)
    m=2;
    f=0;
    u=zeros(n,1);
    for i=1:m
        u(i)=0;
        for j=1:n
            u(i) = u(i) + i*j*x(j);
        end
        f = f + (u(i)-1)^2;
    end
elseif z==73 % FLETCHCR (CUTE)
    f=0;
    for i=1:n-1
        f = f + 100*(x(i+1)-x(i)+1-x(i)*x(i))^2;
    end
elseif z==74 % HIMMELBG (CUTE)
    f=0;
    for i=1:n/2
        f = f + (2*x(2*i-1)^2+3*x(2*i)^2)*(exp(-x(2*i-1)-x(2*i)));
    end
elseif z==75 %   HIMMELBH (CUTE)
    f=0;
    for i=1:n/2
        f=f+(-3*x(2*i-1)-2*x(2*i)+2+x(2*i-1)^3 + x(2*i)^2);
    end
elseif z==76 % DIAGONAL 9 (experiments)
    f=0;
    for i=1:n
        f = f + (x(i)-(i))^2;
    end
elseif z==77 % Rose 只能n=2
    fvec = [  10*(x(2)-x(1)^2)
        1-x(1)  ];
    f = fvec' * fvec;
elseif z==78 %  %froth 只能n=2
    fvec = [ -13+x(1)+((5-x(2))*x(2)-2)*x(2)
        -29+x(1)+((x(2)+1)*x(2)-14)*x(2) ];
    f = fvec' * fvec;
elseif z==79 %  %%beale 只能n=2
    fvec = [  1.5-x(1)*(1-x(2))
        2.25-x(1)*(1-x(2)^2)
        2.625-x(1)*(1-x(2)^3)  ];
    f = fvec' * fvec;
elseif z==80 %  %%jensam m>=n 只能n=2
    m=3;
    for i=1:m
        fvec(i) =  (2+2*i-(exp(i*x(1))+exp(i*x(2)))) ;
    end
    fvec=fvec';
    f = fvec' * fvec;
elseif z==81 %  %%helix 只能n=3
    if x(1) > 0
        fvec(1)  =  10*(x(3)-10*((1/(2*pi))*atan(x(2)/x(1))));
    elseif x(1) < 0
        fvec(1)  =  10*(x(3)-10*((1/(2*pi))*atan(x(2)/x(1))+.5));
    end
    fvec(2)  = 10*((x(1)^2+x(2)^2)^.5-1);
    fvec(3)  = x(3);
    fvec=fvec';
    f = fvec' * fvec;
elseif z==82 %bard n=3，m=15
    m=15;
    y    = [.14  .18  .22  .25  .29  .32  .35  .39  .37  .58
        .73  .96  1.34 2.10 4.39   0    0    0    0    0 ]' ;
    for i = 1:m
        u(i) = i;
        v(i) = 16 - i;
        w(i) = min(u(i),v(i));
        fvec(i) = y(i)-(x(1)+(u(i)/(v(i)*x(2)+w(i)*x(3))));
    end
    fvec=fvec';
    f = fvec' * fvec;
elseif z==83   %gauss n=3
    m=15;
    y    = [.0009  .0044  .0175  .0540  .1295  .2420  .3521  .3989
        .3521  .2420  .1295  .0540  .0175  .0044  .0009   0   ]' ;
    for i = 1:m

        t(i) = (8 - i)/2;
        fvec(i) =  x(1)*exp((-x(2)*((t(i)-x(3))^2))/2)-y(i) ;
    end
    fvec=fvec';
    f = fvec' * fvec;
elseif z==84  %%box n=3；
    m=1;
    for i = 1:m
        t(i) = .1*i;
        fvec(i) =  exp(-t(i)*x(1))-exp(-t(i)*x(2))-x(3)*(exp(-t(i))-exp(-10*t(i)));
    end
    fvec=fvec';
    f = fvec' * fvec;
elseif z==85 %sing   n=4;
    m=4;
    y  = [.1957  .1947  .1735  .1600  .0844  .0627
        .0456  .0342  .0323  .0235  .0246      0]' ;
    u  = [4.0000  2.0000  1.0000  0.5000  0.2500  0.1670
        0.1250  0.1000  0.0833  0.0714  0.0625       0]' ;
    for i = 1:m
        c1 = u(i)^2 + u(i)*x(2);
        c2 = (u(i)^2 + u(i)*x(3) +x(4));
        fvec(i) =  y(i)-(x(1)*c1)/c2;
    end
    fvec=fvec';
    f = fvec' * fvec;
elseif z==86 %wood n=4;
    fvec =   [  10*(x(2)-x(1)^2)
        1-x(1)
        sqrt(90)*(x(4)-x(3)^2)
        1-x(3)
        sqrt(10)*(x(2)+x(4)-2)
        (1/sqrt(10))*(x(2)-x(4))  ];
    f = fvec' * fvec;
elseif z==87  %kowosb n=4;m=11;
    y     = [.1957  .1947  .1735  .1600  .0844  .0627
        .0456  .0342  .0323  .0235  .0246      0]' ;
    u     = [4.0000  2.0000  1.0000  0.5000  0.2500  0.1670
        0.1250  0.1000  0.0833  0.0714  0.0625       0]' ;
    m=1;
    for i = 1:m
        c1 = u(i)^2 + u(i)*x(2);
        c2 = (u(i)^2 + u(i)*x(3) +x(4));
        fvec(i) =  y(i)-(x(1)*c1)/c2;
    end
    fvec=fvec';
    f = fvec' * fvec;
end
end
