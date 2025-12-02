function [g,j11] = G(x,n,z,j11)
%gfun hanshu
j11 = j11 + 1;
if z ==1  % Extended Freudenstein & Roth   
    j=1;
    g=zeros(n,1);
    for i=1:n/2
        t1=-13+x(2*i-1)+5*x(2*i)*x(2*i)-x(2*i)^3-2*x(2*i);
        t2=-29+x(2*i-1)+x(2*i)^3+x(2*i)^2-14*x(2*i);        
        g(j) =2*(t1+t2);
        g(j+1)=2*t1*(10*x(2*i)-3*x(2*i)*x(2*i)-2) +2*t2*(3*x(2*i)*x(2*i)+2*x(2*i)-14);
        j=j+2 ;
    end
elseif z ==2 % Extended Trigonometric Function
    s=0; 
    %j=1;
    temp=zeros(n,1);
    g=zeros(n,1);
     for i=1:n
        temp(i) = s + i*(1-cos(x(i))) - sin(x(i));
      end 
    for i=1:n
        g(i) = 2*s*sin(x(i)) + 2*temp(i)*(i*sin(x(i))-cos(x(i)));  
    end  
elseif z ==3  % Extended Rosenbrock function 
    c=100;
    j=1;
    g=zeros(n,1);
    for i=1:n/2
        g(j)= -4*c*x(2*i-1)*(x(2*i)-x(2*i-1)^2) - 2*(1-x(2*i-1));
        g(j+1) =2*c*(x(2*i)-x(2*i-1)^2);
        j = j + 2;
    end 
elseif z ==4  % Extended White & Holst function  
    c=100;
    j=1;
    g=zeros(n,1);
   for i=1:n/2
        g(j) = -6*c*x(2*i-1)*x(2*i-1)*(x(2*i)-x(2*i-1)^3) -2*(1-x(2*i-1));
        g(j+1) = 2*c*(x(2*i)-x(2*i-1)^3);
        j = j + 2;
   end 
elseif z==5 % Extended Beale Function  BEALE (CUTE)
       j=1;   
       g=zeros(n,1);
      for i=1:n/2 
        t1=1.5-x(2*i-1)+x(2*i-1)*x(2*i);
        t2=2.25 -x(2*i-1)+x(2*i-1)*x(2*i)*x(2*i);
        t3=2.625-x(2*i-1)+x(2*i-1)*x(2*i)*x(2*i)*x(2*i);   
        g(j) =2*t1*(-1+x(2*i))+2*t2*(-1+x(2*i)^2) +2*t3*(-1+x(2*i)^3);   
        g(j+1)=2*t1*x(2*i-1)+2*t2*2*x(2*i-1)*x(2*i)+2*t3*3*x(2*i-1)*x(2*i)*x(2*i);   
        j=j+2;
      end
elseif z==6 % Extended Penalty Function  U52 (MatrixRom)
    %j=1;
    temp1=0;
    g=zeros(n,1);
    for i=1:n
        temp1=temp1 + x(i)^2;
    end 
    for i=1:n-1
        g(i) = 2*(x(i)-1) + 4*x(i)*(temp1-0.25);
    end                                               
      g(n) = 4*x(n)*(temp1-0.25);
elseif z==7 % Perturbed Quadratic function
      g=zeros(n,1);
      temp1 = 0;
      for i=1:n
        temp1 = temp1 + x(i);
      end
    for i=1:n
        g(i) = i * 2 * x(i) + temp1/50;
    end  
elseif z==8 % Raydan 1 Function
    g=zeros(n,1);
    for i=1:n
        g(i) =i * (exp(x(i)) - 1) / 10;     
    end            
elseif z==9 % Raydan 2 Function
    g=zeros(n,1);
    for i=1:n
        g(i) = exp(x(i)) - 1;
    end
elseif z==10 % Diagonal1 Function
   g=zeros(n,1);
    for i=1:n
        g(i) = exp(x(i)) - i;
    end
elseif z==11 % Diagonal2 Function
      g=zeros(n,1);
    for i=1:n
        g(i) = exp(x(i)) - 1/i;
    end
elseif z==12 % Diagonal3 Function
       g=zeros(n,1);
    for i=1:n
        g(i) = exp(x(i)) - i*cos(x(i));
    end
elseif z==13 % Hager Function
     g=zeros(n,1);
    for i=1:n
        g(i) = exp(x(i)) - sqrt(i);
    end
elseif z==14 % Generalized Tridiagonal-1 Function
      g=zeros(n,1);
      u=zeros(n,1);
      v=zeros(n,1);
      for i=1:n-1
        u(i) = x(i) + x(i+1) - 3;
        v(i) = x(i) - x(i+1) + 1;
      end
    g(1) = 2*u(1) + 4*v(1)^3;
      for i=2:n-1
        g(i) = 2*u(i-1) - 4*v(i-1)^3 + 2*u(i) + 4*v(i)^3;
      end
      g(n) = 2*u(n-1) - 4*v(n-1)^3;
elseif z==15 % Extended Tridiagonal-1 Function
       j=1;
       g=zeros(n,1);
       u=zeros(n,1);
       v=zeros(n,1);
      for i=1:n/2
        u(i) = x(2*i-1) + x(2*i) - 3;
        v(i) = x(2*i-1) - x(2*i) + 1;
      end
      for i=1:n/2
        g(j)   = 2*u(i) + 4*v(i)^3;
        g(j+1) = 2*u(i) - 4*v(i)^3;
        j=j+2;
      end
elseif z==16 %  Extended Three Exponential Terms
       j=1;
       g=zeros(n,1);
       t1=x(j) + 3*x(j+1) - 0.1;
       t2=x(j) - 3*x(j+1) - 0.1;
       t3=-x(j) - 0.1;
    for i=1:n/2
      g(j) = exp(t1) + exp(t2) - exp(t3);
      g(j+1) = 3*exp(t1) - 3*exp(t2);     
      j=j+2;
    end 
elseif z==17 % Generalized Tridiagonal-2  
       u=zeros(n,1);
       v=zeros(n,1);
      u(1) = 5*x(1)-3*x(1)^2-x(1)^3-3*x(2)+1;
      for i=2:n-1
        u(i)=5*x(i)-3*x(i)^2-x(i)^3-x(i-1)-3*x(i+1)+1;
      end            
      u(n)=5*x(n)-3*x(n)^2-x(n)^3-x(n-1)+1;        
      for i=1:n   
        v(i) = 5 -6*x(i) -3*x(i)^2;
      end
      g=zeros(n,1);
      g(1) = 2*u(1)*v(1) - 2*u(2);
      for i=2:n-1
        g(i) = -6*u(i-1) + 2*u(i)*v(i) -2*u(i+1);
      end
      g(n) = -6*u(n-1) + 2*u(n)*v(n); 
elseif z==18 % Diagonal4 Function 
       c=100;
       j=1;
       g=zeros(n,1);
      for i=1:n/2
        g(j) = x(2*i-1);
        g(j+1) = c*x(2*i);
        j=j+2;
      end
elseif z==19 % Diagonal5 Function  (MatrixRom)
    g=zeros(n,1);
    for i=1:n
        g(i) = (exp(x(i)) - exp(-x(i)))/(exp(x(i)) + exp(-x(i)));
    end 
elseif z==20 %  Extended Himmelblau Function
      g=zeros(n,1);
      j=1;
     for i=1:n/2
        u1 = x(2*i-1)^2 + x(2*i) - 11;
        v1 = x(2*i-1)+ x(2*i)^2 - 7;
        g(j)=4*u1*x(2*i-1) + 2*v1;
        g(j+1)=2*u1+ 4*v1*x(2*i);
        j=j+2;
     end
elseif z==21 %   Generalized PSC1 Function
       g=zeros(n,1);
      g(1)= 2*(x(1)^2+x(2)^2+x(1)*x(2))*(2*x(1)+x(2))+2*sin(x(1))*cos(x(1));
      for i=2:n-1
      g(i)=2*(x(i-1)^2+x(i)^2+x(i-1)*x(i))*(2*x(i)+x(i-1))+2*(x(i)^2+x(i+1)^2+x(i)*x(i+1))*(2*x(i)+x(i+1));
      end
      g(n) =2*(x(n-1)^2+x(n)^2+x(n-1)*x(n))*(2*x(n)+x(n-1))-2*cos(x(n)) * sin(x(n));
elseif z==22 % Extended PSC1 Function
       j=1;
       g=zeros(n,1);
      for i=1:n/2
      g(j)=2*(x(2*i-1)^2+x(2*i)^2+x(2*i-1)*x(2*i))+(2*x(2*i-1)+x(2*i))+2*(sin(x(2*i-1)))*(cos(x(2*i-1)));
      g(j+1)=2*(x(2*i-1)^2+x(2*i)^2+x(2*i-1)*x(2*i))+(2*x(2*i)+x(2*i-1))-2*(cos(x(2*i)))*(sin(x(2*i)));
      j=j+2;
      end
elseif z==23 % Extended Powell 
       g=zeros(n,1);
       j=1;
    for  i=1:n/4  
       t1= x(4*i-3) + 10*x(4*i-2);
       t2= x(4*i-1) - x(4*i);
       t3= x(4*i-2) - 2*x(4*i-1);
       t4= x(4*i-3) - x(4*i);
       g(j)=2*t1+40*t4^3;
       g(j+1)=20*t1+4*t3^3;
       g(j+2)=10*t2-8*t3^3;
       g(j+3)=-10*t2-40*t4^3;
       j=j+4; 
    end
elseif z==24 % Extended Block Diagonal BD1 Function 
       g=zeros(n,1);
       j=1;
      for i=1:n/2
        t1 = x(2*i-1)^2 + x(2*i)^2 - 2;
        t2 = exp(x(2*i-1)) - x(2*i);
        g(j)=4*t1*x(2*i-1) + 2*t2*exp(x(2*i-1)-1);
        g(j+1)=4*t1*x(2*i)-2*t2;
        j=j+2;
      end 
elseif z==25 % Extended Maratos Function 
       c=100;
       j=1;
       g=zeros(n,1);
      for  i=1:n/2
       t1 = x(2*i-1)^2 + x(2*i)^2 - 1;
       g(j)=1 + 4 * c * t1 * x(2*i-1);
       g(j+1)=4 * c * t1 * x(2*i);
       j=j+2;
      end
elseif z==26  % Extended Cliff  CLIFF (CUTE) 
       j=1;
       g=zeros(n,1);
      for i=1:n/2
      temp1=(x(2*i-1)-3)/100;
      g(j)=temp1/50-1 + 20*exp(20*(x(2*i-1)-x(2*i)));
      g(j+1) =1-20*exp(20*(x(2*i-1)-x(2*i)));
       j=j+2;
      end
elseif z==27 % Quadratic Diagonal Perturbed Function
       temp1 = 0;
      g=zeros(n,1);
       for i=1:n
       temp1 = temp1 + x(i);
      end 
      for i=1:n
        g(i) = i* x(i) / 50+ 2*temp1;    
      end
elseif z==28 % Extended Wood Function
    g=zeros(n,1);
    j=1;
     for i=1:n/4
    g(j)= 400*(x(4*i-3)^2-x(4*i-2))*x(4*i-3)+ 2*(x(4*i-3)-1);
    g(j+1)=-200*(x(4*i-3)^2-x(4*i-2))+ 20.2*(x(4*i-2)-1)+19.8*(x(4*i)-1);
    g(j+2)=360*(x(4*i-1)^2-x(4*i))*x(4*i-1)-2*(1-x(4*i-1));   
    g(j+3) =-180*(x(4*i-1)^2-x(4*i))+ 20.2*(x(4*i)-1)+ 19.8*(x(4*i-2)-1);
    j=j+4;
     end
elseif z==29 %  Extended Hiebert Function
      c1=10;
      c2=500;
      j=1;
      g=zeros(n,1);
      for i=1:n/2
      g(j)=2*(x(2*i-1)-c1)+ 2*(x(2*i-1)*x(2*i)-c2)*x(2*i);       
      g(j+1)=2*(x(2*i-1)*x(2*i)-c2)*x(2*i-1);
      j=j+2;
      end
elseif z==30 % Quadratic Function QF1
      g=zeros(n,1);
      for i=1:n
      g(i)=i* x(i);
      end
      g(n) = g(n) - 1;
elseif z==31 % Extended Quadratic Penalty QP1 Function 
       t1=0;
       g=zeros(n,1);
      for i=1:n
        t1 = t1 + x(i)*x(i);
      end                           
      for i=1:n-1
        g(i) = 4*(x(i)*x(i)-2)*x(i) + 4*t1*x(i);
      end
      g(n) = 4*t1*x(n);
elseif z==32 % Extended Quadratic Penalty QP2 Function   
       t1=0;
       g=zeros(n,1);
      for i=1:n
        t1 = t1 + x(i)*x(i);
      end
      t1 = t1 - 100;                             
      for i=1:n-1
      g(i) = 2*(x(i)*x(i)-sin(x(i)))*(2*x(i)-cos(x(i))) + 4*t1*x(i);
      end
      g(n) = 4*t1*x(n);
elseif z==33 % A Quadratic Function QF2
       g=zeros(n,1);
    for i=1:n
        g(i) = i*2*x(i)*(x(i)^2 - 1);
    end
        g(n) = g(n) - 1;
elseif z==34 % Extended EP1 Function 
       j=1; 
       g=zeros(n,1);
       for i=1:n/2
       t1=exp(x(2*i-1)-x(2*i)) - 5;       
       t2=x(2*i-1)-x(2*i);
       t3=x(2*i-1)-x(2*i)-11;
       end
      for i=1:n/2                                     
        g(j)=2*t1*exp(x(2*i-1)-x(2*i))+2*t2*t3*t3 + 2*t2*t2*t3;        
        g(j+1)=- g(j);
        j=j+2;
      end
elseif z==35  % Extended Tridiagonal-2 Function 
       c=0.1;
       g=zeros(n,1);
      for i=1:n-1                                    
        g(1)=2*(x(1)*x(2)-1)*x(2) + c*(x(2)+1);
      end
      for i=2:n-1
        g(i)=2*(x(i-1)*x(i)-1)*x(i-1) + c*(x(i-1)+1)+2*(x(i)*x(i+1)-1)*x(i+1) + c*(x(i+1)+1);
      end                                    
      g(n) = 2*(x(n-1)*x(n)-1)*x(n-1) + c*(x(n-1)+1);
elseif z==36 % BDQRTIC (CUTE)
       n4=n-4;
       temp=zeros(n,1);
       g=zeros(n,1);
      for i=1:n4
     temp(i)=x(i)^2 + 2*x(i+1)^2+3*x(i+2)^2+4*x(i+3)^2 + 5*x(n)^2;
      end            
      for i=1:n4
    g(1)=-8*(-4*x(1)+3) +(4*temp(1))*x(1);        
    g(2)=-8*(-4*x(2)+3.d0)+(8*temp(1)+4*temp(2))*x(2);
    g(3)=-8*(-4*x(3)+3)+(12*temp(1)+ 8*temp(2)+4*temp(3))*x(3);
    g(4)= -8*(-4*x(4)+3)+(16*temp(1)+12*temp(2) +8*temp(3)+4*temp(4))*x(4);
      end
    for i=5:n4
    g(i)=-8*(-4*x(i)+3)+(16*temp(i-3)+12*temp(i-2)+8*temp(i-1)+4*temp(i))*x(i);                                                       
    g(n4+1) =(16.d0*temp(n4-2)+12.d0*temp(n4-1)+8.d0*temp(n4))*x(n4+1);  
    g(n4+2) =(16.d0*temp(n4-1)+12.d0*temp(n4))*x(n4+2);
    g(n4+3) =(16.d0*temp(n4))*x(n4+3);
    end     
      tsum=0;
      for i=1:n4
        tsum = tsum + temp(i);
      end
      g(n) = 20.d0*tsum*x(n);   
elseif z==37 % %  TRIDIA  (CUTE)  
       alpha=2;
       beta=1;
       gamma=1;
       delta=1;
       g=zeros(n,1);
      for i=2:n
      g(1)=2*gamma*(delta*x(1)-1)*delta-4*(alpha*x(2)-beta*x(1))*beta;
      end
      for i=2:n-1
     g(i)=2*i*(alpha*x(i)-beta*x(i-1))*alpha-2*i+1*(alpha*x(i+1)-beta*x(i))*beta;
      end        
      g(n) = 2*n*(alpha*x(n)-beta*x(n-1))*alpha;
elseif z==38  % ARWHEAD  (CUTE) 
      g=zeros(n,1);
       for i=1:n-1
        g(i) = -4+4*x(i)*(x(i)^2+x(n)^2);
       end
      g(n) = 0;
      for i=1:n-1
      g(n) = g(n) + 4*x(n)*(x(i)^2+x(n)^2);
      end 
elseif z==39 %   NONDIA (Shanno-78)  (CUTE)
       c=100;
       g=zeros(n,1);
       g(1)=2*(x(1)-1) + 2*c*(x(1)-x(1)^2)*(1-2*x(1));        
      for i=2:n
        g(1) = g(1) + 2*c*(x(1)-x(i)^2);
      end
      for i=2:n
      g(i) = -4*c*x(i)*(x(1)-x(i)^2);
      end 
elseif z==40 %  NONDQUAR  (CUTE)
    g=zeros(n,1);
    g(1)=2*(x(1)-x(2))+4*(x(1)+x(2)+x(n))^3;
    g(2)=-2*(x(1)-x(2))+4*(x(1)+x(2)+x(n))^3 +4*(x(2)+x(3)+x(n))^3;
      for i=3:n-2
      g(i) = 4.d0*(x(i-1)+x(i)+x(n))^3 +4*(x(i)+x(i+1)+x(n))^3;
      end        
      g(n-1)=4*(x(n-2)+x(n-1)+x(n))^3 +2*(x(n-1)+x(n));
      g(n) = 2*(x(n-1)+x(n));
      for i=1:n-2
       g(n) = g(n) + 4.d0*(x(i)+x(i+1)+x(n))^3;
      end 
elseif z==41 % DQDRTIC      
      c=100;
      d=100;
      g=zeros(n,1);
      g(1) = 2*x(1);
      g(2) = 2*c*x(2) + 2*x(2);
      for i=3:n-2
     g(i) = 2*(1+d+c)*x(i);
      end
      g(n-1) = 2*(c+d)*x(n-1);      
      g(n) = 2.*d*x(n);
elseif z==42 %   EG2 (CUTE)  
     g=zeros(n,1);
     g(1)=(1+2*x(1))*cos(x(1)+x(1)*x(1)-1);
      for i=2:n-1
        g(1)=g(1) + cos(x(1)+x(i)*x(i)-1);
      end               
      for i=2:n-1
        g(i)=2*x(i)*cos(x(1)+x(i)*x(i)-1);
      end
      g(n) = x(n)*cos(x(n)*x(n));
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
    g=zeros(n,1);
    for i=1:n
        g(i) =0;
    end   
      for i=1:n
        g(i) = g(i) + 2*alpha*x(i)*((i/n)^k1);  
      end
      for i=1:n-1
        g(i)= g(i) + 2*beta*x(i)*((x(i+1)+x(i+1)^2)^2)*((i/n)^k2);  
        g(i+1)= g(i+1) + beta*(x(i)^2)*2*(x(i+1)+x(i+1)^2)*(1+2*x(i+1))*((i/n)^k2);   
      end
      for i=1:2*m
        g(i) = g(i) + 2*gamma*x(i)*(x(i+m)^4)*((i/n)^k3);      
        g(i+m) = g(i+m) + gamma*(x(i)^2)*4*(x(i+m)^3)*((i/n)^k3);   
      end
      for i=1:m
        g(i) = g(i) + delta*x(i+2*m)*((i/n)^k4);
        g(i+2*m) = g(i+2*m) + delta*x(i)*((i/n)^k4);
      end 
elseif z==44 %  DIXMAANB (CUTE)    
        alpha = 1;
        beta  = 0.0625;
        gamma = 0.0625;
        delta = 0.0625;
        k1 = 0;
        k2 = 0;
        k3 = 0;
        k4 = 0;
        m = n/3;
        g=zeros(n,1);
    for i=1:n
        g(i) =0;
    end   
    for i=1:n
        g(i) = g(i) + 2*alpha*x(i)*((i/n)^k1);  
    end 
    for i=1:n-1
       g(i)=g(i) + 2*beta*x(i)*((x(i+1)+x(i+1)^2)^2)*((i/n)^k2);  
       g(i+1)=g(i+1) + beta*(x(i)^2)*2*(x(i+1)+x(i+1)^2)* (1+2*x(i+1))*((i/n)^k2);   
    end
    for i=1:2*m
        g(i) = g(i) + 2.d0*gamma*x(i)*(x(i+m)^4)* ((i/n)^k3);      
        g(i+m) = g(i+m) + gamma*(x(i)^2)*4*(x(i+m)^3)*((i/n)^k3);   
    end 
      for i=1:m
        g(i) = g(i) + delta*x(i+2*m)*((i/n)^k4);
        g(i+2*m) = g(i+2*m) + delta*x(i)*((i/n)^k4);
      end   
elseif z==45  % DIXMAANC  (CUTE) 
        alpha = 1;
        beta  = 0.125;
        gamma = 0.125;
        delta = 0.125;            
        k1 = 0;
        k2 = 0;
        k3 = 0;
        k4 = 0;  
        m = n/3; 
        g=zeros(n,1);
      for i=1:n
        g(i) =0;
      end   
      for i=1:n
        g(i) = g(i) + 2*alpha*x(i)*((i/n)^k1);  
      end
      for i=1:n-1
        g(i) = g(i)+2*beta*x(i)*((x(i+1)+x(i+1)^2)^2)*((i/n)^k2);  
        g(i+1) = g(i+1) + beta*(x(i)^2)*2*(x(i+1)+x(i+1)^2)* (1+2*x(i+1))*((i/n)^k2);   
      end
      for i=1:2*m
      g(i) = g(i) + 2*gamma*x(i)*(x(i+m)^4)*((i/n)^k3);      
      g(i+m) = g(i+m) + gamma*(x(i)^2)*4*(x(i+m)^3)*((i/n)^k3);   
      end  
      for i=1:m
        g(i) = g(i) + delta*x(i+2*m)*((i/n)^k4);
        g(i+2*m) = g(i+2*m) + delta*x(i)*((i/n)^k4);
      end
elseif z==46 % DIXMAANE  (CUTE)
        alpha = 1;
        beta  = 0;
        gamma = 0.125;
        delta = 0.125;             
        k1 = 1;
        k2 = 0;
        k3 = 0;
        k4 = 1; 
        m = n/3;
        g=zeros(n,1);
    for i=1:n
        g(i) =0;
    end  
    for i=1:n
        g(i) = g(i) + 2*alpha*x(i)*((i/n)^k1);  
    end 
    for  i=1:n-1
    g(i) = g(i) + 2.d0*beta*x(i)*((x(i+1)+x(i+1)^2)^2)* ((i/n)^k2);  
    g(i+1) = g(i+1) + beta*(x(i)^2)*2*(x(i+1)+x(i+1)^2)* (1+2*x(i+1))*((i/n)^k2);   
    end 
    for i=1:2*m
    g(i) = g(i) + 2.d0*gamma*x(i)*(x(i+m)^4)*((i/n)^k3);      
    g(i+m) = g(i+m) + gamma*(x(i)^2)*4*(x(i+m)^3)* ((i/n)^k3);   
    end
    for i=1:m
     g(i) = g(i) + delta*x(i+2*m)*((i/n)^k4);
     g(i+2*m) = g(i+2*m) + delta*x(i)*((i/n)^k4);
    end
elseif z==47 % Partial Perturbed Quadratic
        temp=zeros(n,1);
        g=zeros(n,1);
        temp(1) = x(1) + x(2);
     for i=2:n-1
         temp(i) = temp(i-1) + x(i+1);
     end  
        g(1)= 2*x(1);
     for i=1:n-1
          g(1) = g(1) + temp(i)/50;
     end
     for i=2:n
          g(i) = 2*i*x(i);
     end
     for j=i:n          
         g(i) = g(i) + temp(j-1)/50;
     end
elseif z==48 % Broyden Tridiagonal
     temp=zeros(n,1);
      g=zeros(n,1);
      temp(1) = 3*x(1) - 2*x(1)*x(1);
     for i=2:n-1
        temp(i) = 3*x(i)-2*x(i)*x(i)-x(i-1)-2*x(i+1)+1;
     end  
      temp(n) = 3*x(n)-2*x(n)*x(n)-x(n-1)+1;
      g(1) = 2*temp(1)*(3-4*x(1)) - 2*temp(2);
      g(2) = 2*temp(2)*(3-4*x(2)) - 2*temp(3);
      for i=3:n-1
      g(i)=-4*temp(i-1)+2*temp(i)*(3-4*x(i)) -2*temp(i+1);             
      end
      g(n) = -4*temp(n-1) + 2*temp(n)*(3-4*x(n));
elseif z==49 % Almost Perturbed Quadratic 
      g=zeros(n,1);
    g(1) = 2*x(1) + 0.02*(x(1)+x(n));
      for i=2:n-1
        g(i) = 2*i*x(i);
      end
      g(n) = 2*n*x(n) + 0.02*(x(1)+x(n));
elseif z==50 % Tridiagonal Perturbed Quadratic
    temp=zeros(n,1);
     g=zeros(n,1);
    for i=1:n-2
        temp(i) = x(i) + x(i+1) + x(i+2);
    end  
    g(1) = 2*x(1) + 2*temp(1);
    g(2) = 4*x(2) + 2*(temp(1)+temp(2));
      for i=3:n-2
      g(i) = 2*i*x(i) + 2*(temp(i-2)+temp(i-1)+temp(i));
      end 
      g(n-1) = 2*(n-1)*x(n-1) + 2*(temp(n-3)+temp(n-2));
      g(n) = 2*temp(n-2);
elseif z==51 % EDENSCH Function  (CUTE)
    g=zeros(n,1);
    g(1) = 4*(x(1)-2)^3 + 2*x(2)*(x(1)*x(2)-2*x(2));   
      for i=2:n-1               
     g(i) = 2*(x(i-1)*x(i)-2*x(i))*(x(i-1)-2) +2*(x(i)+1)+4*(x(i)-2)^3+2*x(i+1)*(x(i)*x(i+1)-2*x(i+1));   
      end                                     
      g(n) = 2*(x(n-1)*x(n)-2*x(n))*(x(n-1)-2) + 2*(x(n)+1);
elseif z==52 %  HIMMELBHA
       j=1;
       g=zeros(n,1);
      for i=1:n/2
     g(j)=(-3+3*x(2*i-1)^2)*(exp(-x(2*i-1)-x(2*i)))-(-3*x(2*i-1)-2*x(2*i)+2+x(2*i-1)^3+x(2*i)^3)*(exp(-x(2*i-1)-x(2*i)));   
     g(j+1)=(-2+3*x(2*i)^2)*(exp(-x(2*i-1)-x(2*i))) -(-3*x(2*i-1)-2*x(2*i)+2+x(2*i-1)^3+x(2*i)^3)*(exp(-x(2*i-1)-x(2*i)));   
      j=j+2;
      end
elseif z==53 % STAIRCASE S1
      g=zeros(n,1);
      g(1) = 2*(x(1)+x(2)-1);
      for i=2:n-1
        g(i) = 2*(x(i-1)+x(i)-(i-1)) + 2*(x(i)+x(i+1)-i);
      end
      g(n) = 2*(x(n-1)+x(n)-(n-1)); 
elseif z==54 %   LIARWHD (CUTE)
      g=zeros(n,1);
    g(1) = 2*(x(1)-1) + 8*(x(1)*x(1)-x(1))*(2*x(1)-1);
      for i=2:n
        g(1) = g(1) - 8*(x(i)*x(i)-x(1));
      end
      for i=2:n
        g(i) = 16*x(i)*(x(i)*x(i)-x(1)) + 2*(x(i)-1);
      end 
elseif z==55 %    DIAGONAL 6    
       g=zeros(n,1);
    for i=1:n
        g(i) = exp(x(i)) - 1;
    end 
elseif z==56 % DIXON3DQ  (CUTE)
     g=zeros(n,1);
      g(1) = 2*(x(1)-2) + 2*(x(1)-x(2));
      
      for i=2:n-1
        g(i) = -2*(x(i-1)-x(i)) + 2*(x(i)-x(i+1));
      end 
      g(n) = -2*(x(n-1)-x(n)) + 2*(x(n)-1);
elseif z==57 %  ENGVAL1 (CUTE)  
     g=zeros(n,1);
     t=zeros(n,1);
    for i=1:n-1
        t(i) = x(i)*x(i) + x(i+1)*x(i+1);
    end 
    g(1) = 4*x(1)*t(1) - 4; 
      for i=2:n-1
        g(i) = 4*x(i)*t(i-1) + 4*x(i)*t(i) - 4;
      end
      g(n) = 4*x(n)*t(n-1);  
elseif z==58 %  DENSCHNA (CUTE)
        j=1;  
        g=zeros(n,1);
      for i=1:n/2
        g(j) = 4*x(2*i-1)^3 + 2*(x(2*i-1)+x(2*i));
        g(j+1) = 2*(x(2*i-1)+x(2*i)) + 2*(exp(x(2*i)))*(-1+exp(x(2*i)));         
        j=j+2;
      end 
elseif z==59 %  DENSCHNC  (CUTE)
        j=1;
        g=zeros(n,1);
      for i=1:n/2
        g(j) = 4*x(2*i-1)*(-2+x(2*i-1)^2+x(2*i)^2)+ 2*exp(x(2*i-1)-1)*(-2+exp(x(2*i-1)-1)+x(2*i)^3);
        g(j+1) = 4*x(2*i)*(-2+x(2*i-1)^2+x(2*i)^2)+ 6*(x(2*i)^2)*(-2+exp(x(2*i-1)-1)+x(2*i)^3);
        j=j+2;
      end 
elseif z==60 % DENSCHNB  (CUTE)
       j=1;
       g=zeros(n,1);
      for i=1:n/2
        g(j) = 2*(x(2*i-1)-2) + 2*(x(2*i-1)-2)*x(2*i)*x(2*i);
        g(j+1) = ((x(2*i-1)-2)^2)*2*x(2*i) + 2*(x(2*i)+1);
        j=j+2;
      end 
elseif z==61 %   DENSCHNF  (CUTE)
       j=1;
       g=zeros(n,1);
       for i=1:n/2
      g(j)=2*(2*(x(2*i-1)+x(2*i))^2+(x(2*i-1)-x(2*i))^2-8)*(4*(x(2*i-1)+x(2*i))+2*(x(2*i-1)-x(2*i))) + 2*(5*x(2*i-1)^2+(x(2*i)-3)^2-9)*10*x(2*i-1);
      g(j+1)=2*(2*(x(2*i-1)+x(2*i))^2+(x(2*i-1)-x(2*i))^2-8)* (4*(x(2*i-1)+x(2*i))-2*(x(2*i-1)-x(2*i))) +2*(5*x(2*i-1)^2+(x(2*i)-3)^2-9)*2*(x(2*i)-3);  
       j=j+2;
       end     
elseif z==62 %  SINQUAD (CUTE)
    g=zeros(n,1);
    t=zeros(n,1);
      for i=1:n-2
        t(i) = sin(x(i+1)-x(n)) - x(1)^2 + x(i+1)^2;
      end
     g(1) = 4*(x(1)-1)^3 - 4*x(1)*(x(n)^2-x(1)^2) ;
       for i=1:n-2
        g(1) = g(1) - 4*t(i)*x(1);
       end 
      for i=2:n-1
        g(i) = 2*t(i-1)*(cos(x(i)-x(n))+2*x(i));
      end 
      g(n) = 4*x(n)*(x(n)^2-x(1)^2);
       for i=1:n-2
        g(n) = g(n) - 2*t(i)*cos(x(i+1)-x(n)) ;   
       end 
elseif z==63 % BIGGSB1 (CUTE)
      g=zeros(n,1);
      g(1) = 4*x(1) - 2*x(2) - 2; 
      for i=2:n-1
        g(i) = 4*x(i) - 2*x(i-1) - 2*x(i+1);
      end 
      g(n) = 4*x(n) - 2*x(n-1) - 2;         
elseif z==64 %  Extended Block-Diagonal BD2
      j=1;
      g=zeros(n,1);
       for i=1:n/2 
        t1 = x(2*i-1)^2 + x(2*i)^2 - 2; 
        t2 = exp(x(2*i-1)-1)+x(2*i)^3-2;
        g(j)  = 4*x(2*i-1)*t1 + 2*t2*exp(x(2*i-1)-1);
        g(j+1)= 4*x(2*i)*t1+ 6*x(2*i)*x(2*i)*t2;
        j=j+2;
      end 
elseif z==65 % Generalized quartic GQ1 function
    g=zeros(n,1);
     g(1) = 2*x(1) + 4*(x(2)+x(1)*x(1))*x(1);      
      for i=2:n-1
        g(i) = 2*(x(i)+x(i-1)^2) + 2*x(i) + 4*(x(i+1)+x(i)*x(i))*x(i);          
      end 
      g(n) = 2*(x(n)+x(n-1)^2);
elseif z==66 %   Diagonal 7
    g=zeros(n,1);
       for i=1:n
        g(i) = exp(x(i)) - 2- 2*x(i);
       end 
elseif z==67 % Diagonal 8
    g=zeros(n,1);
       for i=1:n
        g(i) = exp(x(i)) + x(i)*exp(x(i)) - 2 - 2*x(i);
       end 
elseif z==68  %  Full Hessian
    g=zeros(n,1);
    sum=0;
      for i=1:n
        sum = sum + x(i);
      end   
    f = sum*sum;
      for i=1:n
        f = f + x(i)*exp(x(i)) - 2*x(i) - x(i)*x(i);
      end   
       for i=1:n
        g(i) = exp(x(i)) + x(i)*exp(x(i)) - 2- 2*x(i) + 2*sum;    
       end 
elseif z==69 %    SINCOS
     g=zeros(n,1);
     j=1;
       for i=1:n/2
        s = x(2*i-1)^2 + x(2*i)^2 + x(2*i-1)*x(2*i);
        g(j)   = 2*s*(2*x(2*i-1)+x(2*i)) + 2*sin(x(2*i-1))*cos(x(2*i-1));            
        g(j+1) = 2*s*(2*x(2*i)+x(2*i-1)) -2*cos(x(2*i))*sin(x(2*i));      
        j=j+2;
       end  
elseif z==70 % Generalized quartic GQ2 function
    g=zeros(n,1);
    g(1) = 4*x(1)*(x(1)*x(1)-1) - 2*(x(2)^2-x(1)-2);        
      for i=2:n-1
        g(i) = 4*x(i)*(x(i)^2-x(i-1)-2) -  2*(x(i+1)^2 - x(i) - 2);           
      end 
      g(n) = 4*x(n)*(x(n)^2-x(n-1)-2);
elseif z==71 % EXTROSNB (CUTE)
    g=zeros(n,1);
    g(1) = 2*(x(1)-1)-400*x(1)*(x(2)-x(1)^2);
      for i=2:n-1
        g(i) = 200*(x(i)-x(i-1)^2)-400*x(i)*(x(i+1)-x(i)^2);
      end 
      g(n) = 200*(x(n)-x(n-1)^2);
elseif z==72 %  ARGLINB (CUTE)
    m=2;
    g=zeros(n,1);
    u=zeros(n,1);
    for i=1:m
        u(i)=0;
        for j=1:n
          u(i) = u(i) + i*j*x(j);
        end
        for j=1:n
        g(j) = 0;
        g(j) = g(j) + 2*(u(i)-1)*i*j;
        end 
    end 
elseif z==73 % FLETCHCR (CUTE) 
    g=zeros(n,1);
    g(1) = 200*(x(2)-x(1)+1-x(1)*x(1))*(-1-2*x(1)); 
      for i=2:n-1
        g(i) = 200*(x(i)-x(i-1)+1-x(i-1)*x(i-1))+200*(x(i+1)-x(i)+1-x(i)*x(i))*(-1-2*x(i));    
     end 
      g(n) = 200*(x(n)-x(n-1)+1-x(n-1)^2);
elseif z==74 % HIMMELBG (CUTE)
    g=zeros(n,1);
    j=1;
      for i=1:n/2
        t1 = 2*x(2*i-1)^2+3*x(2*i)^2;
        t2 = exp(-x(2*i-1)-x(2*i)) ;          
        g(j)=4*x(2*i-1)*t2 - t1*t2;          
        g(j+1) =  6*x(2*i)*t2 - t1*t2;       
        j=j+2;
     end  
elseif z==75  %   HIMMELBH (CUTE)
   g=zeros(n,1);  
    j=1;
    for i=1:n/2 
        g(j)   =  -3 + 3*x(2*i-1)^2;               
        g(j+1) =  -2 + 2*x(2*i);      
        j=j+2;
    end  
elseif z==76 % DIAGONAL 9 (experiments)
    g=zeros(n,1);
    for i=1:n
        g(i) = 2*(x(i)-(i));
    end
    
elseif z==77 % Rose 只能n=2
    J = [  -20*x(1)  10
        -1        0  ] ;
    fvec = [  10*(x(2)-x(1)^2)
        1-x(1)  ] ;
    g = 2 * fvec' * J ;
    g=g';
elseif z==78 %  %froth 只能n=2
    J = [ 1       10*x(2)-3*x(2)^2-2
        1       3*x(2)^2+2*x(2)-14  ] ;
    fvec = [ -13+x(1)+((5-x(2))*x(2)-2)*x(2)
        -29+x(1)+((x(2)+1)*x(2)-14)*x(2) ];
    g = 2 * fvec' * J ;
    g=g';
elseif z==79 %  %%beale 只能n=2
    J    = [  -(1-x(2))      x(1)
        -(1-x(2)^2)    x(1)*2*x(2)
        -(1-x(2)^3)    x(1)*3*x(2)^2  ];
    fvec = [  1.5-x(1)*(1-x(2))
        2.25-x(1)*(1-x(2)^2)
        2.625-x(1)*(1-x(2)^3)  ];
    g = 2 * fvec' * J ;
    g=g';
elseif z==80 %  %%jensam m>=n 只能n=2
    m=3;
    for i=1:m
        fvec(i) =  (2+2*i-(exp(i*x(1))+exp(i*x(2)))) ;
    end
    fvec=fvec';
    for i=1:m
        J(i,1)  =  (-i*exp(i*x(1))) ;
        J(i,2)  =  (-i*exp(i*x(2))) ;
    end
    g = 2 * fvec' * J ;
    g=g';
elseif z==81 %  %%%helix 只能n=3
    if x(1) > 0
        fvec(1)  =  10*(x(3)-10*((1/(2*pi))*atan(x(2)/x(1))));
    elseif x(1) < 0
        fvec(1)  =  10*(x(3)-10*((1/(2*pi))*atan(x(2)/x(1))+.5));
    end
    fvec(2)  = 10*((x(1)^2+x(2)^2)^.5-1);
    fvec(3)  = x(3);
    fvec=fvec';
    J(1,1)   =    (50/pi)*(x(2)/x(1)^2)*(1/(1+(x(2)/x(1))^2));
    J(1,2)   =    (-50/pi)*(1/x(1))*(1/(1+(x(2)/x(1))^2));
    J(1,3)   =    10;
    J(2,1)   =    (10*x(1))/sqrt(x(1)^2+x(2)^2);
    J(2,2)   =    (10*x(2))/sqrt(x(1)^2+x(2)^2);
    J(2,3)   =    0;
    J(3,1)   =    0;
    J(3,2)   =    0;
    J(3,3)   =    1;
    g = 2 * fvec' * J ;
    g=g';
elseif z==82 %bard n=3，m=15
    m=15;
    y    = [.14  .18  .22  .25  .29  .32  .35  .39  .37  .58
        .73  .96  1.34 2.10 4.39   0    0    0    0    0 ]' ;
    J=zeros(m,n);
    for i = 1:m
        u(i) = i;
        v(i) = 16 - i;
        w(i) = min(u(i),v(i));
        fvec(i) = y(i)-(x(1)+(u(i)/(v(i)*x(2)+w(i)*x(3))));
        J(i,1) =  -1;
        J(i,2) =  (u(i)*v(i))/((v(i)*x(2)+w(i)*x(3))^2);
        J(i,3) =  (u(i)*w(i))/((v(i)*x(2)+w(i)*x(3))^2);
    end
    fvec=fvec';
    g = 2 * fvec' * J ;
    g=g';
elseif z==83  %gauss n=3
    m=15;
    J=zeros(m,n);
    y    = [.0009  .0044  .0175  .0540  .1295  .2420  .3521  .3989
        .3521  .2420  .1295  .0540  .0175  .0044  .0009   0   ]' ;
    for i = 1:m
        
        t(i) = (8 - i)/2;
        fvec(i) =  x(1)*exp((-x(2)*((t(i)-x(3))^2))/2)-y(i) ;
        J(i,1)  =  exp((-x(2)*((t(i)-x(3))^2))/2);
        J(i,2)  =  x(1)*((-((t(i)-x(3))^2))/2)*exp((-x(2)*((t(i)-x(3))^2))/2);
        J(i,3)  =  x(1)*x(2)*(t(i)-x(3))*exp((-x(2)*((t(i)-x(3))^2))/2);
    end;
    fvec=fvec';
    g = 2 * fvec' * J ;
    g=g';
    
elseif z==84   %%box n=3；
    m=1;
    for i = 1:m
        t(i) = .1*i;
        fvec(i) =  exp(-t(i)*x(1))-exp(-t(i)*x(2))-x(3)*(exp(-t(i))-exp(-10*t(i)));
        J(i,1)  =  -t(i)*exp(-t(i)*x(1));
        J(i,2)  =  t(i)*exp(-t(i)*x(2));
        J(i,3)  = -(exp(-t(i))-exp(-10*t(i)));
    end;
    fvec=fvec';
    g = 2 * fvec' * J ;
    g=g';
elseif z==85  %sing   n=4;
    m=4;
    y  = [.1957  .1947  .1735  .1600  .0844  .0627
        .0456  .0342  .0323  .0235  .0246      0]' ;
    u  = [4.0000  2.0000  1.0000  0.5000  0.2500  0.1670
        0.1250  0.1000  0.0833  0.0714  0.0625       0]' ;
    for i = 1:m
        c1 = u(i)^2 + u(i)*x(2);
        c2 = (u(i)^2 + u(i)*x(3) +x(4));
        fvec(i) =  y(i)-(x(1)*c1)/c2;
        J(i,1) =  -c1/c2;
        J(i,2) = (-x(1)*u(i) ) / c2;
        J(i,3) = x(1)*c1*(c2^(-2))*u(i);
        J(i,4) = x(1)*c1*(c2^(-2));
    end;
    fvec=fvec';
    g = 2 * fvec' * J ;
    g=g';
elseif z==86  %wood n=4;
    fvec =   [  10*(x(2)-x(1)^2)
        1-x(1)
        sqrt(90)*(x(4)-x(3)^2)
        1-x(3)
        sqrt(10)*(x(2)+x(4)-2)
        (1/sqrt(10))*(x(2)-x(4))  ];
    J    =   [  -20*x(1)       10        0            0
        -1     	   0         0            0
        0         	   0    -2*sqrt(90)*x(3)  sqrt(90)
        0             0        -1            0
        0           sqrt(10)    0           sqrt(10)
        0         1/sqrt(10)    0          -1/sqrt(10)  ] ;
    g = 2 * fvec' * J ;
    g=g';
elseif z==87  %kowosb n=4;m=11;
    y = [.1957  .1947  .1735  .1600  .0844  .0627
        .0456  .0342  .0323  .0235  .0246      0]' ;
    u = [4.0000  2.0000  1.0000  0.5000  0.2500  0.1670
        0.1250  0.1000  0.0833  0.0714  0.0625       0]' ;
    m=1;
    for i = 1:m
        c1 = u(i)^2 + u(i)*x(2);
        c2 = (u(i)^2 + u(i)*x(3) +x(4));
        fvec(i) =  y(i)-(x(1)*c1)/c2;
        J(i,1) =  -c1/c2;
        J(i,2) = (-x(1)*u(i) ) / c2;
        J(i,3) = x(1)*c1*(c2^(-2))*u(i);
        J(i,4) = x(1)*c1*(c2^(-2));
    end;
    fvec=fvec';
    g = 2 * fvec' * J ;
    g=g';
end
end
