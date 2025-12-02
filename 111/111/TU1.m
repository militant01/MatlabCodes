close all
clc,clear
%% 维数1000对比图

A = load('NMTCGt1.txt');
B = load('NMTCGt2.txt');
C = load('NMTCGt3.txt');


figure(1)
T=[A(:,3),B(:,3),C(:,3)];
set(gcf,'color','w')
perf(T,'logplot');
title('Iter');
xlabel('\tau','Interpreter','tex');
ylabel('\rho(\tau)','Interpreter','tex');
legend('t1','t2','t3'); 



figure(4)
T=[A(:,6),B(:,6),C(:,6)];
set(gcf,'color','w')
perf(T,'logplot');
title('Time');
xlabel('\tau','Interpreter','tex');
ylabel('\rho(\tau)','Interpreter','tex');
legend('t1','t2','t3');  

% 


