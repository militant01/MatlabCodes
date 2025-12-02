close all
clc,clear
%% 维数1000对比图
A = load('GSTDLCG.txt');
B = load('NPRP.txt');
C = load('MEJHJ.txt');
D = load('NMTCG.txt');
E = load('JC.txt');
F = load('CGDESCENT.txt');
G = load('GSPRP.txt');

figure(1)
T=[A(:,3),B(:,3),C(:,3),D(:,3),E(:,3),F(:,3),G(:,3)];
set(gcf,'color','w')
perf(T,'logplot');
title('Iter');
xlabel('\tau','Interpreter','tex');
ylabel('\rho(\tau)','Interpreter','tex');
legend('GSTDLCG','NPRP','MEJHJ','NMTCG','JC','CGDESCENT','GSPRP'); 

figure(2)
T=[A(:,4),B(:,4),C(:,4),D(:,4),E(:,4),F(:,4),G(:,4)];
set(gcf,'color','w')
perf(T,'logplot');
title('Fno');
xlabel('\tau','Interpreter','tex');
ylabel('\rho(\tau)','Interpreter','tex');
legend('GSTDLCG','NPRP','MEJHJ','NMTCG','JC','CGDESCENT','GSPRP');  

figure(3)
T=[A(:,5),B(:,5),C(:,5),D(:,5),E(:,5),F(:,5),G(:,5)];
set(gcf,'color','w')
perf(T,'logplot');
title('Gno');
xlabel('\tau','Interpreter','tex');
ylabel('\rho(\tau)','Interpreter','tex');
legend('GSTDLCG','NPRP','MEJHJ','NMTCG','JC','CGDESCENT','GSPRP'); 

figure(4)
T=[A(:,6),B(:,6),C(:,6),D(:,6),E(:,6),F(:,6),G(:,6)];
set(gcf,'color','w')
perf(T,'logplot');
title('Time');
xlabel('\tau','Interpreter','tex');
ylabel('\rho(\tau)','Interpreter','tex');
legend('GSTDLCG','NPRP','MEJHJ','NMTCG','JC','CGDESCENT','GSPRP');  

figure(5)
T=[A(:,2),B(:,2),C(:,2),D(:,2),E(:,2),F(:,2),G(:,2)];
set(gcf,'color','w')
perf(T,'logplot');
title('opt');
xlabel('\tau','Interpreter','tex');
ylabel('\rho(\tau)','Interpreter','tex');
legend('GSTDLCG','NPRP','MEJHJ','NMTCG','JC','CGDESCENT','GSPRP');


figure(6)
T=[A(:,1),B(:,1),C(:,1),D(:,1),E(:,1),F(:,1),G(:,1)];
set(gcf,'color','w')
perf(T,'logplot');
title('f');
xlabel('\tau','Interpreter','tex');
ylabel('\rho(\tau)','Interpreter','tex');
legend('GSTDLCG','NPRP','MEJHJ','NMTCG','JC','CGDESCENT','GSPRP');
% 


