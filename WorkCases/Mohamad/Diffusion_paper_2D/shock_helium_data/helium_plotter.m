%% helium dara plotter
clear;close all; clc;
DT = [1:1:100]/331.6*0.05*0.05-35e-6;
DTJ = [1:1:100]/331.6*0.05*0.05-35e-6-3.3e-5;
D_ref = load('reference_downstream.mat');
plot(D_ref.A(:,1),D_ref.A(:,2)*1e-6,'ks','Linewidth',1.5); hold on

J_ref = load('reference_jet.mat');
plot(J_ref.A(:,1),J_ref.A(:,2)*1e-6,'ko','Linewidth',1.5); hold on

U_ref = load('reference_upstream.mat');
plot(U_ref.A(:,1),U_ref.A(:,2)*1e-6,'k>','Linewidth',1.5); hold on

u350 = load('u_loc_350.mat');
j350 = load('j_loc_350.mat');
load('d_loc_350.mat');
plot(u350.U_loc,DTJ,'-b','Linewidth',2); hold on;plot(j350.J_loc,DTJ,'-b','Linewidth',2);plot(d350.D_loc,DT,'-b','Linewidth',2);

u700 = load('u_loc_700.mat');
j700 = load('j_loc_700.mat');
load('d_loc_700.mat');
plot(u700.U_loc,DTJ,'--r','Linewidth',2); hold on;plot(j700.J_loc,DTJ,'--r','Linewidth',2);plot(d700.D_loc,DT,'--r','Linewidth',2);

u1400 = load('u_loc_1400.mat');
j1400 = load('j_loc_1400.mat');
load('d_loc_1400.mat');
plot(u1400.U_loc,DTJ,'-.k','Linewidth',2); hold on;plot(j1400.J_loc,DTJ,'-.k','Linewidth',2);plot(d1400.D_loc,DT,'-.k','Linewidth',2);

h1 = legend('FRT:downstream','FRT:jet','FRT:upstream');%,'Upstream','Jet','Downstream');

set(h1,'Interpreter','latex','fontsize',14,'Location','northwest','TextColor','black');

axis([0 120 -1e-5 7e-4]);

set(gcf,'color','white');
set(gca,'color','white');
set(gcf,'InvertHardCopy','off');
set(gca,'XMinorTick','on','YMinorTick','on');
legend boxoff ;

h1 = xlabel('Position(mm)','Interpreter','latex','fontsize',14);
set(h1,'Interpreter','latex');

h1 = ylabel('Time(s)','Interpreter','latex','fontsize',14);
set(h1,'Interpreter','latex');