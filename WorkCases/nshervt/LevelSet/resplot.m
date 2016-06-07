function  plot1(t,area)

close all
clear all
clc
% 
res_1 =myplot('Zalesak_50.txt','-',[255 0 0]/255)
res_2 =myplot('Zalesak_100.txt','-',[0 255 0]/255)
res_3 =myplot('Zalesak_200.txt','-',[0 0 255]/255)

% figure(1)
% res_1 =myplot('Cirtest_1.txt','-',[255 0 0]/255)
% res_2 =myplot('Cirtest_2.txt','-',[0 255 0]/255)
% res_3 =myplot('Cirtest_3.txt','-',[0 0 255]/255)
%  axis([0 1.02 0.0694 0.0707])
% 
% figure(2)
% res_4 =myplot('Cirtest_4.txt','-',[255 0 0]/255)
% res_5 =myplot('Cirtest_5.txt','-',[0 255 0]/255)
% res_6 =myplot('Cirtest_6.txt','-',[0 0 255]/255)
%  axis([0 1.02 0.0694 0.0707])
% 
% figure(3)
% res_7 =myplot('Cirtest_7.txt','-',[255 0 0]/255)
% res_8 =myplot('Cirtest_8.txt','-',[0 255 0]/255)
% res_9 =myplot('Cirtest_9.txt','-',[0 0 255]/255)
%  axis([0 1.02 0.0694 0.0707])
% 
% figure(4)
% res_10 =myplot('Cirtest_10.txt','-',[255 0 0]/255)
% res_11 =myplot('Cirtest_11.txt','-',[0 255 0]/255)
% res_12 =myplot('Cirtest_12.txt','-',[0 0 255]/255)
%  axis([0 1.02 0.0694 0.0707])


% legend('dx=4e-2, \delta=1.1, res=0.1307, CFL=0.03, \eta=0.03',...
%     'dx=2e-2, \delta=1.3, res=0.0370, CFL=0.03, \eta=0.03',...
%     'dx=1e-2, \delta=1.5, res=0.0145, CFL=0.03, \eta=0.03')
% title('Zalesk disk, CFL=0.02, \eta=0.02, \delta=1.0')

% % % ylabel('Area')
% % % xlabel('Time')

%  axis([0 1.02 0.070555 0.070585])

% axis([0 1.1 0.064 0.071])
% legend('t1','t2','t3','t4','t5','t6','t7','t8','t9','t10','t11','t12','t13','t14')
% legend('LS\_CFL=0.9, eta\_frac=LS\_CFL','LS\_CFL=1.2, eta\_frac=LS\_CFL'...
%     ,'LS\_CFL=1.5, eta\_frac=LS\_CFL','LS\_CFL=1.8, eta\_frac=LS\_CFL'...
%     ,'LS\_CFL=2.1, eta\_frac=LS\_CFL','LS\_CFL=2.4, eta\_frac=LS\_CFL')

% [255 140 0]/255
% [224 102 255]/255
% [0 255 255]/255

% p1 = get(g1,'position');
% p1(4) = p1(4)*1.20; % Add 10 percent to height
% set(g1, 'position', p1);
end
function [res]=myplot(file_name, m,clr_vec)
fileID = fopen(file_name,'r');
formatSpec = '%f %f';
sizeA = [2 Inf];
A = fscanf(fileID,formatSpec,sizeA);
res= max_dev(A);
fclose(fileID);
A=A';
x=A(:,2);
y=A(:,1);
% xx=length(y);
% tf=0.01+(xx-1)*0.02;
% x=linspace(0.01,tf,xx);
plot(x,y,m,'Color',clr_vec)
hold on
end
function [res]= max_dev(A)
A=A';
x=A(:,2);
y=A(:,1);
avgval=mean(y);
l=length(y);
avg(1:l)=avgval;
avg=avg';
mx=max(y);
mn=min(y);
delta=max([mx-avgval,avgval-mn]);
res=delta/avgval*100;
end