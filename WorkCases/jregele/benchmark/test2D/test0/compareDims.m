% Compare 1-D and 2-D solutions

stat_num=97;

% Read 1-D data
%dataX = plot_1D('results/test0x.ti6',stat_num)
dataX=showme1D('test0x.ti7.','visc',stat_num,'solution',1)
%dataY=dataX;
dataY=showme1D('test0y.ti7.','visc',stat_num,'solution',2)
%dataZ=showme1D('test0z.ti6.','Density',stat_num,'solution',3)

% Density plot
figure(1)
%plot(dataX.x,dataX.Density,'+k',dataY.x,dataY.u,'xb')%,...
   % dataZ.x,dataZ.u,'sr')
plot(dataX.x,dataX.u,'+k',dataY.x,dataY.u,'xb')%,...
   % dataZ.x,dataZ.u,'sr')
%plot(dataY.x,dataY.u,'xb',dataZ.x,dataZ.u,'sr')
legend('x-dir','y-dir','z-dir')

% % Momentum plot
% figure(2)
% showme1D('test0z.ti6.','Z-Momentum',stat_num,'solution',3)
% hold on
% plot(dataX.x,dataX.xMom,'+k')
% hold off
% legend('y-dir','x-dir')