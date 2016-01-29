function  plot1(t,area)

close all
clear all
clc

fileID = fopen('LS_stats.txt','r');
formatSpec = '%f %f';
sizeA = [2 Inf];
A = fscanf(fileID,formatSpec,sizeA);
fclose(fileID);
A=A';
x=A(:,2);
y=A(:,1);
avgval=mean(y);
l=length(y)
avg(1:l)=avgval;
avg=avg';
mx=max(y);
mn=min(y);
delta=max([mx-avgval,avgval-mn]);
res=delta/avgval*100


figure
plot(x,y,'-k')
hold on; 
ylabel('Area')
xlabel('Time')
axis([0.009 1.0 0.055 0.073])
  
hold on;

% %--
% fileID = fopen('bilinear_psi.txt','r');
% formatSpec = '%f %f';
% sizeA = [2 Inf];
% A = fscanf(fileID,formatSpec,sizeA);
% fclose(fileID);
% A=A';
% x=A(:,2);
% y=A(:,1);
% plot(x,y,'-r')
% avgval=mean(y);
% l=length(y)
% avg(1:l)=avgval;
% avg=avg';
% mx=max(y);
% mn=min(y);
% delta=max([mx-avgval,avgval-mn]);
% res=delta/avgval*100
% %--
% fileID = fopen('mvec.txt','r');
% formatSpec = '%f %f';
% sizeA = [2 Inf];
% A = fscanf(fileID,formatSpec,sizeA);
% fclose(fileID);
% A=A';
% x=A(:,2);
% y=A(:,1);
% plot(x,y,'-r')
% avgval=mean(y);
% l=length(y)
% avg(1:l)=avgval;
% avg=avg';
% mx=max(y);
% mn=min(y);
% delta=max([mx-avgval,avgval-mn]);
% res=delta/avgval*100
%--
% fileID = fopen('bicubic.txt','r');
% formatSpec = '%f %f';
% sizeA = [2 Inf];
% A = fscanf(fileID,formatSpec,sizeA);
% fclose(fileID);
% A=A';
% x=A(:,2);
% y=A(:,1);
% %plot(x,y,'-c')
% avgval=mean(y);
% l=length(y)
% avg(1:l)=avgval;
% avg=avg';
% mx=max(y);
% mn=min(y);
% delta=max([mx-avgval,avgval-mn]);
% res=delta/avgval*100
% 
% legend('bicubic(phi)','bilinear 10*10','bilinear (psi)','bicubic (psi)')

end