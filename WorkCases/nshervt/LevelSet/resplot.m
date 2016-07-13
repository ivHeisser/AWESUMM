function  plot1(t,area)

close all
clear all
clc
% 

res_1 =myplot('Circle_1.txt','-',[255 0 0]/255)
res_2 =myplot('Circle_2.txt','-',[0 255 0]/255)
res_3 =myplot('Circle_3.txt','-',[0 0 255]/255)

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