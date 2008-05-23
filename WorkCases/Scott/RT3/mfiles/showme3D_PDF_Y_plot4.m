%function out = showme3D(fileName, figType, plotType, varName, time)
function showme3D_PDF_Y_plot4(p1,p2,p3,p4,file,num,tr)

[x,y,Yscal]=showme3D_PDF_Y(p1,file,'k-',2);
figure(1)
hold on
figure(2)
hold on
figure(3)
hold on
figure(4)
hold on
[x,y,Yscal]=showme3D_PDF_Y(p2,file,'c--',2);
figure(1)
hold on
figure(2)
hold on
figure(3)
hold on
figure(4)
hold on
[x,y,Yscal]=showme3D_PDF_Y(p3,file,'g-.',2);
figure(1)
hold on
figure(2)
hold on
figure(3)
hold on
figure(4)
hold on

[KE_av,DISS,ttime]=showme_KEandDISS(strcat(strcat('Frun_KE_av',num2str(num)),'.txt'),strcat(strcat('Frun_diss',num2str(num)),'.txt'),strcat(strcat('Frun_time',num2str(num)),'.txt'),0)

pt1=ttime(p1+1)/tr
pt2=ttime(p2+1)/tr
pt3=ttime(p3+1)/tr
pt4=ttime(p4+1)/tr



[x,y,Yscal]=showme3D_PDF_Y(p4,file,'r:',2);
figure(1)
legend(strcat('t/tr=',num2str(pt1)),strcat('t/tr=',num2str(pt2)),strcat('t/tr=',num2str(pt3)),strcat('t/tr=',num2str(pt4)))
hold off
figure(2)
hold off
figure(3)
hold off
figure(4)
hold off






end
