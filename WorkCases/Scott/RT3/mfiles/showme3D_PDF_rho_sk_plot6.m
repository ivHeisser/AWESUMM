%function out = showme3D(fileName, figType, plotType, varName, time)
function showme3D_PDF_rho_sk_plot6(p1,p2,p3,p4,p5,p6,file,Nbins,num,At,extras)

[x,y,Yscal]=showme3D_PDF_rho_sk(p1,file,'k-',2.5,Nbins);
figure(1)
hold on
figure(2)
hold on
figure(3)
hold on
figure(4)
hold on
[x,y,Yscal]=showme3D_PDF_rho_sk(p2,file,'m--',2.5,Nbins);
figure(1)
hold on
figure(2)
hold on
figure(3)
hold on
figure(4)
hold on
[x,y,Yscal]=showme3D_PDF_rho_sk(p3,file,'b-.',2.5,Nbins);
figure(1)
hold on
figure(2)
hold on
figure(3)
hold on
figure(4)
hold on
[x,y,Yscal]=showme3D_PDF_rho_sk(p4,file,'r:',2.5,Nbins);
figure(1)
hold on
figure(2)
hold on
figure(3)
hold on
figure(4)
hold on
[x,y,Yscal]=showme3D_PDF_rho_sk(p5,file,'g-',2,Nbins);
figure(1)
hold on
figure(2)
hold on
figure(3)
hold on
figure(4)
hold on

[x,y,Yscal]=showme3D_PDF_rho_sk(p6,file,'c--',2,Nbins);

if extras
[KE_av,DISS,ttime]=showme_KEandDISS(strcat(strcat('Frun_KE_av',num2str(num)),'.txt'),strcat(strcat('Frun_diss',num2str(num)),'.txt'),strcat(strcat('Frun_time',num2str(num)),'.txt'),0);

tr=KE_av(1)/DISS(1)

pt1=ttime(p1+1)/tr
pt2=ttime(p2+1)/tr
pt3=ttime(p3+1)/tr
pt4=ttime(p4+1)/tr
pt5=ttime(p5+1)/tr
pt6=ttime(p6+1)/tr
else
tr=1;
pt1=1;
pt2=1;
pt3=1;
pt4=1;
pt5=1;
pt6=1;

end


figure(1)
legend(strcat('t/tr=',num2str(pt1)),strcat('t/tr=',num2str(pt2)),strcat('t/tr=',num2str(pt3)),strcat('t/tr=',num2str(pt4)),strcat('t/tr=',num2str(pt5)),strcat('t/tr=',num2str(pt6)))
title(strcat('Density PDF with At=',num2str(At)),'FontSize',18)
ylabel('PDF','FontSize',18)
xlabel('rho','FontSize',18)
hold off
figure(2)
legend(strcat('t/tr=',num2str(pt1)),strcat('t/tr=',num2str(pt2)),strcat('t/tr=',num2str(pt3)),strcat('t/tr=',num2str(pt4)),strcat('t/tr=',num2str(pt5)),strcat('t/tr=',num2str(pt6)))
title(strcat('x-Derivative of Density PDF with At=',num2str(At)),'FontSize',18)
ylabel('PDF','FontSize',18)
xlabel('d rho/dx','FontSize',18)
hold off
figure(3)
legend(strcat('t/tr=',num2str(pt1)),strcat('t/tr=',num2str(pt2)),strcat('t/tr=',num2str(pt3)),strcat('t/tr=',num2str(pt4)),strcat('t/tr=',num2str(pt5)),strcat('t/tr=',num2str(pt6)))
title(strcat('y-Derivative of Density PDF with At=',num2str(At)),'FontSize',18)
ylabel('PDF','FontSize',18)
xlabel('d rho/dy','FontSize',18)
hold off
figure(4)
legend(strcat('t/tr=',num2str(pt1)),strcat('t/tr=',num2str(pt2)),strcat('t/tr=',num2str(pt3)),strcat('t/tr=',num2str(pt4)),strcat('t/tr=',num2str(pt5)),strcat('t/tr=',num2str(pt6)))
title(strcat('z-Derivative of Density PDF with At=',num2str(At)),'FontSize',18)
ylabel('PDF','FontSize',18)
xlabel('d rho/dz','FontSize',18)
hold off






end
