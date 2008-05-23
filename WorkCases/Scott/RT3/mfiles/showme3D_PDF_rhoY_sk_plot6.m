%function out = showme3D(fileName, figType, plotType, varName, time)
function showme3D_PDF_Y_plot(p1,p2,p3,p4,p5,p6,file,num,At)

[x,y,Yscal,mass(1),intPDF(1)]=showme3D_PDF_rhoY_sk(p1,file,'k-',2.5);
figure(1)
hold on
figure(2)
hold on
figure(3)
hold on
figure(4)
hold on
[x,y,Yscal,mass(2),intPDF(2)]=showme3D_PDF_rhoY_sk(p2,file,'m--',2.5);
figure(1)
hold on
figure(2)
hold on
figure(3)
hold on
figure(4)
hold on
[x,y,Yscal,mass(3),intPDF(3)]=showme3D_PDF_rhoY_sk(p3,file,'b-.',2.5);
figure(1)
hold on
figure(2)
hold on
figure(3)
hold on
figure(4)
hold on
[x,y,Yscal,mass(4),intPDF(4)]=showme3D_PDF_rhoY_sk(p4,file,'r:',2.5);
figure(1)
hold on
figure(2)
hold on
figure(3)
hold on
figure(4)
hold on
[x,y,Yscal,mass(5),intPDF(5)]=showme3D_PDF_rhoY_sk(p5,file,'g-',2);
figure(1)
hold on
figure(2)
hold on
figure(3)
hold on
figure(4)
hold on

[KE_av,DISS,ttime]=showme_KEandDISS(strcat(strcat('Frun_KE_av',num2str(num)),'.txt'),strcat(strcat('Frun_diss',num2str(num)),'.txt'),strcat(strcat('Frun_time',num2str(num)),'.txt'),0);

tr=KE_av(1)/DISS(1)

pt1=ttime(p1+1)/tr
pt2=ttime(p2+1)/tr
pt3=ttime(p3+1)/tr
pt4=ttime(p4+1)/tr
pt5=ttime(p5+1)/tr
pt6=ttime(p6+1)/tr


[x,y,Yscal,mass(6),intPDF(6)]=showme3D_PDF_rhoY_sk(p6,file,'c--',2);
figure(1)
legend(strcat('t/tr=',num2str(pt1)),strcat('t/tr=',num2str(pt2)),strcat('t/tr=',num2str(pt3)),strcat('t/tr=',num2str(pt4)),strcat('t/tr=',num2str(pt5)),strcat('t/tr=',num2str(pt6)))
title(strcat('Mass Fraction PDF with At=',num2str(At)),'FontSize',18)
ylabel('PDF','FontSize',18)
xlabel('rho*Y','FontSize',18)
hold off
figure(2)
legend(strcat('t/tr=',num2str(pt1)),strcat('t/tr=',num2str(pt2)),strcat('t/tr=',num2str(pt3)),strcat('t/tr=',num2str(pt4)),strcat('t/tr=',num2str(pt5)),strcat('t/tr=',num2str(pt6)))
title(strcat('x-Derivative of Mass Fraction PDF with At=',num2str(At)),'FontSize',18)
ylabel('PDF','FontSize',18)
xlabel('d rho*Y/dx','FontSize',18)
hold off
figure(3)
legend(strcat('t/tr=',num2str(pt1)),strcat('t/tr=',num2str(pt2)),strcat('t/tr=',num2str(pt3)),strcat('t/tr=',num2str(pt4)),strcat('t/tr=',num2str(pt5)),strcat('t/tr=',num2str(pt6)))
title(strcat('y-Derivative of Mass Fraction PDF with At=',num2str(At)),'FontSize',18)
ylabel('PDF','FontSize',18)
xlabel('d rho*Y/dy','FontSize',18)
hold off
figure(4)
legend(strcat('t/tr=',num2str(pt1)),strcat('t/tr=',num2str(pt2)),strcat('t/tr=',num2str(pt3)),strcat('t/tr=',num2str(pt4)),strcat('t/tr=',num2str(pt5)),strcat('t/tr=',num2str(pt6)))
title(strcat('z-Derivative of Mass Fraction PDF with At=',num2str(At)),'FontSize',18)
ylabel('PDF','FontSize',18)
xlabel('d rho*Y/dz','FontSize',18)
hold off

timer=[pt1 pt2 pt3 pt4 pt5 pt6]
mass
figure(5)
plot(timer,mass)
maxdiff=max(mass)-min(mass)
title(strcat('Total Mass (constant?)... maxdiff:  ', num2str(maxdiff)))
xlabel('t/tr')
ylabel('int(rhoY*PDF(rhoY)*delrhoY)')
timer=[pt1 pt2 pt3 pt4 pt5 pt6]
mass
figure(6)
plot(timer,intPDF)
maxdiff=max(intPDF)-min(intPDF)
title(strcat('Integral of PDF (1?)... maxdiff:  ', num2str(maxdiff)))
xlabel('t/tr')
ylabel('int(PDF(rhoY)*delrhoY)')
end
