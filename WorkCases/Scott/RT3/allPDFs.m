function allPDFs

figure(1)
[x,y,Yscal]=showme3D_PDF_rho_sk(0,'test_rhoY_Atp1.','r',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on




figure(2)
[x,y,Yscal]=showme3D_PDF_rhoY_sk(0,'test_rhoY_Atp1.','r',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(3)
[x,y,Yscal]=showme3D_PDF_Y_sk(0,'test_rhoY_Atp1.','r',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(1)
[x,y,Yscal]=showme3D_PDF_rho_sk(0,'test_rhoY_Atp5.','g',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(2)
[x,y,Yscal]=showme3D_PDF_rhoY_sk(0,'test_rhoY_Atp5.','g',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(3)
[x,y,Yscal]=showme3D_PDF_Y_sk(0,'test_rhoY_Atp5.','g',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(1)
[x,y,Yscal]=showme3D_PDF_rho_sk(0,'test_rhoY_Atp8.','b',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(2)
[x,y,Yscal]=showme3D_PDF_rhoY_sk(0,'test_rhoY_Atp8.','b',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(3)
[x,y,Yscal]=showme3D_PDF_Y_sk(0,'test_rhoY_Atp8.','b',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on



figure(1)
legend('At=0.1 (rhoY-symm)','At=0.5 (rhoY-symm)','At=0.8 (rhoY-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off


figure(2)
legend('At=0.1 (rhoY-symm)','At=0.5 (rhoY-symm)','At=0.8 (rhoY-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off


figure(3)
legend('At=0.1 (rhoY-symm)','At=0.5 (rhoY-symm)','At=0.8 (rhoY-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off



figure(4)
[x,y,Yscal]=showme3D_PDF_rho_sk(0,'test_rho_Atp1.','r',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on




figure(5)
[x,y,Yscal]=showme3D_PDF_rhoY_sk(0,'test_rho_Atp1.','r',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(6)
[x,y,Yscal]=showme3D_PDF_Y_sk(0,'test_rho_Atp1.','r',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(4)
[x,y,Yscal]=showme3D_PDF_rho_sk(0,'test_rho_Atp5.','g',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(5)
[x,y,Yscal]=showme3D_PDF_rhoY_sk(0,'test_rho_Atp5.','g',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(6)
[x,y,Yscal]=showme3D_PDF_Y_sk(0,'test_rho_Atp5.','g',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(4)
[x,y,Yscal]=showme3D_PDF_rho_sk(0,'test_rho_Atp8.','b',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(5)
[x,y,Yscal]=showme3D_PDF_rhoY_sk(0,'test_rho_Atp8.','b',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(6)
[x,y,Yscal]=showme3D_PDF_Y_sk(0,'test_rho_Atp8.','b',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on



figure(4)
legend('At=0.1 (rho-symm)','At=0.5 (rho-symm)','At=0.8 (rho-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off


figure(5)
legend('At=0.1 (rho-symm)','At=0.5 (rho-symm)','At=0.8 (rho-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off


figure(6)
legend('At=0.1 (rho-symm)','At=0.5 (rho-symm)','At=0.8 (rho-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off



figure(7)
[x,y,Yscal]=showme3D_PDF_rho_sk(0,'test_Y_Atp1.','r',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on




figure(8)
[x,y,Yscal]=showme3D_PDF_rhoY_sk(0,'test_Y_Atp1.','r',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(9)
[x,y,Yscal]=showme3D_PDF_Y_sk(0,'test_Y_Atp1.','r',3);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(7)
[x,y,Yscal]=showme3D_PDF_rho_sk(0,'test_Y_Atp5.','g',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(8)
[x,y,Yscal]=showme3D_PDF_rhoY_sk(0,'test_Y_Atp5.','g',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(9)
[x,y,Yscal]=showme3D_PDF_Y_sk(0,'test_Y_Atp5.','g',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(7)
[x,y,Yscal]=showme3D_PDF_rho_sk(0,'test_Y_Atp8.','b',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(8)
[x,y,Yscal]=showme3D_PDF_rhoY_sk(0,'test_Y_Atp8.','b',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on


figure(9)
[x,y,Yscal]=showme3D_PDF_Y_sk(0,'test_Y_Atp8.','b',2);
subplot(2,2,1)
hold on
subplot(2,2,2)
hold on
subplot(2,2,3)
hold on
subplot(2,2,4)
hold on



figure(7)
legend('At=0.1 (Y-symm)','At=0.5 (Y-symm)','At=0.8 (Y-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off

figure(8)
legend('At=0.1 (Y-symm)','At=0.5 (Y-symm)','At=0.8 (Y-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off


figure(9)
legend('At=0.1 (Y-symm)','At=0.5 (Y-symm)','At=0.8 (Y-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off


end

