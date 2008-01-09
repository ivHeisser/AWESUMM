function allPDFs

sz3=3;
sz2=2.5;
sz32=2;
%-----------------------------------------------------------------
% rhoY-init
%-----------------------------------------------------------------
[x,y,Yscal]=showme3D_PDF_rho_sk2(0,'test_rhoY_Atp1.','r',sz3,501,1);
figure(1)
subplot(2,2,1)
hold on
figure(2)
subplot(2,2,1)
hold on

[x,y,Yscal]=showme3D_PDF_rhoY_sk2(0,'test_rhoY_Atp1.','r',sz3,501,1);
figure(1)
subplot(2,2,2)
hold on
figure(2)
subplot(2,2,2)
hold on

[x,y,Yscal]=showme3D_PDF_Y_sk2(0,'test_rhoY_Atp1.','r',sz3,501,1);
figure(1)
subplot(2,2,3)
hold on
figure(2)
subplot(2,2,3)
hold on

[x,y,Yscal]=showme3D_PDF_X_sk2(0,'test_rhoY_Atp1.','r',sz3,501,0.1,1);
figure(1)
subplot(2,2,4)
hold on
figure(2)
subplot(2,2,4)
hold on

[x,y,Yscal]=showme3D_PDF_rho_sk2(0,'test_rhoY_Atp5.','g',sz2,501,1);
figure(1)
subplot(2,2,1)
hold on
figure(2)
subplot(2,2,1)
hold on

[x,y,Yscal]=showme3D_PDF_rhoY_sk2(0,'test_rhoY_Atp5.','g',sz2,501,1);
figure(1)
subplot(2,2,2)
hold on
figure(2)
subplot(2,2,2)
hold on

[x,y,Yscal]=showme3D_PDF_Y_sk2(0,'test_rhoY_Atp5.','g',sz2,501,1);
figure(1)
subplot(2,2,3)
hold on
figure(2)
subplot(2,2,3)
hold on

[x,y,Yscal]=showme3D_PDF_X_sk2(0,'test_rhoY_Atp5.','g',sz2,501,0.5,1);
figure(1)
subplot(2,2,4)
hold on
figure(2)
subplot(2,2,4)
hold on

[x,y,Yscal]=showme3D_PDF_rho_sk2(0,'test_rhoY_Atp8.','b',sz32,501,1);
figure(1)
subplot(2,2,1)
hold on
figure(2)
subplot(2,2,1)
hold on

[x,y,Yscal]=showme3D_PDF_rhoY_sk2(0,'test_rhoY_Atp8.','b',sz32,501,1);
figure(1)
subplot(2,2,2)
hold on
figure(2)
subplot(2,2,2)
hold on

[x,y,Yscal]=showme3D_PDF_Y_sk2(0,'test_rhoY_Atp8.','b',sz32,501,1);
figure(1)
subplot(2,2,3)
hold on
figure(2)
subplot(2,2,3)
hold on

[x,y,Yscal]=showme3D_PDF_X_sk2(0,'test_rhoY_Atp8.','b',sz32,501,0.8,1);
figure(1)
subplot(2,2,4)
hold on
figure(2)
subplot(2,2,4)
hold on

%-----------------------------------------------------------------
% rho-init
%-----------------------------------------------------------------
[x,y,Yscal]=showme3D_PDF_rho_sk2(0,'test_rho_Atp1.','r',sz3,501,3);
figure(3)
subplot(2,2,1)
hold on
figure(4)
subplot(2,2,1)
hold on

[x,y,Yscal]=showme3D_PDF_rhoY_sk2(0,'test_rho_Atp1.','r',sz3,501,3);
figure(3)
subplot(2,2,2)
hold on
figure(4)
subplot(2,2,2)
hold on

[x,y,Yscal]=showme3D_PDF_Y_sk2(0,'test_rho_Atp1.','r',sz3,501,3);
figure(3)
subplot(2,2,3)
hold on
figure(4)
subplot(2,2,3)
hold on

[x,y,Yscal]=showme3D_PDF_X_sk2(0,'test_rho_Atp1.','r',sz3,501,0.1,3);
figure(3)
subplot(2,2,4)
hold on
figure(4)
subplot(2,2,4)
hold on

[x,y,Yscal]=showme3D_PDF_rho_sk2(0,'test_rho_Atp5.','g',sz2,501,3);
figure(3)
subplot(2,2,1)
hold on
figure(4)
subplot(2,2,1)
hold on

[x,y,Yscal]=showme3D_PDF_rhoY_sk2(0,'test_rho_Atp5.','g',sz2,501,3);
figure(3)
subplot(2,2,2)
hold on
figure(4)
subplot(2,2,2)
hold on

[x,y,Yscal]=showme3D_PDF_Y_sk2(0,'test_rho_Atp5.','g',sz2,501,3);
figure(3)
subplot(2,2,3)
hold on
figure(4)
subplot(2,2,3)
hold on

[x,y,Yscal]=showme3D_PDF_X_sk2(0,'test_rho_Atp5.','g',sz2,501,0.5,3);
figure(3)
subplot(2,2,4)
hold on
figure(4)
subplot(2,2,4)
hold on

[x,y,Yscal]=showme3D_PDF_rho_sk2(0,'test_rho_Atp8.','b',sz32,501,3);
figure(3)
subplot(2,2,1)
hold on
figure(4)
subplot(2,2,1)
hold on

[x,y,Yscal]=showme3D_PDF_rhoY_sk2(0,'test_rho_Atp8.','b',sz32,501,3);
figure(3)
subplot(2,2,2)
hold on
figure(4)
subplot(2,2,2)
hold on

[x,y,Yscal]=showme3D_PDF_Y_sk2(0,'test_rho_Atp8.','b',sz32,501,3);
figure(3)
subplot(2,2,3)
hold on
figure(4)
subplot(2,2,3)
hold on

[x,y,Yscal]=showme3D_PDF_X_sk2(0,'test_rho_Atp8.','b',sz32,501,0.8,3);
figure(3)
subplot(2,2,4)
hold on
figure(4)
subplot(2,2,4)
hold on

%-----------------------------------------------------------------
% Y-init
%-----------------------------------------------------------------
[x,y,Yscal]=showme3D_PDF_rho_sk2(0,'test_Y_Atp1.','r',sz3,501,5);
figure(5)
subplot(2,2,1)
hold on
figure(6)
subplot(2,2,1)
hold on

[x,y,Yscal]=showme3D_PDF_rhoY_sk2(0,'test_Y_Atp1.','r',sz3,501,5);
figure(5)
subplot(2,2,2)
hold on
figure(6)
subplot(2,2,2)
hold on

[x,y,Yscal]=showme3D_PDF_Y_sk2(0,'test_Y_Atp1.','r',sz3,501,5);
figure(5)
subplot(2,2,3)
hold on
figure(6)
subplot(2,2,3)
hold on

[x,y,Yscal]=showme3D_PDF_X_sk2(0,'test_Y_Atp1.','r',sz3,501,0.1,5);
figure(5)
subplot(2,2,4)
hold on
figure(6)
subplot(2,2,4)
hold on

[x,y,Yscal]=showme3D_PDF_rho_sk2(0,'test_Y_Atp5.','g',sz2,501,5);
figure(5)
subplot(2,2,1)
hold on
figure(6)
subplot(2,2,1)
hold on

[x,y,Yscal]=showme3D_PDF_rhoY_sk2(0,'test_Y_Atp5.','g',sz2,501,5);
figure(5)
subplot(2,2,2)
hold on
figure(6)
subplot(2,2,2)
hold on

[x,y,Yscal]=showme3D_PDF_Y_sk2(0,'test_Y_Atp5.','g',sz2,501,5);
figure(5)
subplot(2,2,3)
hold on
figure(6)
subplot(2,2,3)
hold on

[x,y,Yscal]=showme3D_PDF_X_sk2(0,'test_Y_Atp5.','g',sz2,501,0.5,5);
figure(5)
subplot(2,2,4)
hold on
figure(6)
subplot(2,2,4)
hold on

[x,y,Yscal]=showme3D_PDF_rho_sk2(0,'test_Y_Atp8.','b',sz32,501,5);
figure(5)
subplot(2,2,1)
hold on
figure(6)
subplot(2,2,1)
hold on

[x,y,Yscal]=showme3D_PDF_rhoY_sk2(0,'test_Y_Atp8.','b',sz32,501,5);
figure(5)
subplot(2,2,2)
hold on
figure(6)
subplot(2,2,2)
hold on

[x,y,Yscal]=showme3D_PDF_Y_sk2(0,'test_Y_Atp8.','b',sz32,501,5);
figure(5)
subplot(2,2,3)
hold on
figure(6)
subplot(2,2,3)
hold on

[x,y,Yscal]=showme3D_PDF_X_sk2(0,'test_Y_Atp8.','b',sz32,501,0.8,5);
figure(5)
subplot(2,2,4)
hold on
figure(6)
subplot(2,2,4)
hold on

%-----------------------------------------------------------------
% MolFrac-init
%-----------------------------------------------------------------
[x,y,Yscal]=showme3D_PDF_rho_sk2(0,'test_X_Atp1.','r',sz3,501,7);
figure(7)
subplot(2,2,1)
hold on
figure(8)
subplot(2,2,1)
hold on

[x,y,Yscal]=showme3D_PDF_rhoY_sk2(0,'test_X_Atp1.','r',sz3,501,7);
figure(7)
subplot(2,2,2)
hold on
figure(8)
subplot(2,2,2)
hold on

[x,y,Yscal]=showme3D_PDF_Y_sk2(0,'test_X_Atp1.','r',sz3,501,7);
figure(7)
subplot(2,2,3)
hold on
figure(8)
subplot(2,2,3)
hold on

[x,y,Yscal]=showme3D_PDF_X_sk2(0,'test_X_Atp1.','r',sz3,501,0.1,7);
figure(7)
subplot(2,2,4)
hold on
figure(8)
subplot(2,2,4)
hold on

[x,y,Yscal]=showme3D_PDF_rho_sk2(0,'test_X_Atp5.','g',sz2,501,7);
figure(7)
subplot(2,2,1)
hold on
figure(8)
subplot(2,2,1)
hold on

[x,y,Yscal]=showme3D_PDF_rhoY_sk2(0,'test_X_Atp5.','g',sz2,501,7);
figure(7)
subplot(2,2,2)
hold on
figure(8)
subplot(2,2,2)
hold on

[x,y,Yscal]=showme3D_PDF_Y_sk2(0,'test_X_Atp5.','g',sz2,501,7);
figure(7)
subplot(2,2,3)
hold on
figure(8)
subplot(2,2,3)
hold on

[x,y,Yscal]=showme3D_PDF_X_sk2(0,'test_X_Atp5.','g',sz2,501,0.5,7);
figure(7)
subplot(2,2,4)
hold on
figure(8)
subplot(2,2,4)
hold on

[x,y,Yscal]=showme3D_PDF_rho_sk2(0,'test_X_Atp8.','b',sz32,501,7);
figure(7)
subplot(2,2,1)
hold on
figure(8)
subplot(2,2,1)
hold on

[x,y,Yscal]=showme3D_PDF_rhoY_sk2(0,'test_X_Atp8.','b',sz32,501,7);
figure(7)
subplot(2,2,2)
hold on
figure(8)
subplot(2,2,2)
hold on

[x,y,Yscal]=showme3D_PDF_Y_sk2(0,'test_X_Atp8.','b',sz32,501,7);
figure(7)
subplot(2,2,3)
hold on
figure(8)
subplot(2,2,3)
hold on

[x,y,Yscal]=showme3D_PDF_X_sk2(0,'test_X_Atp8.','b',sz32,501,0.8,7);
figure(7)
subplot(2,2,4)
hold on
figure(8)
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
legend('At=0.1 (rho-symm)','At=0.5 (rho-symm)','At=0.8 (rho-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off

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
legend('At=0.1 (Y-symm)','At=0.5 (Y-symm)','At=0.8 (Y-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off

figure(6)
legend('At=0.1 (Y-symm)','At=0.5 (Y-symm)','At=0.8 (Y-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off

figure(7)
legend('At=0.1 (X-symm)','At=0.5 (X-symm)','At=0.8 (X-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off

figure(8)
legend('At=0.1 (X-symm)','At=0.5 (X-symm)','At=0.8 (X-symm)')
subplot(2,2,1)
hold off
subplot(2,2,2)
hold off
subplot(2,2,3)
hold off
subplot(2,2,4)
hold off

end

