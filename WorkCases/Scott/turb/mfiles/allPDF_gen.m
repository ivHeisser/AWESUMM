function allPDF_gen(file,iter,pparam,sz3,nbins)

%sz3=3;
%sz2=2.5;
%sz32=2;

%sz3=2;
%pparam='r';
%nbins=101;
fignum=1;
slogyit=0;
dlogyit=1;

[x,y,Yscal]=showme3D_PDF_rho_sk2(iter,file,pparam,sz3,nbins,fignum,slogyit,dlogyit);
figure(1)
subplot(2,2,1)
hold on
figure(2)
subplot(2,2,1)
hold on

[x,y,Yscal]=showme3D_PDF_rhoY_sk2(iter,file,pparam,sz3,nbins,fignum,slogyit,dlogyit);
figure(1)
subplot(2,2,2)
hold on
figure(2)
subplot(2,2,2)
hold on

[x,y,Yscal]=showme3D_PDF_Y_sk2(iter,file,pparam,sz3,nbins,fignum,slogyit,dlogyit);
figure(1)
subplot(2,2,3)
hold on
figure(2)
subplot(2,2,3)
hold on

[x,y,Yscal]=showme3D_PDF_X_sk2(iter,file,pparam,sz3,nbins,0.5,0.001,fignum,slogyit,dlogyit);
figure(1)
subplot(2,2,4)
hold on
figure(2)
subplot(2,2,4)
hold on

end

