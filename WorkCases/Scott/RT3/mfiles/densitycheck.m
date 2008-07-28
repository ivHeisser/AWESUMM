function densitycheck(filenam,dosing)

dens=textread(filenam,'%f');
mysz=size(dens(:))
myn=round((mysz(1))^(1/3))
densplot=reshape(dens,myn,myn,myn);
figure(1)
if dosing
for i=1:myn
   contourf(densplot(:,:,i))
   disp(strcat(strcat(strcat('i=',num2str(i)),'/'),num2str(myn)))
   disp(strcat(strcat(strcat('  max=',num2str(max(max(densplot(:,:,i))))),'  min='),num2str(min(min(densplot(:,:,i))))))
   colorbar
   pause 
end
else
dens2plot=zeros(2*myn,2*myn,2*myn);
dens2plot(1:myn,1:myn,1:myn)=densplot(:,:,:);
dens2plot(myn+1:2*myn,1:myn,1:myn)=densplot(:,:,:);
dens2plot(myn+1:2*myn,myn+1:2*myn,1:myn)=densplot(:,:,:);
dens2plot(myn+1:2*myn,1:myn,myn+1:2*myn)=densplot(:,:,:);
dens2plot(1:myn,myn+1:2*myn,myn+1:2*myn)=densplot(:,:,:);
dens2plot(1:myn,myn+1:2*myn,1:myn)=densplot(:,:,:);
dens2plot(1:myn,1:myn,myn+1:2*myn)=densplot(:,:,:);
dens2plot(myn+1:2*myn,myn+1:2*myn,myn+1:2*myn)=densplot(:,:,:);

for i=1:2*myn
   contourf(dens2plot(:,:,i))
   disp(strcat(strcat(strcat('i=',num2str(i)),'/'),num2str(myn)))
   disp(strcat(strcat(strcat('  max=',num2str(max(max(dens2plot(:,:,i))))),'  min='),num2str(min(min(dens2plot(:,:,i))))))
   colorbar
   pause 
end
end
end
