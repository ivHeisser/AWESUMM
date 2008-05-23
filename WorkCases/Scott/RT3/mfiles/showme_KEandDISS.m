function [KE_av,DISS,ttime]=showme_KEandDISS(filenamKE,filenamDISS,filenamt,plotem)
%KE_av=readvar(filenamKE)
%DISS=readvar(filenamDISS);

KE_av=textread(filenamKE,'%f');
DISS=textread(filenamDISS,'%f');
%ttime=textread(filenamt,'%f');
ttime=textread(filenamt,'%f');
if (plotem==1) 
figure(1)
plot(ttime/KE_av(1)*DISS(1),KE_av)
figure(2) 
plot(ttime/KE_av(1)*DISS(1),DISS)
figure(1)
plot(KE_av)
figure(2)
plot(DISS)
end
tr=KE_av(1)/DISS(1)


function [res]=readvar(filenam)

   ff1=filenam;
   fid=fopen(ff1,'r','n');
%   dummyInt=fread(fid,1,'float64');
   res=fread(fid,13);%,'double');
   stfid=fclose(fid) ;
end
end
