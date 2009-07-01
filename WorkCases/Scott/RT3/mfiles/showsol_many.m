starti=1605
deli=5
endi=1605

plotcomp='rho'
filebase='rtbig'
cfilebase=filebase%'lodi'%
offset=0.0
yshift=0.0;
maxrat=3;
At=0.5
delp=0.01
Fr=3.0
numlines=0;
T0=1.0
spm='s';
usetitle='Density'

cautomatic=1
cloperc=0.0
chiperc=0.0
cstarti=0%200
cdeli=10%deli
cendi=0
csymm=0;
cmean=0.0;

truminval=0.08;%0.86;
trumaxval=-0.08;%-1.0e-03;%0.7;

if cautomatic == 1
for i=cstarti:cdeli:cendi
  [minval,maxval] = showsol(plotcomp,cfilebase,i,offset,yshift,maxrat,At,delp,Fr,T0,numlines,1,0,0,1,usetitle,spm);
  close all
  close all hidden
  if i==cstarti
     truminval=minval;
     trumaxval=maxval;
  else
     truminval=min(truminval,minval);
     trumaxval=max(trumaxval,maxval);
  end
end
truminval= (trumaxval-truminval)*cloperc+truminval;
trumaxval=-(trumaxval-truminval)*chiperc+trumaxval;
end

if csymm==1
mxabstru=max(abs(trumaxval-cmean),abs(truminval-cmean));
truminval=cmean-mxabstru;
trumaxval=cmean+mxabstru;
end

for i=starti:deli:endi
  [minval,maxval] = showsol(plotcomp,filebase,i,offset,yshift,maxrat,At,delp,Fr,T0,numlines,truminval,trumaxval,0,1,usetitle,spm);
  close all
  close all hidden
  if i==starti
     truminval2=minval;
     trumaxval2=maxval;
  else
     truminval2=min(truminval2,minval);
     trumaxval2=max(trumaxval2,maxval);   
  end
end

truminval2
trumaxval2
