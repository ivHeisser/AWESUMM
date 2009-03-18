starti=7000
deli=25
endi=9325

plotcomp='Y'
filebase='rt'
offset=0.05
At=0.5
delp=0.01
numlines=0
T0=1.0
spm='s';

cautomatic=1
cloperc=0.0
chiperc=0.0
cstarti=0
cdeli=1%deli
cendi=0

truminval=0.0;%0.86;
trumaxval=1.0e-03;%0.7;

if cautomatic == 1
for i=cstarti:cdeli:cendi
  [minval,maxval] = showsol(plotcomp,filebase,i,offset,At,delp,T0,numlines,1,0,spm);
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

for i=starti:deli:endi
  [minval,maxval] = showsol(plotcomp,filebase,i,offset,At,delp,T0,numlines,truminval,trumaxval,spm);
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
