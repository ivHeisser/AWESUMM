starti=0
deli=5
endi=500

plotcomp='P'
filebase='flat'
offset=0
At=0.5
delp=0.01
numlines=5

cautomatic=1
cloperc=0.1
chiperc=0.1

truminval=0.985;
trumaxval=1.01;

if cautomatic == 1
for i=starti:deli:endi
  [minval,maxval] = showsol(plotcomp,filebase,i,offset,At,delp,numlines,1,0);
  if i==starti
     truminval=minval;
     trumaxval=maxval;
  else
     truminval=min(truminval,minval);
     trumaxval=max(trumaxval,maxval);   
  end
end
truminval= (trumaxval-truminval)*cloperc+truminval
truminval=-(trumaxval-truminval)*chiperc+trumaxval
end



for i=starti:deli:endi
  [minval,maxval] = showsol(plotcomp,filebase,i,offset,At,delp,numlines,truminval,trumaxval);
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
