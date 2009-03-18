starti=0
deli=25
endi=9325

filebase='rt'
xoffset=0.5
numlines=5
xpts=100;
ypts=10;
spm='s';

for i=starti:deli:endi
  showvel(filebase,i,xoffset,numlines,xpts,ypts,spm)
  close all
  close all hidden
end
