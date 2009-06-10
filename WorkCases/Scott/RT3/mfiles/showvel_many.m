starti=0
deli=25
endi=9325

filebase='rt'
xoffset=0.5
yshift=0.0;
maxrat=3;
numlines=5
xpts=100;
ypts=10;
usinj=1;
usethisj=2;
spm='s';
clo=1;
chi=0;

for i=starti:deli:endi
  showvel(filebase,i,xoffset,yshift,maxrat,numlines,xpts,ypts,usinj,usethisj,clo,chi,0,1,spm)
  close all
  close all hidden
end
