starti=0;
deli=25;
endi=9325;

filebase='rt';
xoffset=0.0;
yshift=0.0;
clevs=10;  
jcs=1:clevs+1;
%jcs=[1 3 6 9]
spm='s';

for i=starti:deli:endi
  showgrid(filebase,i,xoffset,yshift,clevs,jcs,0,spm)
  close all
  close all hidden
end
