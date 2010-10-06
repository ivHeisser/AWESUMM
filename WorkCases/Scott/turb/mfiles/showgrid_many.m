starti=1600;
deli=10;
endi=1800;

filebase='LANL_MA11b';
xoffset=0.0;
yshift=0.0;
maxrat=3;
clevs=10;  
jcs=1:clevs+1;
%jcs=[1 3 6 9]
spm='p';

for i=starti:deli:endi
  showgrid(xoffset,yshift,maxrat,clevs,jcs,0,1,spm,0,filebase,i)
  close all
  close all hidden
end
