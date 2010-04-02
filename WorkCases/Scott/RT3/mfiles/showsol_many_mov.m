close all
clear all

starti=0 %2010
deli=10
endi=560 %2780

plotcomp='Y'
filebase='Sc2'
cfilebase=filebase%'lodi'%
offset=0.5
yshift=0.0;
maxrat=1000;
At=0.1
delp=0.01
Fr=1.0
numlines=-9000;
T0=1.0
spm='p';
usetitle='Mass Fraction'

%savefilebase=['plots/movies/', filebase]
savefilebase='plots/movies/Ylines_Sc2'
    
set(gca, 'nextplot', 'replacechildren')
scrsz=get(0, 'ScreenSize')
xshift=320;
yshift=scrsz(4)/scrsz(3)*xshift;
newpos=[scrsz(1)+xshift/2,scrsz(2)+yshift/2,scrsz(3)-xshift,scrsz(4)-yshift]

cautomatic=0
cloperc=0.0
chiperc=0.0
cstarti=0%200
cdeli=10%deli
cendi=0
csymm=0;
cmean=0.0;

%truminval=-5.0;%0.86;
%trumaxval=5.0;%-1.0e-03;%0.7;
truminval=0.0;%0.86;
trumaxval=1.0;%-1.0e-03;%0.7;

if cautomatic == 1
for i=cstarti:cdeli:cendi
  [minval,maxval] = showsol(offset,yshift,maxrat,At,delp,Fr,T0,numlines,1,0,0,0,usetitle,spm,0,plotcomp,cfilebase,i);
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
ii=1
for i=starti:deli:endi
  [minval,maxval] = showsol(offset,yshift,maxrat,At,delp,Fr,T0,numlines,truminval,trumaxval,0,0,usetitle,spm,0,plotcomp,filebase,i);
  if i==starti
     truminval2=minval;
     trumaxval2=maxval;
  else
     truminval2=min(truminval2,minval);
     trumaxval2=max(trumaxval2,maxval);   
  end
    set(gcf,'Position',newpos)
    G(ii)=getframe(gcf);
    ii=ii+1;
    close all
    close all hidden
end

    movie2avi(G, [savefilebase, '_1.avi'], 'fps', 15)

truminval2
trumaxval2
