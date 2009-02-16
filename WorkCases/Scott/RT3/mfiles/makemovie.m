function makemovie
close all
filebase='plots/truhumptest3_dP';

set(gca, 'nextplot', 'replacechildren')
scrsz=get(0, 'ScreenSize')
n=[0:1:115];
xshift=320;
yshift=scrsz(4)/scrsz(3)*xshift;
newpos=[scrsz(1)+xshift/2,scrsz(2)+yshift/2,scrsz(3)-xshift,scrsz(4)-yshift]

for i=1:length(n)
    file=[filebase,'_', num2str(n(i)), '.fig'];
    open(file)
    set(gcf,'Position',newpos)
    G(i)=getframe(gcf);
    close all
    close all hidden
end 

movie2avi(G, [filebase, '8.avi'], 'fps', 15)

close all
