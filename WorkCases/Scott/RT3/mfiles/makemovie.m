function makemovie
close all
filebase='plots/rt_grid';

set(gca, 'nextplot', 'replacechildren')
scrsz=get(0, 'ScreenSize')
%scrsz(3)=1280
%scrsz(4)=800
n=[0:25:9325];
%xshift=320;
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

movie2avi(G, [filebase, '.avi'], 'fps', 15)

close all
