function makemovie
clear all
close all
fb='LANL_MA11b_rho';
filebase=['plots/', fb]
savefilebase=['plots/movies/', fb]

set(gca, 'nextplot', 'replacechildren')
scrsz=get(0, 'ScreenSize')
%scrsz(3)=1280
%scrsz(4)=800
n=[0:10:1800];
%xshift=320;
xshift=320;
yshift=scrsz(4)/scrsz(3)*xshift;
newpos=[scrsz(1)+xshift/2,scrsz(2)+yshift/2,scrsz(3)-xshift,scrsz(4)-yshift]

G=moviein(length(n));
for i=1:length(n)
    i
    file=[filebase,'_', num2str(n(i)), '.fig'];
    open(file)
    set(gca,'ylim',[-3 3])
    set(gcf,'Position',newpos)
    %G(i)=getframe(gcf);
    
    saveas(gcf,[filebase,'_', num2str(n(i)), '.eps']);
    close all
    close all hidden
end 

%movie2avi(G, [savefilebase, '.avi'], 'fps', 15)

close all
