function makemovie

set(gca, 'nextplot', 'replacechildren')
scrsz=get(0, 'ScreenSize');
n=[0:5:125];

for i=1:length(n)
    file=['hpe_adaptiveVertRe.', num2str(n(i)), '_123.fig'];
    %figure('Position', [1 scrsz(4) scrsz(3) scrsz(4)])
    %hold on
    open(file)
    hold off
    G(i)=getframe(gcf);
    close all
    close all hidden
end

movie2avi(G, 'hpe_adaptiveVertRe.avi', 'keyframe', .01, 'compression', 'Cinepak')

close all

