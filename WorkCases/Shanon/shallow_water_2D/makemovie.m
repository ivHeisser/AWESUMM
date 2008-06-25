function makemovie

set(gca, 'nextplot', 'replacechildren')

n=[0:10:590];

for i=1:length(n)
    showme3DNEW('shallow_water_2d_rw.', n(i))
    G(i)=getframe(gcf);
    close all
    
end

movie2avi(G, 'rw.avi')

close all
