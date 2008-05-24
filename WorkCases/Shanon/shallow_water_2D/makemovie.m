function makemovie

set(gca, 'nextplot', 'replacechildren')

n=[0:1:50];

for i=1:length(n)
    showme3DNEW('shallow_water_2d_CASE15.', n(i))
    G(i)=getframe(gcf);
    close all
    
end

movie2avi(G, 'CASE15.avi')

close all
