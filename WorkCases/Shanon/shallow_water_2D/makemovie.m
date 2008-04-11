function makemovie

set(gca, 'nextplot', 'replacechildren')

n=[0:1:250];

for i=1:length(n)
    showme3DNEW('shallow_water_2d_CASE5.', n(i))
    G(i)=getframe(gcf);
    close all
    
end

movie2avi(G, 'CASE4BP.avi')

close all
