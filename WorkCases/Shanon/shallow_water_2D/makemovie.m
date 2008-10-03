function makemovie

set(gca, 'nextplot', 'replacechildren')

n=[0:10:1500];

for i=1:length(n)
    showme3DNEW('shallow_water_2d_rw_na.', n(i))
    G(i)=getframe(gcf);
    close all
    
end

movie2avi(G, 'rw_07082008_na.avi')

close all
