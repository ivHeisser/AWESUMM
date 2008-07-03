function makemovie

set(gca, 'nextplot', 'replacechildren')

n=[0:100:9000];

for i=1:length(n)
    showme3DNEW('shallow_water_2d_rw_Re300.', n(i))
    G(i)=getframe(gcf);
    close all
    
end

movie2avi(G, 'rw_06272008_newvisc_Re300.avi')

close all
