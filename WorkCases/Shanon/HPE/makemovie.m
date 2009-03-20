function makemovie

set(gca, 'nextplot', 'replacechildren')

n=[0:1:200];

for i=1:length(n)
    showme3D_Shanon('hpe_noslip_10Reh_k10.', 1, 'eta', 1, 'U', 1, 'W', 0, 'P', 0, 0, 0, 0, 1, n(i))
    set(0, 'ShowHiddenHandles', 'on')
    G(i)=getframe(gcf);
    close all
    close all hidden
end

movie2avi(G, 'TempMovies/hpe_noslip_10Reh_k10.avi')

close all
