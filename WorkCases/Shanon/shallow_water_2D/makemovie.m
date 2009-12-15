function makemovie

set(gca, 'nextplot', 'replacechildren')

n=[1:30:9900];

for i=1:length(n)
    showme3D_Shanon('shallow_water_2d_incident_2.', 0, 10, 'k',1, 1, 'eta', 0,  'Ux', 0, 'Uy', 0, 'Mask', 0, 0, 0, 0, 0, n(i))
    %BP_error(n(i))
    set(0, 'ShowHiddenHandles', 'on')
    G(i)=getframe(gcf);
    close all
    close all hidden
end

movie2avi(G, 'swe_incident_2.avi')

close all
