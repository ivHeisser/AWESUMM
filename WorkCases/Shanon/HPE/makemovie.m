function makemovie

set(gca, 'nextplot', 'replacechildren')

n=[1:1:65];

for i=1:length(n)
    %showme3D_Shanon('hpe_wind_2d_bp_test3.', 0, 10, 'k',1, 1, 'U', 0, 'U', 0, 'W', 0, 'P', 0, 0, 0, 0, 0, n(i))
    BP_error(n(i))
    set(0, 'ShowHiddenHandles', 'on')
    G(i)=getframe(gcf);
    close all
    close all hidden
end

%movie2avi(G, 'TempMovies/errconv_slip_na4.avi')

close all
