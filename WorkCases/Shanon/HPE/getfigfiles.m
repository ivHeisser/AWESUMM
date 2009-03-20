function getfigfiles

%set(gca, 'nextplot', 'replacechildren')

n=[0:2:400];

for i=1:length(n)
    showme3D_Shanon('hpe_anal.', 1, 'eta', 0, 'U', 1, 'W', 0, 'P', 0, 0, 0, 0, 0, n(i))
%    G(i)=getframe(gcf);
    close all
    close all hidden
end

%movie2avi(G, 'hpe.avi')

close all
