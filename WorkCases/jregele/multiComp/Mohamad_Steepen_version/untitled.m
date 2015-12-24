%% 
clc;clear;
I=10;
mov(1:I) = struct('cdata',[], 'colormap',[]);

for i=1:10

    animater_1D(i);
    drawnow;
    mov(i) = getframe(gcf);

end

movie2avi(mov(2:end), 'compare.avi');