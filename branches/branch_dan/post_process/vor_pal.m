% Begin set up palette
for i = 1:3000
    ac = 0.5 + i/6000;
    palet(i,:) = [0 0 ac];
end
for i = 1:70
    ac = 0 + i/70;
    palet(i+3000,:) = [ac ac 1];
end
for j = 1:70
    bb = 1 - j/70;
    palet(j+3070,:) =[1 1 bb];
end
for j = 1:2
    %bc = 0 + j/20;
    palet(j+3140,:) =[1 1 0];
end
for jj = 1:2
    %dc = 1 - jj/20;
    palet(jj+3142,:) =[1 1 0];
end
for j = 1:70
    bc = 0 + j/70;
    palet(j+3144,:) =[1 1 bc];
end
for jj = 1:70
    dc = 1 - jj/70;
    ff = 1 - jj/140;
    palet(jj+3214,:) =[ff dc dc];
end
for kk = 1:3000
    bc = 0.5 + kk/6000;
    palet(kk+3284,:) =[bc 0 0];
end
colormap(palet);
% End set up palette
