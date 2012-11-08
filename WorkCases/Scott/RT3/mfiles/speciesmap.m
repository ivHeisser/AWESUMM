function speciesmap

sz=100;
insz=(sz-2)/2;

speccolormap=zeros(sz,3);

speccolormap(1,1) =  60/255;%((i-1)/(sz/4-1)*( 90- 60)+ 60)/255;
speccolormap(1,2) = 135/255;%((i-1)/(sz/4-1)*(192-135)+135)/255;
speccolormap(1,3) = 190/255;%((i-1)/(sz/4-1)*(146-190)+190)/255;
for i=1:insz
    speccolormap(i+1,1) = ((i-1)/(insz-1)*(250- 90)+ 90)/255;
    speccolormap(i+1,2) = ((i-1)/(insz-1)*(212-192)+192)/255;
    speccolormap(i+1,3) = ((i-1)/(insz-1)*( 64-146)+146)/255;
    
    speccolormap(i+1+insz,1) = ((i-1)/(insz-1)*(230-250)+250)/255;
    speccolormap(i+1+insz,2) = ((i-1)/(insz-1)*(115-212)+212)/255;
    speccolormap(i+1+insz,3) = ((i-1)/(insz-1)*(  0- 64)+ 64)/255;
end
speccolormap(end,1) = 164/255;%((i-1)/(sz/4-1)*(164-164)+164)/255;
speccolormap(end,2) =  40/255;%((i-1)/(sz/4-1)*( 40- 86)+ 86)/255;
speccolormap(end,3) =  40/255;%((i-1)/(sz/4-1)*( 40- 28)+ 28)/255;

speccolormap(insz-0:insz+0,1) =  255/255;%((i-1)/(sz/4-1)*(164-164)+164)/255;
speccolormap(insz-0:insz+0,2) =  255/255;%((i-1)/(sz/4-1)*( 40- 86)+ 86)/255;
speccolormap(insz-0:insz+0,3) =  255/255;%((i-1)/(sz/4-1)*( 40- 28)+ 28)/255;

speccolormap(insz+3:insz+3,1) =  255/255;%((i-1)/(sz/4-1)*(164-164)+164)/255;
speccolormap(insz+3:insz+3,2) =  255/255;%((i-1)/(sz/4-1)*( 40- 86)+ 86)/255;
speccolormap(insz+3:insz+3,3) =  255/255;%((i-1)/(sz/4-1)*( 40- 28)+ 28)/255;

colormap(speccolormap);

end
