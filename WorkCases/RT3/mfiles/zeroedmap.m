function zeroedmap

sz=64;

speccolormap=zeros(sz,3);

for i=1:16
    speccolormap(i,1)    = ((i-1)/(16-1)*( 90- 60)+ 60)/255;
    speccolormap(i,2)    = ((i-1)/(16-1)*(192-135)+135)/255;
    speccolormap(i,3)    = ((i-1)/(16-1)*(146-190)+190)/255;

    speccolormap(i+16,1) = ((i-1)/(16-1)*(250- 90)+ 90)/255;
    speccolormap(i+16,2) = ((i-1)/(16-1)*(212-192)+192)/255;
    speccolormap(i+16,3) = ((i-1)/(16-1)*( 64-146)+146)/255;

    speccolormap(i+32,1) = ((i-1)/(16-1)*(180-250)+250)/255;
    speccolormap(i+32,2) = ((i-1)/(16-1)*( 80-212)+212)/255;
    speccolormap(i+32,3) = ((i-1)/(16-1)*( 40- 64)+ 64)/255;

    speccolormap(i+48,1) = ((i-1)/(16-1)*(164-180)+180)/255;
    speccolormap(i+48,2) = ((i-1)/(16-1)*( 40- 80)+ 80)/255;
    speccolormap(i+48,3) = ((i-1)/(16-1)*( 40- 40)+ 40)/255;
end
speccolormap(32:33,:) = 1;

colormap(speccolormap);

end