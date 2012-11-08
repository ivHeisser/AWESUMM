function speciesmap_try

sz=65;

sz=sz+mod(sz,2)-1;

speccolormap=zeros(sz,3);

numr=10;
numb=10;
numg=sz-numb-numr;


speccolormap(1:numb,1) = (60/2+0)/255;
speccolormap(1:numb,2) = (80/2+55)/255;
speccolormap(1:numb,3) = (120/2+70)/255;

for i=1:numg
    speccolormap(numb+i,:) = ((i-1)/(numg-1)*225+25)/255;
end

speccolormap(numb+numg+1:sz,1) = (200/2+40)/255;
speccolormap(numb+numg+1:sz,2) = (100/2+20)/255;
speccolormap(numb+numg+1:sz,3) = (100/2+20)/255;

colormap(speccolormap);

%x=0:0.01:1;
%y=x;
%[xx,yy]=meshgrid(x,y);
%uu=exp(-((xx-0.2).^2+(yy-0.6).^2)/(0.1^2)) - exp(-((xx-0.7).^2+(yy-0.3).^2)/(0.2^2)) ;

%surf(xx,yy,uu)
%shading interp
%colorbar
%view(0,90)

end