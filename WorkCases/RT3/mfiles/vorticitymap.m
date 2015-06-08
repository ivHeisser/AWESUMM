function vorticitymap

sz=65;

sz=sz+mod(sz,2)-1;

vortcolormap=zeros(sz,3);

num=floor(sz/3);
if (sz-num)==1
    numb=num;
    numr=num;
    numg=num+1;
elseif (sz-num)==2
    numb=num;
    numr=num;
    numg=num;    
else
    numb=num+1;
    numr=num+1;
    numg=num;    
end
%numb=(sz)/5*2;    %gray gets 1/5
%numb=(sz-1)/8*3;  %gray gets 1/4
numb=(sz+1)/3;    %gray gets 1/3
%numb=(sz-1)/4;    %gray gets 1/2
numr=numb;
numg=sz-numb-numr;

for i=1:numb
    vortcolormap(i,1) = ((i-1)/(numb-1)*60+0)/255;
    vortcolormap(i,2) = ((i-1)/(numb-1)*80+55)/255;
    vortcolormap(i,3) = ((i-1)/(numb-1)*120+70)/255;
end
for i=1:numg
    %vortcolormap(numb+i,:) = ((i-1)/(numg-1)*225+25)/255;
    vortcolormap(numb+i,:) = ((i-1)/(numg-1)*175+25)/255;
end
for i=1:numr
    vortcolormap(numb+numg+i,1) = ((i-1)/(numr-1)*200+40)/255;
    vortcolormap(numb+numg+i,2) = ((i-1)/(numr-1)*100+20)/255;
    vortcolormap(numb+numg+i,3) = ((i-1)/(numr-1)*100+20)/255;
end
vortcolormap((sz+1)/2,1) = 250/255;
vortcolormap((sz+1)/2,2) = 212/255;
vortcolormap((sz+1)/2,3) =  64/255;

colormap(vortcolormap);

end
