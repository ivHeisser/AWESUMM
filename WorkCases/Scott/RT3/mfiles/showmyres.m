function showmyres(filebase)
close all

xmin= 100;
xmax=-100;
ymin= 100;
ymax=-100;

filename = strcat('../results/',filebase,'.p0.res.myres')
showvar = 5;  %1-rho, 2-P, 3-Y, 4-u, 5-v, 6-w
plotsz=16;
dimtoslice=3;
sliceval=0.5;
flipxy=1;

fid = fopen(filename);
C0 = textscan(fid,'%n',3);
mydat=cell2mat(C0(:));
dim=mydat(1);
np=mydat(2);
nwlt=mydat(3);

if dim==2
   coordinds=[1+flipxy 2-flipxy 0];
else
   switch dimtoslice
      case 1
         coordinds=[2+flipxy 3-flipxy 1];
      case 2
         coordinds=[3-2*flipxy 1+2*flipxy 2];
      case 3
         coordinds=[1+flipxy 2-flipxy 3];
   end
end

for i=1:2*dim+3
   C0 = textscan(fid,'%n',nwlt);
   switch i
      case coordinds(1)
         x=cell2mat(C0(:));
      case coordinds(2)
         y=cell2mat(C0(:));
      case coordinds(3)
         z=cell2mat(C0(:));
      case dim+showvar
         u=cell2mat(C0(:));
   end
end
fclose(fid);

if dim==3
   mask=abs(z-sliceval)<1.0e-10;
else
   mask=ones(size(x));
end

if sum(mask)>0
xmin=min(x(mask));
xmax=max(x(mask));
ymin=min(y(mask));
ymax=max(y(mask));
scatter(x(mask),y(mask),plotsz,u(mask),'o','filled')
hold on
end

for i=1:np-1

filename = strcat('../results/',filebase,'.p',num2str(i),'.res.myres')

fid = fopen(filename);
C0 = textscan(fid,'%n',3);
mydat=cell2mat(C0(:));
nwlt=mydat(3);

for i=1:2*dim+3
   C0 = textscan(fid,'%n',nwlt);
   switch i
      case coordinds(1)
         x=cell2mat(C0(:));
      case coordinds(2)
         y=cell2mat(C0(:));
      case coordinds(3)
         z=cell2mat(C0(:));
      case dim+showvar
         u=cell2mat(C0(:));
   end
end
fclose(fid);

if dim==3
   mask=abs(z-sliceval)<1.0e-10;
else
   mask=ones(size(x));
end

if sum(mask)>0
xmin=min(xmin,min(x(mask)));
xmax=max(xmax,max(x(mask)));
ymin=min(ymin,min(y(mask)));
ymax=max(ymax,max(y(mask)));
scatter(x(mask),y(mask),plotsz,u(mask),'o','filled')
hold on
end
end
hold off
colorbar
set(gca,'PlotBoxAspectRatio',[xmax-xmin,ymax-ymin,1])
set(gca,'FontSize',16)
