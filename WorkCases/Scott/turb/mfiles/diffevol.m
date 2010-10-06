function diffevol
close all
figure
filebase='jtd4A3';
sti=0;
fni=500;
spi=100;
buffdist=10;%0.1;

nts=floor((fni-sti)/spi);

myAt=0.1;
mydelp=0.01;
numlines=9;
diffthresh=0.01;

devol=zeros(numlines,nts);

Xtop=(1-mydelp);
Xbot=mydelp;
Xtthresh=Xtop-(Xtop-Xbot)*diffthresh;
Xbthresh=Xbot+(Xtop-Xbot)*diffthresh;

myAt=myAt/(1.0-2.0*mydelp);
file=strcat(filebase,'.');

local_dir = pwd;
if isunix
    pl = '/';
else
    pl = '\';
end
global POSTPROCESS_DIR
POSTPROCESS_DIR = [pwd pl '..' pl '..' pl '..' pl '..' pl 'post_process'];

path(path,POSTPROCESS_DIR)
path(path,[POSTPROCESS_DIR pl 'sliceomatic'])
clear pl
cd(local_dir)

eps=0.0;
plot_type = 'surf';
j_range=[0 8];
bounds=[0];
az=0;
el=90;
slev=0.9;
x0=[0 0 0 2];
n0=[[0 1 1]' [0 1 -1]'];
spm='p';

mrkcl = 'k';
mrksz = 1.0;

if size(j_range,2) == 1                           % set j_min and j_max
    j_min=j_range;
    j_max=j_range;
elseif size(j_range,2) == 2
    j_min=j_range(1);
    j_max=j_range(2);
else
    j_min=0;
    j_max=8;%20;
end

maxcol=0.8;
numcolorints=ceil((abs(numlines)-1)/6);
rgbarray=zeros(numcolorints*6+1,3);
rgbarray(1,:)=[0 0 0];
for i=1:numcolorints
    curval=(numcolorints-i+1)/numcolorints*maxcol;
    rgbarray((i-1)*6+2,:)=[0 0 curval];
    rgbarray((i-1)*6+3,:)=[0 curval 0];
    rgbarray((i-1)*6+4,:)=[curval 0 0];
    rgbarray((i-1)*6+5,:)=[0 curval curval];
    rgbarray((i-1)*6+6,:)=[curval 0 curval];
    rgbarray((i-1)*6+7,:)=[curval curval 0];
end
szs=4:-2/abs(numlines):2;

cd('..')
sni=1;
times=zeros(1,nts);
curhi=zeros(1,numlines);
curlo=zeros(1,numlines);
for station_num=sti:spi:fni
    [u_var,x,y,z,nx,ny,nz,dim,time] ...
        =  inter3d(file,eps,bounds,'Density_rho',[j_min,j_max],station_num,spm);
    [u_var2,x,y,z,nx,ny,nz,dim,times(sni)] ...
        =  inter3d(file,eps,bounds,'Species_Scalar_1',[j_min,j_max],station_num,spm);
    u_var=u_var2./u_var;
    u_var=1.0./(1.0-(1.0+myAt)./(1.0-myAt)*(1.0-1.0./u_var));
    for j=1:numlines
        yind=min(max(round((length(y)-1)/(abs(numlines)-1)*(j-1))+1,1),length(y));
        %curhi(j)=min(x(u_var(yind,:,1)>Xtthresh & x'>curhi(j)));
        %curlo(j)=max(x(u_var(yind,:,1)<Xbthresh & x'<curlo(j)));
        curhi(j)=min(x(u_var(yind,:,1)>Xtthresh & x'>(curhi(j)-buffdist)));
        curlo(j)=max(x(u_var(yind,:,1)<Xbthresh & x'<(curlo(j)+buffdist)));
        %curhi(j)=min(x(u_var(yind,:,1)>Xtthresh));
        %curlo(j)=max(x(u_var(yind,:,1)<Xbthresh));
        devol(j,sni)=curhi(j)-curlo(j);
    end
    sni=sni+1;
end
cd('mfiles')

for j=1:numlines
    plot(times,devol(j,:),'Color',rgbarray(j,:),'LineWidth',szs(j))
    yind=min(max(round((length(y)-1)/(abs(numlines)-1)*(j-1))+1,1),length(y));
    centerline=y(yind);
    tempstr=strcat('y=',num2str(centerline));
    forleg(1:length(tempstr),j)=tempstr;
    hold on
end
hold off
legend(forleg','Location','BestOutside')
set(gca,'FontSize',16)
end



