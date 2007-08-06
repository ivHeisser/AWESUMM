function output = plotExplosion(filename,file,plot_component,dt,iStart,iEnd,step)

plot_component
local_dir = pwd
if isunix
    pl = '/'
else
    pl = '\'; %'
end
global POSTPROCESS_DIR
POSTPROCESS_DIR = '/home/jregele/work/projects/svn_wlt/jonathan/post_process'
%POSTPROCESS_DIR = [pwd pl 'post_process'];
path(path,POSTPROCESS_DIR)
%path(path,[POSTPROCESS_DIR pl 'sliceomatic'])
clear pl
cd(local_dir)

eps=0.0;
bounds=[0];
j_max=20;

nQ = 16;
idt = max(floor((iEnd-iStart)/nQ),1);
idt = min((iEnd-iStart),idt)
%pause
%Start loop over output files
idx=0;
iCount = 0;
iStep = 1;
tMin=iStart*dt;

i=0;
for station_num=iStart:step:iEnd
    i = i+1;
    iCount = iCount+step;
    time(i) = station_num*dt;
    % Start reading file
    hdr_len =0;
    form = 0; %this will be set in read_asciihdr()
    file
    [hdr_len,form,endianness] = read_asciihdr(file,station_num)
    if  strcmp(plot_component,'MassFraction')
       [fuel,xOut,yOut,zOut,nx,ny,nz,dim]=  inter3d(file,eps,bounds,'Fuel',j_max,station_num,form,endianness);
       [rho,xOut,yOut,zOut,nx,ny,nz,dim]=  inter3d(file,eps,bounds,'Density',j_max,station_num,form,endianness);
       u=fuel./rho;
    else
        [u,xOut,yOut,zOut,nx,ny,nz,dim]=  inter3d(file,eps,bounds,plot_component,j_max,station_num,form,endianness);
        
    end
    P(i,1:nx) = u(1:nx);
    if(iCount == idt)
        iCount=0;
        [rho,xOut,yOut,zOut,nx,ny,nz,dim]=  inter3d(file,eps,bounds,'Density',j_max,station_num,form,endianness);
        [rhoU,xOut,yOut,zOut,nx,ny,nz,dim]=  inter3d(file,eps,bounds,'X-Momentum',j_max,station_num,form,endianness);
        Ux(iStep,1:nx) = rhoU(1:nx)./rho(1:nx);
        timeQ(iStep)=time(i);

        iStep = iStep+1;
    end
end
tMax=time(i);
%scale = (tMax-tMin);

%mycontourf(xOut,time,P)
%mycolorbar('vert');

 P = max(0,P);
 contourf(xOut,time,P,[0:.1:15],'LineColor','none')
% contourf(xOut,time,P,128,'LineColor','none')
 colorbar




fid = fopen(filename, 'r');
  if (fid == -1) 
    error('read error: cannot open file for reading');
  else
  
    [A,count]=fscanf(fid, '%e  %e\n', [2 inf]) ;

    fclose(fid);

    i=1;
    tLocal=0;
    tLocalMax=max(A(2,:));
    tMax = min(tMax,tLocalMax);

    while (tLocal<=tMax & i<=length(A(2,:)))
        tLocal=A(2,i);
        x(i) = A(1,i);
        t(i) = A(2,i);
        i=i+1;
    end
    length(x)
    length(t)

    tMax = max(t)

    hold on
    plot(x,t,'.k','markersize',1)
    xlabel('x', 'fontsize',16)
    ylabel('t','fontsize',16)
    name = [plot_component,' X-t Diagram'];
    title(name,'fontsize',18)
    hold off

    
    
    
    
    xMin = min(x);
    xMax = max(x);
    yMin = tMin;
    yMax = tMax;
    axis([xMin xMax yMin yMax]);

  end

  % Plot Vector field
  timeQ
  itime=length(timeQ);

  dx=(max(xOut)-min(xOut))/nx;
  ixMax=(xMax-xMin)/dx;
  idx=floor(ixMax/nQ)
  ixMax = idx*nQ
  x=xOut(1:idx:ixMax)

  Uxx(1:itime,1:nQ) = Ux(1:itime,1:idx:ixMax);
  %scale = dt^2;

  scale=.5;
  hold on
  quiver(x,timeQ,Uxx,ones(size(Uxx)),scale,'Color','w')

  xlabel('x', 'fontsize',16)
  ylabel('t','fontsize',16)
  set(gca,'fontsize',16)
  name = [plot_component,' X-t Diagram'];
  title(name,'fontsize',18)
  %axis([xMin xMax yMin yMax]);
  hold off




function [hdr_len,form,endianness] = read_asciihdr(file,station_num)  
    
        fprintf(1,'Reading ascii header'); 
        ffl= ['results' slsh 'c' file sprintf('%04.0f',station_num) '.res']
        fid = fopen(ffl);
        
        arr = fscanf(fid,'%1c',[1,1024]);
        l = findstr(arr,'@');
        if( isempty( l ) )
            error('Error reading ascii hdr, No header found :\n');
        end
        hdr_len = l(1);
        %fprintf(1,'ascii hdr:\n %25c',arr(1:hdr_len));
        % read from header if file is formatted or unformatted
        if( ~isempty( findstr('FORMAT=FORMATTED',arr(1:hdr_len))))
            form = 1;
            fprintf(1,'File is formatted.\n');
        elseif( ~isempty( findstr('FORMAT=UNFORMATTED',arr(1:hdr_len)))) 
            form = 0;
            fprintf(1,'File is unformatted.\n');
        else 
            error('Error reading ascii hdr, No FORMAT= string found :\n');
        end
        
        % read from header if file is big or small endian if it is unformatted
        if( form == 0)
            if( ~isempty( findstr('ENDIENNESS=SMALL',arr(1:hdr_len))))
                endianness = 'small';
                fprintf(1,'Unformatted file has small endian byte order.\n');
            elseif( ~isempty( findstr('ENDIENNESS=BIG',arr(1:hdr_len)))) 
                endianness = 'big';
                fprintf(1,'Unformatted file has big endian byte order.\n');
            else 
                error('Error reading ascii hdr, No FORMAT= string found :\n');
            end
        end
