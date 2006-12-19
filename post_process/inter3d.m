function [u,x,y,z,nx,ny,nz,dim] = inter3d(file,eps,bounds,plot_component,j,station_num,form,endianness) 
     global POSTPROCESS_DIR
     if isunix
         WLT_INTERPOLATION = 'c_wlt_inter.out';
     else
         %WLT_INTERPOLATION = ['Debug' slsh 'c_wlt_inter.exe'];
         WLT_INTERPOLATION = ['Debug' slsh 'post_processing.exe'];
     end
     if size(bounds,2) ~= 6
        bounds = [-10.^5 10.^5 -10.^5 10.^5  -10.^5 10.^5];
     end
     u=0; x=0; y=0; z=0;
     ffl=  'inp.dat';
     fid = fopen(ffl,'w')
     fprintf(fid,'%s\n',file);
     fprintf(fid,'%12.5e %12.5e %12.5e %12.5e %12.5e %12.5e %12.5e %7i %7i %7i \n',...
	     eps,bounds,j,station_num,station_num);
     fprintf(fid,'%s\n',plot_component);
     status = fclose(fid);
     POSTPROCESS_DIR
     if( form == 0 & ~isempty( findstr('big',endianness)   ) )
        eval(['! setenv F_UFMTENDIAN "little;big:10" ;  ' POSTPROCESS_DIR slsh WLT_INTERPOLATION])
    else
        eval(['!' POSTPROCESS_DIR slsh WLT_INTERPOLATION])
    end
    if isunix
        !\rm inp.dat
    else
        %delete('inp.dat')
    end

%------------------- reading unformated file
% 
     ffl=  'wrk.dat';
     fid = fopen(ffl,'rb','n'); % Original line
     dummyInteger = fread(fid,1,'int32');% read fortran record end/beginning 
     dim = fread(fid,1,'int32')  %read dim (plus begin/end record)
     dummyInteger = fread(fid,2,'int32');% read fortran record end/beginning 
     arr = fread(fid,3,'int32'); %read nx,ny,nz (plus begin/end record)
     nx=arr(1)
     ny=arr(2)
     nz=arr(3)
    

     %read x 
     dummyInteger = fread(fid,2,'int32');% read fortran record end/beginning 
     x = fread(fid,nx,'double');
     
     %read y 
     if( dim >= 2 )
       dummyInteger = fread(fid,2,'int32');% read fortran record end/beginning 
       y = fread(fid,ny,'double');
     end

     if( dim == 3 )
        %read z 
        dummyInteger = fread(fid,2,'int32');% read fortran record end/beginning 
        z = fread(fid,nz,'double');
    else
        nz = 1;    
    end
 
    %read u (plus begin/end record)
     dummyInteger = fread(fid,2,'int32');% read fortran record end/beginning 
     arr = fread(fid,nx*ny*nz,'double');
     if( dim~=1 )
       u=reshape(arr,nx,ny,nz);
     else
       u=arr;
     end

     if ( dim > 1) 
       for i = 1:nz
         v(:,:,i)=transpose(u(:,:,i));
       end
     else
	 v=u;
     end
     u=v;
     status = fclose(fid);
     fid=fopen('vorticity3','w')
     fprintf(fid,'%f\n',u)
     status=fclose(fid)


%-------------------- reading formated file
%     ffl=  'wrk.dat';
%     fid = fopen(ffl,'r');
%     arr = fscanf(fid,'%f %f',[2,1]);
%     nx=arr(1);
%     ny=arr(2);
%     x   = fscanf(fid,'%f %f %f %f %f %f %f %f %f %f',[nx+1,1]);
%     y   = fscanf(fid,'%f %f %f %f %f %f %f %f %f %f',[ny+1,1]);
%     u   = fscanf(fid,'%f %f %f %f %f %f %f %f %f %f',[nx+1,ny+1]);
%     u=transpose(u);
%     status = fclose(fid);
%------------------------------------------
if isunix
    !\rm wrk.dat
else
    %delete('wrk.dat')
end

disp('!!!!!!!!!!!!!!!------------!!!!!!!!!!!!!')
