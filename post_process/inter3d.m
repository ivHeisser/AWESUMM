function [u,x,y,z,nx,ny,nz,dim,time] = inter3d(file,eps,bounds,plot_component,j_range,station_num,spm)
     global POSTPROCESS_DIR
     

     OUTPUT_MODE = 1;
     if isunix
       WLT_INTERPOLATION = 'c_wlt_inter.out';
     else
       WLT_INTERPOLATION = ['c_wlt_inter' slsh 'Debug' slsh 'c_wlt_inter.exe'];
     end
     if size(bounds,2) ~= 6
       bounds = [-10.^5 10.^5 -10.^5 10.^5  -10.^5 10.^5];
     end
     
     do_par_read = 0; % default - read single .res file only
     if nargin == 7  % spm present
       if strcmpi(spm,'p')
	 do_par_read = 1; %     - read parallel .res files
       end
     end
     
     u=0; x=0; y=0; z=0;
     ffl=  'inp.dat';
     fid = fopen(ffl,'w')
     fprintf(fid,'%s\n',file);
     
     fprintf(fid,'%12.5e %12.5e %12.5e %12.5e %12.5e %12.5e %12.5e %7i %7i %7i %7i %7i %7i\n',...
	     eps,bounds,j_range(1), j_range(2),station_num,station_num,OUTPUT_MODE,do_par_read);
     fprintf(fid,'%s\n',plot_component);
     status = fclose(fid);
     
     eval(['!' POSTPROCESS_DIR slsh WLT_INTERPOLATION])
     
     if isunix
       !\rm inp.dat
     else
       delete('inp.dat')
     end

     %------------------- reading unformated file
     % 
     ffl=  'wrk.dat';
     fid = fopen(ffl,'rb','n'); % Original line
     dummyInteger = fread(fid,1,'int32');% read fortran record end/beginning 
     dim = fread(fid,1,'int32')  %read dim (plus begin/end record)
     dummyInteger = fread(fid,2,'int32');% read fortran record end/beginning 
     arr = fread(fid,3,'int32'); %read nx,ny,nz (plus begin/end record)
     nx=arr(1);
     ny=arr(2);
     if dim == 3
         nz=arr(3);
     else
         nz = 1;
     end
     disp(['nxyz=[' num2str(nx) ',' num2str(ny) ',' num2str(nz) ']']);
     dummyInteger = fread(fid,2,'int32');% read fortran record end/beginning 
     %read x 
     x = fread(fid,nx,'double');
     
     %read y 
     dummyInteger = fread(fid,2,'int32');% read fortran record end/beginning 
     y = fread(fid,ny,'double');
     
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
     u=reshape(arr,nx,ny,nz);
     for i = 1:nz
       v(:,:,i)=transpose(u(:,:,i));
     end
     u=v;
     
     % read time
     dummyInteger = fread(fid,2,'int32');     
     time = fread(fid,1,'double');
     
     status = fclose(fid);
     fid=fopen('vorticity3','w');
     fprintf(fid,'%f\n',u);
     status=fclose(fid);

     clear arr v

if isunix
    !\rm wrk.dat
else
    delete('wrk.dat')
end
