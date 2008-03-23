global POSTPROCESS_DIR local_dir
local_dir = pwd;
if isunix
    pl = '/';
else
    pl = '\';
end

%cd('D:\Oleg_Vasilyev\Research\FORTRAN\wlt_3d_DBs\TestCases\EllipticTest1')
%POSTPROCESS_DIR = 'D:\Oleg_Vasilyev\Research\FORTRAN\wlt_3d_DBs\post_process'
POSTPROCESS_DIR = [pwd pl '..' pl '..' pl 'post_process' pl 'analyze_geometry']

path(path,POSTPROCESS_DIR)
clear pl
cd(local_dir)

GEOMETRY_PLOT_TYPE = 1 %0 - only points inside, 1 - contour and points inside
threedimenin('torpedo_2D',GEOMETRY_PLOT_TYPE)
