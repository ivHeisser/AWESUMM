function showallcheck(el_cleanup,el_spm,el_twodiff,el_myplot,el_filebase,el_station_num,xmin,xmax,Ma,At)
global count
if el_station_num<10
    curfile=['../results/',el_filebase, '*000',num2str(el_station_num),'*p9.*'];
elseif el_station_num<100
    curfile=['../results/',el_filebase, '*00',num2str(el_station_num),'*p9.*'];
elseif el_station_num<1000
    curfile=['../results/',el_filebase, '*0',num2str(el_station_num),'*p9.*'];
else
    curfile=['../results/',el_filebase, '*',num2str(el_station_num),'*p9.*'];
end
%display(curfile)
ls(curfile)
%pause
count=count+1
end