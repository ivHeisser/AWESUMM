function gen_fwh2d_list(list)

size_list = size(list);
size=size_list(2);

if (size_list(1) ~= 1)
    'wrong fwh2d list !!! '
    break;
end

file =  '../FWH/fwh2d/exe/fwh2d.list';
fid = fopen(file,'w');

for i=1:size
    fprintf(fid, '%1i\n',list(i));
end

status = fclose(fid);
