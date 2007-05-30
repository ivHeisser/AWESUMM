function gen_fwh2d_orient(list,orient)

size_list = size(list);
size=size_list(2);

if (size_list(1) ~= 1)
    'wrong fwh2d list !!! '
    break;
end

file =  '../FWH/fwh2d/exe/fwh2d.orient';
fid = fopen(file,'w');
    fprintf(fid, '%1i\n',size);

for i=1:size
    fprintf(fid, '%1i %2i\n',list(i),orient(i));
end

status = fclose(fid);