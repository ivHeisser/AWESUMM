function gen_observers_in(obs_x,obs_y)

size_obs = size(obs_x);
size=size_obs(2);

if (size_obs(1) ~= 1)
    'wrong fwh2d list !!! '
    break;
end

file =  '../FWH/fwh2d/exe/observers.in';
fid = fopen(file,'w');
    fprintf(fid, '%1i\n',size);

for i=1:size
    fprintf(fid, '%12.9e %12.9e\n',obs_x(i),obs_y(i));
end

status = fclose(fid);
