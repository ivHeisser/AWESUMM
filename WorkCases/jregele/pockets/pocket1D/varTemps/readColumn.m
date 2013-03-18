function out = readColumn(casename, it, col)

% Create filename to read
itime=sprintf('%04d',it);
filename = [casename itime '.dat'];

% import data
obj = importdata(filename);
data = obj.data;
[nx, nc] = size(data);

% Extract desired column
out = data(1:nx,col);
