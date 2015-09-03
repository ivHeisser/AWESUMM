clear, clc

% Read all 2-D data files and export all 1D data files

% File information
iStart=0;
iEnd=1300;
iStep = 1;


for i=iStart:iStep:iEnd
    export1D('CSV/data600x120',i)
end