function out = exportFigs(expObj,figNum)

exportDir = expObj.exportDir;
folderName = strcat(expObj.runName,'xtPlots');
res = strcat('-r',num2str(expObj.res))

% make sure folder exists
dir = char(strcat(exportDir,folderName));
if exist(dir) ~= 7 
    eval(['!' 'mkdir ' dir])
end

% Pressure
h = figure(figNum.p)
baseName = strcat(dir,'/','pressure')
print(h,'-dpdf', baseName)
eval(['!pdfcrop ' baseName '.pdf ' baseName '.pdf'])
print(h,'-dpng', res, baseName)


% Normalized Pressure Pi
h = figure(figNum.Pi)
baseName = strcat(dir,'/','pi')
print(h,'-dpdf', baseName)
eval(['!pdfcrop ' baseName '.pdf ' baseName '.pdf'])
print(h,'-dpng', res, baseName)

% Density
h = figure(figNum.rho)
baseName = strcat(dir,'/','density')
print(h,'-dpdf', res, baseName)
eval(['!pdfcrop ' baseName '.pdf ' baseName '.pdf'])
print(h,'-dpng', res, baseName)

% Velocity
h = figure(figNum.u)
baseName = strcat(dir,'/','velocity')
print(h,'-dpdf', baseName)
eval(['!pdfcrop ' baseName '.pdf ' baseName '.pdf'])
print(h,'-dpng', res, baseName)

% Fuel Mass Fraction
h = figure(figNum.Y)
baseName = strcat(dir,'/','fuelY')
print(h,'-dpdf', baseName)
eval(['!pdfcrop ' baseName '.pdf ' baseName '.pdf'])
print(h,'-dpng', res, baseName)

% Temperature
h = figure(figNum.temp)
baseName = strcat(dir,'/','temperature')
print(h,'-dpdf', baseName)
eval(['!pdfcrop ' baseName '.pdf ' baseName '.pdf'])
print(h,'-dpng', res, baseName)

% Mach Number
h = figure(figNum.mach)
baseName = strcat(dir,'/','mach')
print(h,'-dpdf', baseName)
eval(['!pdfcrop ' baseName '.pdf ' baseName '.pdf'])
print(h,'-dpng', res, baseName)

