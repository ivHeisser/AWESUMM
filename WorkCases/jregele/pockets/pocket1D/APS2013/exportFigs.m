function out = exportFigs(expObj,figNum)

exportDir = expObj.exportDir;
folderName = strcat(expObj.runName,'xtPlots');
res = strcat('-r',num2str(expObj.res))

% Pressure
h = figure(figNum.p)
dir = char(strcat(exportDir,folderName));
baseName = strcat(dir,'/','pressure')
if exist(dir) ~= 7 
    eval(['!' 'mkdir ' dir])
end
print(h,'-dpdf', res, baseName)
eval(['!pdfcrop ' baseName '.pdf ' baseName '.pdf'])
print(h,'-dpng', res, baseName)

% Density
h = figure(figNum.rho)
dir = char(strcat(exportDir,folderName));
baseName = strcat(dir,'/','density')
print(h,'-dpdf', res, baseName)
eval(['!pdfcrop ' baseName '.pdf ' baseName '.pdf'])
print(h,'-dpng', res, baseName)

% Velocity
h = figure(figNum.u)
dir = char(strcat(exportDir,folderName));
baseName = strcat(dir,'/','velocity')
print(h,'-dpdf', res, baseName)
eval(['!pdfcrop ' baseName '.pdf ' baseName '.pdf'])
print(h,'-dpng', res, baseName)

% Fuel Mass Fraction
h = figure(figNum.Y)
dir = char(strcat(exportDir,folderName));
baseName = strcat(dir,'/','fuelY')
print(h,'-dpdf', res, baseName)
eval(['!pdfcrop ' baseName '.pdf ' baseName '.pdf'])
print(h,'-dpng', res, baseName)

% Temperature
h = figure(figNum.temp)
dir = char(strcat(exportDir,folderName));
baseName = strcat(dir,'/','temperature')
print(h,'-dpdf', res, baseName)
eval(['!pdfcrop ' baseName '.pdf ' baseName '.pdf'])
print(h,'-dpng', res, baseName)

% Mach Number
h = figure(figNum.mach)
dir = char(strcat(exportDir,folderName));
baseName = strcat(dir,'/','mach')
print(h,'-dpdf', res, baseName)
eval(['!pdfcrop ' baseName '.pdf ' baseName '.pdf'])
print(h,'-dpng', res, baseName)

