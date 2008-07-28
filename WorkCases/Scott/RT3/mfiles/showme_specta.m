global lw
%global lspec

lw = 2;
%lspec = [ 'k  ' ; 'b--' ; 'b-.' ; 'g: ' ]; %BW
lspec = [ 'k  ' ; 'r  ' ; 'b  ' ; 'g  ' ] %color
% Plot line width
lspec(2,:)

DIR1 = '../results/';  % directory of .spectra file
stationnum = '0000';   %4 digit iter num as string
fname=[DIR1 'j5zeroordfilt.eps0.010000_st.' stationnum '.spectra'];
thelegend = ''; %what the legend will say
last=1; % 1 is this is the last plot
fig=1;  % figure number

minspec_x = 0   ; 
maxspec_x = 128 ; 
minspec = 1e-4  ; 
maxspec =  1e3  ;
maxw= 128       ;   % ? for all of these

plotDir ='.';   % not used right now
plotfilename = 'TESTTEST';  % title
station = 1; % also not used

manual_spectra(fname,fig,thelegend,last,minspec_x, maxspec_x, minspec, maxspec,maxw,plotDir, plotfilename,lspec(2,:),station)
