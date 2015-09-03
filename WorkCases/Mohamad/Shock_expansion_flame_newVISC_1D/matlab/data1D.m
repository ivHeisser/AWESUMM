clc;clear;format long; close all;
Nof = 263;
Nop = 800;
x = linspace(-10,50,Nop);
t = linspace(0,14,Nof);
Dens = zeros(Nof,Nop);
Pres = zeros(Nof,Nop);
Fuel = zeros(Nof,Nop);
Problem = ['10'];

for i=1:9
    name = ['../results/1D_fse_J12_' Problem '.000' num2str(i) '.dat'];
    [location,density,pressure,fuel] = importfile_1D(name,5,inf);
    Dens(i,:) = interp1(location,density,x,'pchip');
    Pres(i,:) = interp1(location,pressure,x,'pchip'); 
    Fuel(i,:) = interp1(location,fuel,x,'pchip');    
end
for i=10:99
    name = ['../results/1D_fse_J12_' Problem '.00' num2str(i) '.dat'];
    [location,density,pressure,fuel] = importfile_1D(name,5,inf);
    Dens(i,:) = interp1(location,density,x,'pchip');
    Pres(i,:) = interp1(location,pressure,x,'pchip'); 
    Fuel(i,:) = interp1(location,fuel,x,'pchip'); 
end
for i=100:Nof
    name = ['../results/1D_fse_J12_' Problem '.0' num2str(i) '.dat'];
    [location,density,pressure,fuel] = importfile_1D(name,5,inf);
    Dens(i,:) = interp1(location,density,x,'pchip');
    Pres(i,:) = interp1(location,pressure,x,'pchip');  
    Fuel(i,:) = interp1(location,fuel,x,'pchip'); 
end

%% Plot the X_T diagram:
[X,T] = meshgrid(x,t);

zmin = floor(min(min(Pres(:,:))));
zmax = ceil (max(max(Pres(:,:))));
zinc = (zmax - zmin) / 50;
zlevs = zmin:zinc:zmax;

contourf(X,T,Pres,zlevs);colorbar; hold on;caxis([min(min(Pres(:,:))) max(max(Pres(:,:)))]);
shading flat;
h = ylabel('Acoustic Time','interpreter','TeX','fontsize',22);
set(h,'Interpreter','latex');

h = xlabel('Location','interpreter','TeX','fontsize',22);
set(h,'Interpreter','latex');

h = title('Pressure, $\alpha = 10$','interpreter','TeX','fontsize',22);
set(h,'Interpreter','latex');
set(gcf,'color','w');
contour(X,T,Fuel./Dens,0.5,'--','linewidth',1.5,'color','w');
%save the figure
export_fig(gca, 'A10_pressure.eps', '-painters', '-r200');