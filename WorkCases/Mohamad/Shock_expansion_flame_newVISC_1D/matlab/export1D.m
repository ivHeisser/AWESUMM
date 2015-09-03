function out = export1D(baseName, station)
%clear, clc

% Create file information
fileName = [baseName, '.', sprintf('%d',station), '.csv'];

% Import the data
importdata(fileName,',',1);
data = ans.data;

% Reshape the data to usable variables
Nx = 600+1;
Ny = 120+1;
x = reshape(data(:,12),Nx,Ny);
y = reshape(data(:,13),Nx,Ny);
Rho = reshape(data(:,1),Nx,Ny);
Fuel = reshape(data(:,5),Nx,Ny);
Reaction = reshape(data(:,7),Nx,Ny);
Temperature = reshape(data(:,9),Nx,Ny);
rhoU = reshape(data(:,2),Nx,Ny);
Pressure = reshape(data(:,8),Nx,Ny);
%Y = Fuel/Rho;


% Evaluate average values
x_ave = mean(x,2);
Rho_ave = mean(Rho,2);
Fuel_ave = mean(Fuel,2);
Reaction_ave = mean(Reaction,2);
T_ave = mean(Temperature,2);
rhoU_ave = mean(rhoU,2);
Pressure_ave = mean(Pressure,2);
%Y_ave = mean(Y,2);

%plot(x,T_ave)


% Export average data
M(1:Nx,1)=x_ave;
M(1:Nx,2)=Rho_ave;
M(1:Nx,3)=Fuel_ave;
M(1:Nx,4)=Reaction_ave;
M(1:Nx,5)=T_ave;
M(1:Nx,6)=rhoU_ave;
M(1:Nx,7)=Pressure_ave;


outFile = [baseName, '.1D.',sprintf('%04d',station), '.csv']
csvwrite(outFile,M);
