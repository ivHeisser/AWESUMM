%% reads in the data from helium shock interaction problem and plots the JET, DOWN & UP stream locations
clc;clear;close all;
%%% read in data
nx = [1400];
ny = [400];
for I=1:size(nx,2)
    Nx = nx(1,I);
    Ny = ny(1,I);
    for k=1:100
        filename = [ num2str(Nx) '_' num2str(Ny) '.' num2str(k-1) '.csv'];
        [alpha,X,Y] = import_helium(filename);
        Alpha = zeros(Nx+1,Ny+1);
        %%% reformed data
        for i=Nx+1:-1:1
            for j=Ny+1:-1:1
                Alpha(i,j) = alpha((j-1)*(Nx+1)+i);
            end
        end
        Alpha(:,:) = Alpha(size(Alpha,1):-1:1,size(Alpha,2):-1:1);
        
        Alpha_mean = max(Alpha,[],2);
        Alpha_J = Alpha(:,(Ny)/2+1);
        
        flag_D = 1;
        
        for i=1:size(Alpha_mean,1)
            if (Alpha_mean(i,1) >= 0.45 && flag_D)
                D_loc(k) = i;
                flag_D = 0;
            end
            if (Alpha_mean(i,1) > 0.499)
                U_loc(k) = i;
            end
            if (Alpha_J(i,1) > 0.499)
                J_loc(k) = i;
            end
        end
    end
    D_loc = -50*7/Nx*D_loc+225;U_loc = -50*7/Nx*U_loc+225;J_loc = -50*7/Nx*J_loc+225;
    
end
save(['d_loc_' num2str(Nx) '.mat'],'D_loc')
save(['j_loc_' num2str(Nx) '.mat'],'J_loc')
save(['u_loc_' num2str(Nx) '.mat'],'U_loc')