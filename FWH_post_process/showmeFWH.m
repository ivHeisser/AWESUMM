n_patches = 4;
Nsamples = 1200;
Tmax = 12.0; 
n_obs = 5;
patch_list = [1 2 3 4];
patch_orient= [-1 -1 1 1];
obs_x= [-1.5 3.0 -3.0 2.0 -1.25];
obs_y= [1.5 0.0 3.0 0.0 1.25];

gen_fwh2d_in(n_patches,Nsamples,Tmax, n_obs)

gen_fwh2d_list(patch_list)

gen_fwh2d_orient(patch_list,patch_orient)

gen_observers_in(obs_x,obs_y)

gen_fwh2d_exe

gen_fwh2d_sol

plot_FWH