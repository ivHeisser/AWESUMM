% Test Limiter functions
clear all

r=0:0.1:4;

phi_tvd = max(0,min(2.*r,2));
phi_mb = max(0,min(r,1));
phi_vl = max(0,2.*r./(1+r));
phi_va = max(0,r.*(1+r)./(1+r.^2));
phi_sb = max(0,min(max(min(2.*r,1),r),2))

% Plot region
figure(1)
plot(r,phi_tvd,'-k',r,phi_mb,'--k',r,phi_vl,'-b',r,phi_sb,'-r')
xlabel('r')
ylabel('\phi')
legend('TVD Region','Min Bee','van Leer','Super Bee','JR',...
     'Location','SouthEast')