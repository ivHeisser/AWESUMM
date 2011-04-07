function mydiff
close all

delx=0.001;
D=0.1;
treqfac=0.9;
tsteps=10000;
tol=0.01;

diffdelta=zeros(1,tsteps+1);
delt=delx^2/2.0/D*treqfac;
x=-1:delx:1;
u=sign(x);
plot(x,u)

diffdelta(1) = min(x(u>(1.0-tol))) - max(x(u<tol));

t=0;
for i=1:tsteps
    t=t+delt;
    u(2:end-1) = u(2:end-1) + delt*D*(u(1:end-2)-2*u(2:end-1)+u(3:end))/delx^2;
    plot(x,u)
    %pause(0.1)
    diffdelta(i+1) = min(x(u>(1.0-tol))) - max(x(u<tol));
end
figure
ts=delt*(0:tsteps);
plot(ts,diffdelta,ts,sqrt(4*pi*ts*D))
