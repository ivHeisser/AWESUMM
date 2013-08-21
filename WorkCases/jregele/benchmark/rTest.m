% Test r
format long

% Create function
x=-1:0.1:1;
delta=0.3;
u=0.5*(1-tanh((x-delta/2)./delta))*(1-0.125)+0.125;


% Create r function
nx=length(x);
rL=zeros(size(x));
rR=rL;
theta=rR;
for i=2:nx-1
    eps = 1E-2;
    if abs(u(i+1) - u(i)) < eps
        rL(i)=sign(u(i+1)-u(i))*(u(i)-u(i-1))/eps; 
    else
        rL(i)=(u(i)-u(i-1))/(u(i+1)-u(i));
    end
    if abs(u(i) - u(i-1)) < eps
        rR(i)=sign(u(i)-u(i-1))*(u(i+1)-u(i))/eps; 
    else
        rR(i)=(u(i+1)-u(i))/(u(i)-u(i-1));
    end
    theta(i)=abs(u(i+1)-2*u(i)+u(i-1))/(abs(u(i+1)-u(i))+abs(u(i)-u(i-1))-eps);
end


% Calculate phi_L and phi_R
phiL_MB=max(min(rL,1),0);
phiR_MB=max(min(rR,1),0);
phiL_VL=max(2*rL./(1+rL),0);
phiR_VL=max(2*rR./(1+rR),0);
phiL_UB=max(min(2.*rL,2),0);
phiR_UB=max(min(2.*rR,2),0);
% Try Superbee
phiL_UB=max(0,min(max(min(2.0*rL,1),rL),2))
phiR_UB=max(0,min(max(min(2.0*rR,1),rR),2))

% Calculate phiLR
phiLR_MB=min(phiL_MB,phiR_MB);
phiLR_VL=min(phiL_VL,phiR_VL);
phiLR_UB=min(phiL_UB,phiR_UB);

figure(1)
%subplot(3,1,1)
%title('function')
plot(x,u,'+k')
ylabel('u')
xlabel('x')
print -dpdf function.pdf


%subplot(3,1,2)
figure(2)
%title('r')
plot(x,rL,'+k',x,rR,'xb')
ylabel('r')
xlabel('x')
legend('r_L','r_R','Location','NorthEast')
print -dpdf r.pdf

%subplot(3,1,3)
figure(3)
%title('\phi')
plot(x,phiL_MB,'+k',x,phiR_MB,'xk',x,phiLR_MB,'-k',...
    x,phiL_VL,'+b',x,phiR_VL,'xb',x,phiLR_VL,'-b',...
    x,phiL_UB,'+r',x,phiR_UB,'xr',x,phiLR_UB,'-r')%,x,theta,'-g')
ylabel('\phi')
xlabel('x')
xlim([-1, 2])
leg = legend('Minbee Left','Minbee Right','Minbee LR',...
    'van Leer Left', 'van Leer Right','van Leer LR',...
    'Superbee Left','Superbee Right','Superbee LR')
set(leg,'fontsize',14)
print -dpdf phi.pdf
