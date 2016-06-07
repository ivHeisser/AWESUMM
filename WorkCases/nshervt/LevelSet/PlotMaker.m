function []= toplevelfunction()
%***********************
%
%***********************
close all
clear all
clc

x=linspace(0,8,20000);
y(1:20000)=-1;

dx=0.5;
d=x-4;

%for i=1:20000
scl=psi(d);%=0.5*(1+tanh(d(i)/(2*0.1))); % For diffusion! change the slope and explore
%end
[Gpsi]=grad_psi(d);

for i=1:20000
scl2(i)= Gpsi(i) / (Gpsi(i)^2+4*(scl(i)-0.5)^2)^0.5;
end

eps=0.1;

b=10;a=0.0001;p=1;
[mvec3]=exp_mvec(a, b, d, p, eps);

b=10;a=0.00001;p=1;
[mvec6]=exp_mvec(a, b, d, p, eps);
% 
% b=10e10;a=0.00001;p=1;
% [mvec8]=1-exp_mvec(a, b, d, p, eps);

b=1e8;a=1;p=1;
[mvec7]=1-old_mvec(a, b, d, p, eps);

% b=2
% a=0.025
% %Navid Proposed
for i=1:20000
    scl8(i)=eps*Gpsi(i)/(eps^2*Gpsi(i)^2+a^2*(exp(abs(2*scl(i)-1)/256)-1)^b)^0.5;
end

x1=(x-4)/eps;

plot(x1,scl,'--b')
hold on;
plot(x1,scl2,'--r')
hold on;

plot(x1,mvec3,'.-.','Color',[0 255 0]/255)
hold on;

plot(x1,mvec6,'.-.','Color',[255 0 0]/255)
hold on;

plot(x1,mvec7,'.-.','Color',[0 0 255]/255)
hold on;

% plot(x1,mvec8,'.-.','Color',[0 255 255]/255)
% hold on;

%title('Masks in Correction Subroutine (dx=0.03)')
 xlabel('x')
 ylabel('m')
 grid on; hold on;
 
%  title('\alpha=1e-1')
 legend('Hyperbolic Tangent Function','Renormalized Vector'...
     ,'Renormalization mask','Eta frac mask')
 
 axis([-40 40 -0.1 1.2])
 
end
function [psi]=psi(d)
psi=0.5*(1+tanh(d./(2*0.1)));
end
function [Gpsi]=grad_psi(d)
Gpsi=(1./(4*0.1*(cosh(d./(2*0.1))).^2));
end
function [mvec]=exp_mvec(a, b, d, p, eps)
% Exponential m vector proposed by Oleg
    exp_func=exp(-b*eps^2*grad_psi(d).^2);
    mvec= eps*grad_psi(d)./(eps^2*grad_psi(d).^2+a^2*(exp_func).^p).^0.5;
end
function [mvec]=new_mvec(a, b, d, p, eps)
%     mvec=exp(-b*eps^2*grad_psi(d).^2);
 exp_func=(1-exp(-0.001./grad_psi(d).^2))
    mvec= eps*grad_psi(d)./(eps^2*grad_psi(d).^2+a^2*exp_func).^0.5;
end
function [mvec]=new_mvec2(a, b, d, p, eps)
%     mvec=exp(-b*eps^2*grad_psi(d).^2);
mvec=(1-exp(-0.001./psi(d).^2))
%     mvec= eps*grad_psi(d)./(eps^2*grad_psi(d).^2+eps^2*a^2*exp_func).^0.5;
end
function [mvec]=old_mvec(a, b, d, p, eps)
%     mvec=exp(-b*eps^2*grad_psi(d).^2);
mvec=(1-2*psi(d));
mvec= eps*grad_psi(d)./(eps^2*grad_psi(d).^2+a.^2*mvec.^b).^0.5;
end