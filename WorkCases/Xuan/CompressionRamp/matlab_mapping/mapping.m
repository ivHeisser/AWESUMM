function scriptfun  % <-- dummy name
% put your original script here

GP1 = 7.0; % distance from inflow to ramp corner
GP2 = 6.0; % length of the ramp
GP3 = 4.5; % height
angle = 24.0/180.0*pi; % ramp angle

Rcl = 0.012; % curvature radius at ramp corner (xcl) of the bottom boundary
Rcu = 5.0;  % curvature radius at corner (xcu) of the top boundary
% Increasing c1 or decreasing c3 makes physical mesh more clustered at xi = c2
c1  = 0.5 % 0.51 % % clustering param for s(xi)
c3  = 0.5 % 0.49 % % clustering param for s(xi)
% Increasing e1 or decreasing e3 makes physical mesh more clustered at eta = e2
e1  = 0.54 %0.5;  % clustering param for r(eta)
e3  = 0.49 %0.5;  % clustering param for r(eta)
e2  = 0.0;  % clustering at lower wall
yh  = 0.5   % half of grid points in eta dir lie in 0<y<yh

ng  = 513 %1025;  % No. of points in xi dir
mg  = 129 %257;  % No. of points in eta dir

y1  = GP3;
yel = GP2*sin(angle);
yeu = yel+GP3*cos(angle) - y1;
Ll  = GP1+GP2*cos(angle);
Lu  = Ll - GP3*sin(angle);
xcl = GP1;
xcu = (GP3 + tan(angle)*(GP1- GP3/sin(angle)))/tan(angle);


%fprintf('Ll %.5f \n',Ll);

syms xl yl yl_ xu yu yu_ s s_ r xi eta d1l d2l_ d3l d1u d2u_ d3u eqn c2_;

%lower boundary xl(s), yl(s)
xl  = Ll*s;
d1l = (1.0+d2l_^2)^1.5/Rcl;
d3l = -1.0/d1l*log(cosh(d1l*xcl));
yl_  = d2l_*xl + d2l_/d1l*log(cosh(d1l*(xl-xcl))) + d2l_*d3l;
eqn = subs(yl_, s, 1) == yel;
d2l = vpasolve(eqn, d2l_);
d2l

vpa(subs(d1l*(0-xcl), d2l_, d2l))
vpa(subs(cosh(d1l*(0-xcl)),d2l_,d2l))
vpa(subs(log(cosh(d1l*(0-xcl))),d2l_,d2l))

yl = subs(yl_, d2l_, d2l);
%ezplot(yl, [-1,1], 1)

vpa(subs(yl, s, 0))

%upper boundary xu(s), yu(s)
xu  = Lu*s;
d1u = (1.0+d2u_^2)^1.5/Rcu;
d3u = -1.0/d1u*log(cosh(d1u*xcu));
yu_  = y1 + d2u_*xu + d2u_/d1u*log(cosh(d1u*(xu-xcu))) + d2u_*d3u;
eqn = subs(yu_, s, 1) == y1 + yeu;
d2u = vpasolve(eqn, d2u_);
d2u

yu = subs(yu_, d2u_, d2u);
%ezplot(yu, [-1,1], 2)


%intermediate coords s(xi)
g = (xi - c2_)/c3;
a = 1.0 - c1*(sinh(c2_/c3)+sinh((1.0-c2_)/c3));
b = c1*(sinh(c2_/c3));
s_ = a*xi + b + c1*sinh(g);

%re-obtain xl = xl(s(xi))
xl  = subs(xl, s, s_);
eqn = subs(xl, xi, c2_) == xcl;
c2  = vpasolve(eqn, c2_); 
c2
xl  = subs(xl, c2_, c2);

%re-obtain yl = yl(s(xi))
yl  = subs(yl, s, s_);
yl  = subs(yl, c2_, c2);

%re-obtain xu = xu(s(xi))
xu  = subs(xu, s, s_);
xu  = subs(xu, c2_, c2);

%re-obtain yu = yu(s(xi))
yu  = subs(yu, s, s_);
yu  = subs(yu, c2_, c2);

%intermediate coords r(eta)
c  = 1.0 - e1*(sinh((1.0-e2)/e3) + sinh(e2/e3));
d  = e1*sinh(e2/e3);
h2 = (eta - e2)/e3;
h1 = c*eta + d + e1*sinh(h2);
aa = subs(h1, eta, 0.5)*(1.0 - yh/y1);
bb = yh/y1 - subs(h1, eta, 0.5);
cc = yh/y1*(1.0 - subs(h1, eta, 0.5));
r  = cc*h1/(aa + bb*h1);


%output xl, yl, xu, yu in terms of xi
xl_w = zeros(1,ng);
xl_w = vpa(subs(xl, xi, [0:1.0/(ng-1.0):1]));
yl_w = zeros(1,ng);
yl_w = vpa(subs(yl, xi, [0:1.0/(ng-1.0):1]));

fileID = fopen('xyl.dat','w');
fprintf(fileID,'%s\n','# lower boundary coords');
fprintf(fileID,'%s %E\n', '# d2l = ', d2l);
for i=1:ng
fprintf(fileID,'%E %E\n',xl_w(1,i),yl_w(1,i));
end
fclose(fileID);

xu_w = zeros(1,ng);
xu_w = vpa(subs(xu, xi, [0:1.0/(ng-1.0):1]));
yu_w = zeros(1,ng);
yu_w = vpa(subs(yu, xi, [0:1.0/(ng-1.0):1]));

fileID = fopen('xyu.dat','w');
fprintf(fileID,'%s\n','# upper boundary coords');
fprintf(fileID,'%s %E\n', '# d2u = ', d2u);
for i=1:ng
fprintf(fileID,'%E %E\n',xu_w(1,i),yu_w(1,i));
end
fclose(fileID);


%physical coords xx(s,r), yy(s,r)
xx = (1.0-r)*xl + r*xu;
yy = (1.0-r)*yl + r*yu;

%output xx and yy in terms of xi and eta
xx_w = zeros(1,ng*mg);
yy_w = zeros(1,ng*mg);
xx_xi = vpa(subs(xx, eta, [0:1.0/(mg-1.0):1]));
yy_xi = vpa(subs(yy, eta, [0:1.0/(mg-1.0):1]));
for i=1:mg
shift = (i-1)*ng;
xx_w(1,(shift+1):(shift+ng))  = vpa(subs(xx_xi(1,i), xi, [0:1.0/(ng-1.0):1]));
yy_w(1,(shift+1):(shift+ng))  = vpa(subs(yy_xi(1,i), xi, [0:1.0/(ng-1.0):1]));
end

fileID = fopen('xy_phys.dat','w');
fprintf(fileID,'%d %d\n', ng, mg);
fprintf(fileID,'%E %E %E %E %E\n',xx_w(1,1:ng*mg),yy_w(1,1:ng*mg));
fclose(fileID);

%fileID = fopen('xy_phys_bi.xyz','w');
%fwrite(fileID, [ng, mg], 'double');
%fwrite(fileID, [xx_w(1,1:ng*mg), yy_w(1,1:ng*mg)], 'double');
%fclose(fileID);

fileID = fopen('bnd_coords_btm.dat','w');
fprintf(fileID,'%d\n', ng);
for i=1:ng
fprintf(fileID,'%E %20.10f\n', xx_w(1,i), yy_w(1,i));
end
fclose(fileID);

fileID = fopen('y_phys.dat','w');
fprintf(fileID,'%d\n', mg);
for i=1:mg
shift = (i-1)*ng;
fprintf(fileID,'%E\n', yy_w(1,shift+1));
end
fclose(fileID);

fileID = fopen('dy_phys.dat','w');
for i=1:mg-1
shift = (i-1)*ng;
fprintf(fileID,'%E\n', yy_w(1,shift+1+ng) - yy_w(1,shift+1));
end
fclose(fileID);

end
