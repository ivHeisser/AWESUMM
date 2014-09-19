function dist
clc
x = linspace(0, 8, 501);
y = linspace(0, 5, 501);
[X, Y] = meshgrid(x, y);
% ---------------------
% points
% xpnt, ypnt - coords of each point
xpnt = [-2, -2]; ypnt = [1, 2];
% ---------------------
% polygon (pentacle)
% xpoly, ypoly - x, y coords of each vertex
xpoly = zeros(1, 10); ypoly = zeros(1, 10);
xpoly(1:2:end) = cos(pi*(0:4)/(2.5)); ypoly(1:2:end) = sin(pi*(0:4)/(2.5));
h = cos(pi/5) - sin(pi/5)*tan(2*pi/15);
p = pi/5 + 0:2*pi/5:2*pi;
xpoly(2:2:end) = h*cos(p); ypoly(2:2:end) = h*sin(p);
% ---------------------
% circles
% xcirc, ycirc - x, y coords of centers, r - radii of circles
xcirc = [2, -2, 1]; ycirc = [-2, -2, 1]; r = [0.5, 0.5, 0.5];
% xcirc = 2; ycirc = -2; r = 0.5;
% ---------------------
% segments
% xseg, yseg - [x1, x2], [y1, y2] for each line segment
xseg = [0, 1.2; 1.5, 2.5]; yseg = [2, 2.2; 1, -0.5];
% ---------------------
% summary variable
% x = {{xpnt, ypnt}, 'point';
% 	{xpoly, ypoly}, 'poly';
% 	{xcirc, ycirc, r}, 'circ';
% 	{xseg, yseg}, 'segm'};
xpoly = [2,6,7,7]; ypoly = [1,4,4,1];
x = {{xpoly, ypoly}, 'poly'};

D = dist_any(x, X, Y);
D = LapSmooth(D);
surf(X, Y, D, 'EdgeColor', 'None')
set(gca, 'DataAspectRatio', [1, 1, 1], 'View', [0, 90])
colorbar 0.2

function D = dist_any(x, X, Y)
NE = size(x,1);
[Np, Mp] = size(X);
D1 = zeros(Np, Mp, NE);
for iE = 1:NE
	type = x{iE, 2};
	if strcmp(type, 'circ')
		xcirc = x{iE, 1}{1}; ycirc = x{iE, 1}{2}; r = x{iE, 1}{3};
		D1(:, :, iE) = dist_circ(xcirc, ycirc, r, X, Y);
	elseif strcmp(type, 'poly')
		xpoly = x{iE, 1}{1}; ypoly = x{iE, 1}{2};
		D1(:, :, iE) = dist_poly(xpoly, ypoly, X, Y);
	elseif strcmp(type, 'point')
		xpnt = x{iE, 1}{1}; ypnt = x{iE, 1}{2};
		D1(:, :, iE) = dist_point(xpnt, ypnt, X, Y);
	elseif strcmp(type, 'segm')
		xseg = x{iE, 1}{1}; yseg = x{iE, 1}{2};
		D1(:, :, iE) = dist_segm(xseg, yseg, X, Y);
	end
end
% D1(:,:,1) > 0;
% D1(:,:,2) > 0;
D = min(D1, [], 3);

function D = dist_poly(x, y, X, Y) % x, y - polygon vertices, X, Y - coords
x1 = [x, x(1)]; y1 = [y, y(1)];
L = sqrt((x1(2:end) - x1(1:end - 1)).^2 + (y1(2:end) - y1(1:end - 1)).^2);
cos_phi = (x1(2:end) - x1(1:end - 1))./L; sin_phi = (y1(2:end) - y1(1:end - 1))./L;
[Np, Mp] = size(X);
NV = size(x1, 2);
x2 = zeros(1, 1, NV); y2 = zeros(1, 1, NV); L1 = zeros(1, 1, NV - 1);
cos_phi1 = zeros(1, 1, NV - 1); sin_phi1 = zeros(1, 1, NV - 1);
x2(1, 1, :) = x1; y2(1, 1, :) = y1; L1(1, 1, :) = L;
cos_phi1(1, 1, :) = cos_phi; sin_phi1(1, 1, :) = sin_phi;
x3 = repmat(x2, [Np, Mp, 1]); y3 = repmat(y2, [Np, Mp, 1]); L1 = repmat(L1, [Np, Mp, 1]);
cos_phi2 = repmat(cos_phi1, [Np, Mp, 1]); sin_phi2 = repmat(sin_phi1, [Np, Mp, 1]);
X1 = repmat(X, [1, 1, NV - 1]); Y1 = repmat(Y, [1, 1, NV - 1]);
xp = (X1 - x3(:, :, 1:end - 1)).*cos_phi2 + (Y1 - y3(:, :, 1:end - 1)).*sin_phi2;
yp = -(X1 - x3(:, :, 1:end - 1)).*sin_phi2 + (Y1 - y3(:, :, 1:end - 1)).*cos_phi2;
D1 = (xp >= 0).*(xp <= L1).*abs(yp) + (xp < 0).*sqrt(xp.^2 + yp.^2) + (xp > L1).*sqrt((xp - L1).^2 + yp.^2);
D = min(D1, [] ,3);

function D = dist_point(x, y, X, Y) % x, y - points, X, Y - coords
[Np, Mp] = size(X);
NP = size(x, 2);
x1 = zeros(1, 1, NP); y1 = zeros(1, 1, NP);
x1(1, 1, :) = x; y1(1, 1, :) = y;
x2 = repmat(x1, [Np, Mp, 1]); y2 = repmat(y1, [Np, Mp, 1]);
X1 = repmat(X, [1, 1, NP]); Y1 = repmat(Y, [1, 1, NP]);
D1 = sqrt((X1 - x2).^2 + (Y1 - y2).^2);
D = min(D1, [], 3);

function D = dist_circ(x, y, r, X, Y) % x, y, r - circle, X, Y - coords
[Np, Mp] = size(X);
D = zeros(Np, Mp);
NC = size(x, 2);
x1 = zeros(1, 1, NC); y1 = zeros(1, 1, NC); r1 = zeros(1, 1, NC);
x1(1, 1, :) = x; y1(1, 1, :) = y; r1(1, 1, :) = r;
x2 = repmat(x1, [Np, Mp, 1]); y2 = repmat(y1, [Np, Mp, 1]); r2 = repmat(r1, [Np, Mp, 1]);
X1 = repmat(X, [1, 1, NC]); Y1 = repmat(Y, [1, 1, NC]);
% D1 = abs(sqrt((X1 - x2).^2 + (Y1 - y2).^2) - r2);
D1 = r2 - sqrt((X1 - x2).^2 + (Y1 - y2).^2);
for ic = 1:NC
   D = D + D1(:,:,ic).*(D1(:,:,ic) > 0);
end
D = D + max(D1.*(D1 <= 0), [], 3);
% D = D1(:,:,1);

function D = dist_segm(x, y, X, Y) % x, y - segment vertices
[Np, Mp] = size(X);
NS = size(x, 1); % number of segments
D1 = zeros(Np, Mp, NS);
for iS = 1:NS
	L = sqrt((x(iS, 1) - x(iS, 2))^2 + ((y(iS, 1) - y(iS, 2))^2));
	cos_phi = (x(iS, 2) - x(iS, 1))/L; sin_phi = (y(iS, 2) - y(iS, 1))/L;
	xp = (X - x(iS, 1))*cos_phi + (Y - y(iS, 1))*sin_phi;
	yp = -(X - x(iS, 1))*sin_phi + (Y - y(iS, 1))*cos_phi;
	D1(:, :, iS) = (xp >= 0).*(xp <= L).*abs(yp) + (xp < 0).*sqrt(xp.^2 + yp.^2) + (xp > L).*sqrt((xp - L).^2 + yp.^2);
end
D = min(D1, [], 3);

function LD = LapSmooth(D)
e = 1e-1; % smoothing parameter
LD = D;
for i = 1:20
	LD(2:end - 1, 2:end - 1) = D(2:end - 1, 2:end - 1) + e*(...
		D(1:end-2, 3:end) + D(2:end - 1, 3:end) + D(3:end, 3:end) + ...
		D(1:end-2, 2:end - 1) - 8*D(2:end - 1, 2:end - 1) + D(3:end, 2:end - 1) + ...
		D(1:end-2, 1:end - 2) + D(2:end - 1, 1:end - 2) + D(3:end, 1:end - 2));
	D = LD;
end