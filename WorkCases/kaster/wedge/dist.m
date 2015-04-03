function Dist
clc
x = linspace(-2, 2, 501);
y = linspace(-2, 2, 501);
x1 = [-0.7, 0.2, 0.7, 0.5, -0.1, -0.9]; y1 = [0.9, 0.95, 0.4, -0.5, -0.1, -0.05];
%x1 = cos(pi*[0:6]/3); y1 = sin(pi*[0:6]/3);
%x1 = [-1, 0, 1]; y1 = [0, sqrt(3), 0];
[D, X, Y] = dist_poly(x, y, x1, y1);
surf(X, Y, D, 'EdgeColor', 'None')
set(gca, 'DataAspectRatio', [1, 1, 1], 'View', [0, 90])
colorbar

function [D, X, Y] = dist_poly(x, y, x1, y1)
dx = x(2) - x(1); dy = y(2) - y(1);
x1c = [x1, x1(1)]; y1c = [y1, y1(1)];
L = sqrt((x1c(2:end) - x1c(1:end - 1)).^2 + (y1c(2:end) - y1c(1:end - 1)).^2);
cos_phi = (x1c(2:end) - x1c(1:end - 1))./L; sin_phi = (y1c(2:end) - y1c(1:end - 1))./L;
[X, Y] = meshgrid(x, y);
[Np, Mp] = size(X);
Ns = size(x1c, 2);
x2c = zeros(1, 1, Ns); y2c = zeros(1, 1, Ns); L1 = zeros(1, 1, Ns - 1);
cos_phi1 = zeros(1, 1, Ns - 1); sin_phi1 = zeros(1, 1, Ns - 1);
x2c(1, 1, :) = x1c; y2c(1, 1, :) = y1c; L1(1, 1, :) = L;
cos_phi1(1, 1, :) = cos_phi; sin_phi1(1, 1, :) = sin_phi;
x3c = repmat(x2c, [Np, Mp, 1]); y3c = repmat(y2c, [Np, Mp, 1]); L1 = repmat(L1, [Np, Mp, 1]);
cos_phi2 = repmat(cos_phi1, [Np, Mp, 1]); sin_phi2 = repmat(sin_phi1, [Np, Mp, 1]);
X1 = repmat(X, [1, 1, Ns - 1]); Y1 = repmat(Y, [1, 1, Ns - 1]);
xp = (X1 - x3c(:, :, 1:end - 1)).*cos_phi2 + (Y1 - y3c(:, :, 1:end - 1)).*sin_phi2;
yp = -(X1 - x3c(:, :, 1:end - 1)).*sin_phi2 + (Y1 - y3c(:, :, 1:end - 1)).*cos_phi2;
D1 = (xp >= 0).*(xp <= L1).*abs(yp) + (xp < 0).*sqrt(xp.^2 + yp.^2) + (xp > L1).*sqrt((xp - L1).^2 + yp.^2);
D = min(D1, [], 3);
D = LapSmooth(D, dx, dy);

function LD = LapSmooth(D, dx, dy)
e = 1e-4;
LD = D;
for i = 1:100
	LD(2:end - 1, 2:end - 1) = D(2:end - 1, 2:end - 1) + e*(...
		(D(3:end, 2:end - 1) - 2*D(2:end - 1, 2:end - 1) + D(1:end - 2, 2:end - 1))/(2*dx^2) + ...
		(D(2:end - 1, 3:end) - 2*D(2:end - 1, 2:end - 1) + D(2:end - 1, 1:end - 2))/(2*dy^2));
end