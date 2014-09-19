function dist2
clc
figure
Pts.nx = 501; Pts.ny = 501;
Pts.Lx = 2; Pts.Ly = 2;
Pts.xmin = -0.5; Pts.xmax = Pts.xmin + Pts.Lx;
Pts.ymin = 0; Pts.ymax = Pts.ymin + Pts.Ly;
X = zeros(Pts.nx, Pts.ny, 2);
for ix = 1:Pts.nx
	for iy = 1:Pts.ny
        X(ix, iy, 1) = Pts.xmin + (ix-1)*Pts.Lx/(Pts.nx - 1);
        X(ix, iy, 2) = Pts.ymin + (iy-1)*Pts.Ly/(Pts.ny - 1);
	end
end
% x = [1,2; 2,3; 3,1]; y = [1,4; 4,1; 1,1];
% x = [1,2; 2,4; 4,1]; y = [1,2; 2,1; 1,1];
% x = [1,2; 2,3; 3,3; 3,1]; y = [1,2; 2,2; 2,1; 1,1];
% x = [1,2,3,3]; y = [1,2,2,1];
% x = [-4,0,4,0]; y = [0,1,0,-1];
% x = [0,-1,1]; y = [0,1,0];
x = [0.28,1,1.5]; y = [0,0.28+tan(10*pi/180),0.28+tan(10*pi/180)];
% x = [1,2,1,2,3,4,5,4,5,3]; y = [1,2,3,3,4,3,3,2,1,2];
% x = zeros(1, 5); y = zeros(1, 5);
% x = cos(pi*(0:4)/(2.5)); y = sin(pi*(0:4)/(2.5));
% x = [x, x(1)]; y = [y, y(1)];

D = dist_segm(x,y, X, Pts);
D = LapSmooth(D);
s = surf(X(:, :, 1), X(:, :, 2), D);
set(s, 'EdgeColor', 'None')
view([0, 90])
set(gca,'DataAspectRatio',[1,1,1])
colorbar
colormap(jet(128))
hold on
plot3(x, y, 1.01*max(max(D))*ones(size(x)), 'Color', 'k', 'LineWidth', 2)

function D = dist_segm(x,y, X, Pts)
% axes rotation
D = zeros(Pts.nx, Pts.ny);
D1 = zeros(Pts.nx, Pts.ny);
ns = size(x, 2);
for is = 1:ns-1
    X1 = zeros(size(X));
    xlocal = x([is, is+1]);
    ylocal = y([is, is+1]);
	r = [xlocal(2) - xlocal(1), ylocal(2) - ylocal(1)];
    R = sqrt(sum(r.^2));
    cosa = r(1)/R; sina = r(2)/R;
    for ix = 1:Pts.nx
        for iy = 1:Pts.ny
           X1(ix, iy, 1) = (X(ix, iy, 1)-xlocal(1))*cosa + (X(ix, iy, 2)-ylocal(1))*sina;
           X1(ix, iy, 2) = -(X(ix, iy, 1)-xlocal(1))*sina + (X(ix, iy, 2)-ylocal(1))*cosa;
        end
    end
    for ix = 1:Pts.nx
        for iy = 1:Pts.ny
            if X1(ix, iy, 2) > 0
                if X1(ix, iy, 1) <= 0
                    D1(ix, iy) =  -sqrt(X1(ix, iy, 1)^2 + X1(ix, iy, 2)^2);
                elseif X1(ix, iy, 1) >= R
                    D1(ix, iy) = -sqrt((X1(ix, iy, 1)-R)^2 + X1(ix, iy, 2)^2);
                else
                    D1(ix, iy) = -X1(ix, iy, 2);
                end
            else
                if X1(ix, iy, 1) <= 0
                    D1(ix, iy) =  sqrt(X1(ix, iy, 1)^2 + X1(ix, iy, 2)^2);
                elseif X1(ix, iy, 1) >= R
                    D1(ix, iy) = sqrt((X1(ix, iy, 1)-R)^2 + X1(ix, iy, 2)^2);
                else
                    D1(ix, iy) = -X1(ix, iy, 2);
                end
            end
        end
    end
    if is == 1
        D = D1;
    else
        for ix = 1:Pts.nx
            for iy = 1:Pts.ny
                if D(ix, iy) < 0 && D1(ix, iy) < 0
                    D(ix, iy) = max(D(ix, iy), D1(ix, iy));
                else
                    D(ix, iy) = min(D(ix, iy), D1(ix, iy));
                end
            end
        end
    end
end

function LD = LapSmooth(D)
e = 1e-1; % smoothing parameter
[n,m] = size(D);
LD = D;
for i = 1:20
    for ix = 2:n-1
        for iy = 2:m-1
            if D(ix, iy) >= 0
                LD(ix, iy) = D(ix, iy) + e*(...
                    D(ix-1, iy+1) + D(ix, iy+1) + D(ix+1, iy+1) + ...
                    D(ix-1, iy) - 8*D(ix, iy) + D(ix+1, iy) + ...
                    D(ix-1, iy-1) + D(ix, iy-1) + D(ix+1, iy-1));
            end
        end
    end
    D = LD;
end