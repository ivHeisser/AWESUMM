function mask(type)
if nargin == 0
	type = 1;
end
switch type
	case {1, 'circle'}
		x0 = 1; y0 = 1; r = 0.75;
		ang = 0:pi/100:2*pi;
		x = x0 + r*sin(ang); y = y0 + r*cos(ang);
		z = 0*x + 10;
		fill(x, y, 'k')
	case {2, 'polynomial'}
		xw = 0.28; yw = 0; wa = 25; L = 1.5;
		x = [xw:0.01:L, L]; y = [(x - xw)*tan(wa), 0];
		fill(x, y, 'k')
	case {3, 'many circles'}
		X0 = [0.3, 0.7, 1, 1.7, 1.7]; Y0 = [1.1, 0.5, 1.5, 0, 2]; R = [0.1, 0.2, 0.3, 0.2, 0.2];
		for i = 1:5
			x0 = X0(i); y0 = Y0(i); r = R(i);
			[x, y] = circs(x0, y0, r);
			fill(x, y, 'k')
		end
end
z = 0*x + 10;

function [x, y] = circs(x0, y0, r)
p = 0:pi/100:2*pi;
x = x0 + r*sin(p); y = y0 + r*cos(p);