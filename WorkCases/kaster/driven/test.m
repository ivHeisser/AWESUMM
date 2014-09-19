Rc = [0.0, 0.0];
om = pi/5;
T = 0:0.01:2;
Np = [401,401];
X = [linspace(-2,2,Np(1));linspace(-2,2,Np(2))];
Dist = zeros(Np);
a = 1;
b = 2;
r = 0.5;
for t = T
    for i = Np(1)
        for j = Np(2)
            Dist(i,j) = r - sqrt((X(1,i)-xc(1))^2 + (X(2,j) - xc(2))^2);
        end
    end
    surf(Dist, 'EdgeColor', 'None')
    hold on
    pause(0.01)
end