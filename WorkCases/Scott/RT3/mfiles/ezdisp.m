function ezdisp(file)
close all

vals=textread(file,'%f');
x=vals(1:3:end);
y=vals(2:3:end);
v=vals(3:3:end);

plot3(x,y,v,'.')

%contourf(vals(1:3:4),vals(2:3:5),vals(3:3:6))
%contourf(vals(1:3:end),vals(2:3:end),vals(3:3:end))
%contourf(vals(1:mysz),vals(mysz+1:2*mysz),vals(2*mysz+1:3*mysz))
xlabel('x','FontSize',18)
ylabel('y','FontSize',18)
title('Solution','FontSize',18)
colorbar

end