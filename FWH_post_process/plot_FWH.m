function plot_FWH

fid=fopen('t_1.dat');
c1 = fscanf(fid,'%f %f',[2 inf]);
status=fclose(fid);

fid=fopen('t_2.dat');
c2 = fscanf(fid,'%f %f',[2 inf]);
status=fclose(fid);

fid=fopen('t_3.dat');
c3 = fscanf(fid,'%f %f',[2 inf]);
status=fclose(fid);

fid=fopen('t_4.dat');
c4 = fscanf(fid,'%f %f',[2 inf]);
status=fclose(fid);

plot(c1(1,:), c1(2,:), 'r')
hold on;
plot(c2(1,:), c2(2,:), 'b')
hold on;
plot(c3(1,:), c3(2,:), 'g')
hold on;
plot(c4(1,:), c4(2,:), 'k')
hold on;

grid on;

legend('obs1','obs2','obs3','obs4')