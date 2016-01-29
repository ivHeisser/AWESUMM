close all
clear all
a=linspace(0,1,50) % [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]
b=sind(a*360)*sind(20)^2+a

plot(a,b)
axis([0 1 0 1])