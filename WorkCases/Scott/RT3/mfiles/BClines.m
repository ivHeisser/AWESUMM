

[minval,maxval,out1] = showsol('delP','BCtest_SLIP',30,0.0,0.0,3,0.5,0.01,3.0,1.0,2,1,0,1,0,'Pressure','s');
[minval,maxval,out2] = showsol('delP','BCtest_SLIP',48,0.0,0.0,3,0.5,0.01,3.0,1.0,2,1,0,1,0,'Pressure','s');
[minval,maxval,out3] = showsol('delP','BCtest_SLIP',65,0.0,0.0,3,0.5,0.01,3.0,1.0,2,1,0,1,0,'Pressure','s');
[minval,maxval,out4] = showsol('delP','BCtest_SLIP',83,0.0,0.0,3,0.5,0.01,3.0,1.0,2,1,0,1,0,'Pressure','s');
[minval,maxval,out5] = showsol('delP','BCtest_SLIP',100,0.0,0.0,3,0.5,0.01,3.0,1.0,2,1,0,1,0,'Pressure','s');
close all
plot(out1(1,:),out1(2,:)+0.02*4,out2(1,:),out2(2,:)+0.02*3,out3(1,:),out3(2,:)+0.02*2,out4(1,:),out4(2,:)+0.02*1,out5(1,:),out5(2,:)+0.02*0,'LineWidth',2)
lh=legend('Time = 0.30','Time = 0.48','Time = 0.65','Time = 0.83','Time = 1.00');
set(lh,'FontSize',18)
set(lh,'Location','SouthEast')
set(gca,'FontSize',18)
ylabel('Pressure Perturbation offset by 0.02')
xlabel('x')
title('Wave Reflection for Wall Boundary Conditions')