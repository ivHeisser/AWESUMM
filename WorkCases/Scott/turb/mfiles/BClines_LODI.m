

[minval,maxval,out1] = showsol('delP','BCtest_LODI', 30,0.0,0.0,3,0.5,0.01,3.0,1.0,2,1,0,1,0,'Pressure','s');
[minval,maxval,out2] = showsol('delP','BCtest_LODI', 48,0.0,0.0,3,0.5,0.01,3.0,1.0,2,1,0,1,0,'Pressure','s');
[minval,maxval,out3] = showsol('delP','BCtest_LODI', 65,0.0,0.0,3,0.5,0.01,3.0,1.0,2,1,0,1,0,'Pressure','s');
[minval,maxval,out4] = showsol('delP','BCtest_LODI', 83,0.0,0.0,3,0.5,0.01,3.0,1.0,2,1,0,1,0,'Pressure','s');
[minval,maxval,out5] = showsol('delP','BCtest_LODI',100,0.0,0.0,3,0.5,0.01,3.0,1.0,2,1,0,1,0,'Pressure','s');
close all
ofst=0.02;
plot(out1(1,:),out1(2,:)+ofst*4,out2(1,:),out2(2,:)+ofst*3,out3(1,:),out3(2,:)+ofst*2,out4(1,:),out4(2,:)+ofst*1,out5(1,:),out5(2,:)+ofst*0,'LineWidth',2)
lh=legend('Time = 0.30','Time = 0.48','Time = 0.65','Time = 0.83','Time = 1.00');
set(lh,'FontSize',18)
set(lh,'Location','SouthEast')
set(gca,'FontSize',18)
set(gca,'ylim',[-0.04,0.1])
ylabel('Pressure Perturbation offset by 0.02')
xlabel('x')
title('Non-Reflecting Wave for Hydrostatic Characteristic Boundary Conditions')