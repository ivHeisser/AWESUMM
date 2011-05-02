function showme_statread
close all

dim=2;
j_mx=6;
np=32;
numfiles=3;
is = 0;%[1:10];
is2 = [3];
linestys = ['b' 'g' 'r' 'k' 'c' 'm'];
dolog=1;

logstats = 5+dim+j_mx+12*np;

for fiter=1:numfiles
    switch fiter
        case 1
            filebase='rt_case01';
        case 2
            filebase='rt_case02';
        case 3
            filebase='rt_case03';
        otherwise
            filebase='rt_case01';
    end
    
    filename = strcat('../stats/',filebase,'.stats.p0.txt');
    
    % 1:  time
    % 2:  eps
    % 3:  nwlt
    % 4:  nper
    % 5:  comp
    % 6:  npermax
    % 7:  compmax
    % 8:  cpu
    % 9:  denscl
    % 10: velscl
    % 11: prsscl
    % 12: spcscl
    % 13: vonscl
    % 14: tmpscl
    % 15: sonscl
    % 16: Ma
    % 17: CFL
    % 18: dt
    % 19: layertop
    % 20: layerbot
    % 21: layerwid
    % 22: VolXtop
    % 23: VolXbot
    % 24: VolXmix
    % 25: diffpts
    % ..: ydiff
    % ..: zdiff
    % ..: difflayer
    
    M=importdata(filename,' ',1);
        
    format long
    
    iter=0;
    while M.data(iter+1,1)<1.0e-10
        iter=iter+1;
    end
    
    diffpts=M.data(1,25);
    
    if is==0
        is=2:25+diffpts*5;
    end
    
    for j=1:length(is)
        i=is(j);
        xstr='time';
        switch i
            case 2
                varstr='eps';
            case 3
                varstr='nwlt';
            case 4
                varstr = 'nper';
            case 5
                varstr = 'comp';
            case 6
                varstr = 'npermax';
            case 7
                varstr = 'compmax';
            case 8
                varstr = 'cpu';
            case 9
                varstr = 'denscl';
            case 10
                varstr = 'velscl';
            case 11
                varstr = 'prsscl';
            case 12
                varstr = 'spcscl';
            case 13
                varstr = 'vonscl';
            case 14
                varstr = 'tmpscl';
            case 15
                varstr = 'sonscl';
            case 16
                varstr = 'Ma';
            case 17
                varstr = 'CFL';
            case 18
                varstr = 'dt';
            case 19
                varstr = 'layertop';
            case 20
                varstr = 'layerbot';
            case 21
                varstr = 'layerwid';
            case 22
                varstr = 'VolXtop';
            case 23
                varstr = 'VolXbot';
            case 24
                varstr = 'VolXmix';
            case 25
                varstr = 'diffpts';
            otherwise
                varstr = 'time';
        end
        if i>25
            if mod(i,5)==0
                varstr=['difflayer at y=',num2str(M.data(1,i-4)),' and z=', num2str(M.data(1,i-3))];
            end
            if mod(i,5)==4
                varstr=['diffbot at y=',num2str(M.data(1,i-3)),' and z=', num2str(M.data(1,i-2))];
            end
            if mod(i,5)==3
                varstr=['difftop at y=',num2str(M.data(1,i-2)),' and z=', num2str(M.data(1,i-1))];
            end
        end
        if i<=25 || mod(i-1,5)>1
            %if (i<8 || i>12) && i~=35
            mytime=M.data(iter:end,1);
            myvar=M.data(iter:end,i);
            if i>25
                if mod(i,5)==4
                    fac=-1;
                else
                    fac=1;
                end
                mytime=mytime(fac*myvar>0);
                myvar=myvar(fac*myvar>0);
            end
            figure(i)
            set(gca,'FontSize',16)
            plot(mytime,myvar,linestys(fiter))
            %if i>25
            %    hold on
            %end
            %else
            %    plot(M.data(iter+1:end,1),M.data(iter+1:end,i))
            %end
            display(['For i=',num2str(i),'   ',varstr])
            xlabel(xstr)
            ylabel(varstr)
            set(gca,'FontSize',16)
            hold on
            if (fiter==numfiles) 
                hold off
            end
            %        pause
        end
    end
    %hold off
end

if dolog==1
for fiter=1:numfiles
    switch fiter
        case 1
            filebase='rt_case01';
        case 2
            filebase='rt_case02';
        case 3
            filebase='rt_case03';
        otherwise
            filebase='rt_case01';
    end
    
    filename = strcat('../results/',filebase,'.p0_log');
      
    % 1:                  time     
    % 2:                  dt
    % 3:                  j_lev
    % 4:                  nwlt
    % 4+(1:dim):          nxyz(:)
    % 5+dim:              eps
    % 5+dim+(1:j_mx):     jnwlt(:)
    % 5+dim+j_mx+
    %     np X | 1:       NWLT
    %          | 2:       GHO
    %          | 3:       SEND
    %          | 4:       RECV
    %          | (5:14):  TIMERS(1:8)
    %  ------------------------------------
    %  !   timers:  1 - inputs and initializations   / reset after IC ==>  total time integration time, CUMULATIVE
    %  !            2 - adapt to initial conditions  / reset after IC ==>  main time integration loop time for each timestep
    %  !            3 - adapt_grid                   / reset after IC ==>  adapt_grid, CUMULATIVE
    %  !            4 - time advancement (time_adv_cn or kry_time_step) for each time step
    %  !            5 - parallel_migrate             / reset after IC ==>  parallel_migrate, CUMULATIVE
    %  !            6 - parallel communicators       / reset after IC ==>  parallel communicators, CUMULATIVE
    %  !            7 - wlt transform in main for each time step
    %  !            8 - calculate cfl for each time step
    %  ------------------------------------
    
    M=importdata(filename,' ',11);
        
    format long
    
    iter=0;
    while M.data(iter+1,1)<1.0e-10
        iter=iter+1;
    end
    
    if is2==0
        is2=2:logstats;
    end
    
    for j=1:length(is2)
        i=is2(j);
        xstr='time';
        switch i
            case 2
                varstr='dt';
            case 3
                varstr='jlev';
            case 4
                varstr = 'nwlt';
            otherwise
                varstr = 'time';
        end
        if i>=5 && i<5+dim
            varstr=['nxyz in dir ',num2str(i-4)];
        end 
        if i==5+dim
            varstr = 'eps';
        end
        if i>5+dim && i<=5+dim+j_mx
            varstr=['nwlt on j=',num2str(i-4-dim)];
        end 
        if i>5+dim+j_mx
            npiter = i-5-dim-j_mx;
            proc = floor((npiter-1)/12);
            switch mod(npiter,12)
                case 1
                    varstr=['NWLT on proc=',num2str(proc)];
                case 2
                    varstr=['GHO on proc=',num2str(proc)];
                case 3
                    varstr=['SEND on proc=',num2str(proc)];
                case 4
                    varstr=['RECV on proc=',num2str(proc)];     
                case 5
                    varstr=['TIMER1 on proc=',num2str(proc)];  
                case 6
                    varstr=['TIMER2 on proc=',num2str(proc)];  
                case 7
                    varstr=['TIMER3 on proc=',num2str(proc)];  
                case 8
                    varstr=['TIMER4 on proc=',num2str(proc)];  
                case 9
                    varstr=['TIMER5 on proc=',num2str(proc)];  
                case 10
                    varstr=['TIMER6 on proc=',num2str(proc)];  
                case 11
                    varstr=['TIMER7 on proc=',num2str(proc)];  
                case 0
                    varstr=['TIMER8 on proc=',num2str(proc)];
            end
        end
        mytime=M.data(iter:end,1);
        myvar=M.data(iter:end,i);
        figure(i+100)
        set(gca,'FontSize',16)
        plot(mytime,myvar,linestys(fiter))
        display(['For i=',num2str(i),'   ',varstr])
        xlabel(xstr)
        ylabel(varstr)
        set(gca,'FontSize',16)
        hold on
        if (fiter==numfiles)
            hold off
        end
    end
end
end
