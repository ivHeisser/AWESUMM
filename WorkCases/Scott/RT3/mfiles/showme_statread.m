function showme_statread
close all

dim=[2,2,2];
j_mx=[4,4,4];
np=[4,4,8];
numfiles=1;
is = 0;%[10];
is2 = 0;%[3];
linestys = ['b' 'g' 'r' 'k' 'c' 'm'];
dostats=1;
dolog=0;
begoff=0;
endoff=0;
dorestart=2;
donegcheck=1;

logstats = 5+dim+j_mx+12*np;

if dostats==1
    for fiter=1:numfiles
        switch fiter
            case 1
                filebase='rt_testinRS';
            case 2
                filebase='rt_testin_105';
            case 3
                filebase='rt_testin_106';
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
        % 26: rho maxval
        % 27: rho minval
        % 28: rho aveval
        % 29: rhou maxval
        % 30: rhou minval
        % 31: rhou aveval
        % 32: rhov maxval
        % 33: rhov minval
        % 34: rhov aveval
        % 35: rhow maxval
        % 36: rhow minval
        % 37: rhow aveval
        % 38: u maxval
        % 39: u minval
        % 40: u aveval
        % 41: v maxval
        % 42: v minval
        % 43: v aveval
        % 44: w maxval
        % 45: w minval
        % 46: w aveval
        % 47: KE maxval
        % 48: KE minval
        % 49: KE aveval
        % 50: rhoe maxval
        % 51: rhoe minval
        % 52: rhoe aveval
        % 53: e maxval
        % 54: e minval
        % 55: e aveval
        % 56: rhoY maxval
        % 57: rhoY minval
        % 58: rhoY aveval
        % 59: Y maxval
        % 60: Y minval
        % 61: Y aveval
        % 62: X maxval
        % 63: X minval
        % 64: X aveval
        % 65: P maxval
        % 66: P minval
        % 67: P aveval
        % 68: T maxval
        % 69: T minval
        % 70: T aveval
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
            is=2:70+diffpts*5;
        end
        
        is=is(is>1);
        is=is(is<=70+diffpts*5);
        
        mytime=M.data(iter+begoff:end-endoff,1);
        mymasknums=ones(1,length(mytime));
        if dorestart==1
            curtime=mytime(1);
            for ii=2:length(mytime)
                if mytime(ii)>curtime
                    curtime=mytime(ii);
                else
                    mymasknums(ii)=0;
                end
            end
        elseif dorestart==2
            curtime=mytime(end);
            for ii=length(mytime)-1:-1:1
                if mytime(ii)<curtime
                    curtime=mytime(ii);
                else
                    mymasknums(ii)=0;
                end
            end
            
        end
        mymask = logical(mymasknums);
        
        for j=1:length(is)
            i=is(j);
            if i<=18 || (mod(i-18,3)==1 && i<=24 && i>18) || (mod(i-25,3)==1 && i<=70 && i>25) || (mod(i-70,5)==1 && i>70)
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
                        varstr = 'mixlayer';
                    case 22
                        varstr = 'VolX';
                    case 25
                        varstr = 'diffpts';
                    case 26
                        varstr = 'rho';
                    case 29
                        varstr = 'rhou';
                    case 32
                        varstr = 'rhov';
                    case 35
                        varstr = 'rhow';
                    case 38
                        varstr = 'u';
                    case 41
                        varstr = 'v';
                    case 44
                        varstr = 'w';
                    case 47
                        varstr = 'KE';
                    case 50
                        varstr = 'rhoe';
                    case 53
                        varstr = 'e';
                    case 56
                        varstr = 'rhoY';
                    case 59
                        varstr = 'Y';
                    case 62
                        varstr = 'X';
                    case 65
                        varstr = 'P';
                    case 68
                        varstr = 'T';
                    otherwise
                        varstr = 'time';
                end
                if i>70
                    varstr=['difflayer at y=',num2str(M.data(1,i)),' and z=', num2str(M.data(1,i+1))];
                end
                figure(i)
                set(gca,'FontSize',16)
                if i>18 && i<=70
                    myvar=M.data(iter+begoff:end-endoff,i);
                    myvar=myvar(mymask);
                    mytime1=mytime(mymask);
                    if donegcheck==1 && i==19
                        mytime1=mytime1(myvar>0);
                        myvar=myvar(myvar>0);
                    end
                    plot(mytime1,myvar,linestys(fiter))
                    hold on
                    myvar=M.data(iter+begoff:end-endoff,i+1);
                    myvar=myvar(mymask);
                    mytime1=mytime(mymask);
                    if i==19
                        myvar=-myvar;
                    end
                    if donegcheck==1 && i==19
                        mytime1=mytime1(myvar>0);
                        myvar=myvar(myvar>0);
                    end
                    plot(mytime1,myvar,linestys(fiter))
                    hold on
                    myvar=M.data(iter+begoff:end-endoff,i+2);
                    myvar=myvar(mymask);
                    mytime1=mytime(mymask);
                    if donegcheck==1 && i==19
                        mytime1=mytime1(myvar>0);
                        myvar=myvar(myvar>0);
                    end
                    plot(mytime1,myvar,linestys(fiter))
                elseif i>70
                    myvar=M.data(iter+begoff:end-endoff,i+2);
                    mytime1=mytime(mymask);
                    myvar=myvar(mymask);
                    if donegcheck==1
                        mytime1=mytime1(myvar>0);
                        myvar=myvar(myvar>0);
                    end
                    plot(mytime1,myvar,linestys(fiter))
                    hold on
                    myvar=M.data(iter+begoff:end-endoff,i+3);
                    mytime1=mytime(mymask);
                    myvar=-myvar(mymask);
                    if donegcheck==1
                        mytime1=mytime1(myvar>0);
                        myvar=myvar(myvar>0);
                    end
                    plot(mytime1,myvar,linestys(fiter))
                    hold on
                    myvar=M.data(iter+begoff:end-endoff,i+4);
                    mytime1=mytime(mymask);
                    myvar=myvar(mymask);
                    if donegcheck==1
                        mytime1=mytime1(myvar>0);
                        myvar=myvar(myvar>0);
                    end
                    plot(mytime1,myvar,linestys(fiter))
                else
                    myvar=M.data(iter+begoff:end-endoff,i);
                    plot(mytime(mymask),myvar(mymask),linestys(fiter))
                end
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
end

if dolog==1
    for fiter=1:numfiles
        switch fiter
            case 1
                filebase='rt_testinRS';
            case 2
                filebase='rt_testin_105';
            case 3
                filebase='rt_testin_106';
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
            is2=2:logstats(fiter);
        end
        
        mytime=M.data(iter+begoff:end-endoff,1);
        mymasknums=ones(1,length(mytime));
        if dorestart==1
            curtime=mytime(1);
            for ii=2:length(mytime)
                if mytime(ii)>curtime
                    curtime=mytime(ii);
                else
                    mymasknums(ii)=0;
                end
            end
        elseif dorestart==2
            curtime=mytime(end);
            for ii=length(mytime)-1:-1:1
                if mytime(ii)<curtime
                    curtime=mytime(ii);
                else
                    mymasknums(ii)=0;
                end
            end
            
        end
        mymask = logical(mymasknums);
        
        for j=1:length(is2)
            i=is2(j);
            if i<=5+dim(fiter)+j_mx(fiter) || i-5-dim(fiter)-j_mx(fiter)<=12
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
                if i>=5 && i<5+dim(fiter)
                    varstr=['nxyz in dir ',num2str(i-4)];
                end
                if i==5+dim(fiter)
                    varstr = 'eps';
                end
                if i>5+dim(fiter) && i<=5+dim(fiter)+j_mx(fiter)
                    varstr=['nwlt on j=',num2str(i-5-dim(fiter))];
                end
                if i>5+dim(fiter)+j_mx(fiter)
                    npiter = i-5-dim(fiter)-j_mx(fiter);
                    %proc = floor((npiter-1)/12);
                    switch mod(npiter,12)
                        case 1
                            varstr='NWLT';
                            %varstr=['NWLT on proc=',num2str(proc)];
                        case 2
                            varstr='GHO';
                            %varstr=['GHO on proc=',num2str(proc)];
                        case 3
                            varstr='SEND';
                            %varstr=['SEND on proc=',num2str(proc)];
                        case 4
                            varstr='RECV';
                            %varstr=['RECV on proc=',num2str(proc)];
                        case 5
                            varstr='TIMER1';
                            %varstr=['TIMER1 on proc=',num2str(proc)];
                        case 6
                            varstr='TIMER2';
                            %varstr=['TIMER2 on proc=',num2str(proc)];
                        case 7
                            varstr='TIMER3';
                            %varstr=['TIMER3 on proc=',num2str(proc)];
                        case 8
                            varstr='TIMER4';
                            %varstr=['TIMER4 on proc=',num2str(proc)];
                        case 9
                            varstr='TIMER5';
                            %varstr=['TIMER5 on proc=',num2str(proc)];
                        case 10
                            varstr='TIMER6';
                            %varstr=['TIMER6 on proc=',num2str(proc)];
                        case 11
                            varstr='TIMER7';
                            %varstr=['TIMER7 on proc=',num2str(proc)];
                        case 0
                            varstr='TIMER8';
                            %varstr=['TIMER8 on proc=',num2str(proc)];
                    end
                end
                figure(i+100)
                set(gca,'FontSize',16)
                if i>5+dim(fiter)
                    for jj=1:np(fiter)
                        myvar=M.data(iter+begoff:end-endoff,i+(jj-1)*12);
                        plot(mytime(mymask),myvar(mymask),linestys(fiter))
                        hold on
                    end
                else
                    myvar=M.data(iter+begoff:end-endoff,i);
                    plot(mytime(mymask),myvar(mymask),linestys(fiter))
                end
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
end

