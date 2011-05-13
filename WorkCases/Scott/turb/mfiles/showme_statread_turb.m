function showme_statread_turb
close all

dim=[3, 3, 3];
j_mx=[2, 5, 5];
np=[4, 64, 256];
numfiles=1;
is = 0;%40:86;
is2 = 0;%[3:6];
linestys = ['b' 'g' 'r' 'k' 'c' 'm'];
dostats=0;
dolog=1;
begoff=0;
endoff=0;
dorestart=2;
donegcheck=1;

logstats = 5+dim+j_mx+12*np;

if dostats==1
    for fiter=1:numfiles
        switch fiter
            case 1
                filebase='turb_testRS_1';
            case 2
                filebase='turb_case41';
            case 3
                filebase='turb_case42';
            case 4
                filebase='turb_case04';
            case 5
                filebase='turb_case05';
            case 6
                filebase='turb_case06';
            otherwise
                filebase='turb_case01';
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
        % 13: Re
        % 14: Ret
        % 15: Rei
        % 16: Rek
        % 17: lambda
        % 18: ldiss
        % 19: eta
        % 20: etamax
        % 21: etamin
        % 22: delta
        % 23: deltaeta
        % 24: uprime
        % 25: ueta
        % 26: diss
        % 27: KE
        % 28: nuave
        % 29: Smodavg
        % 30: Sbar
        % 31: bDave
        % 32: Ymodavg
        % 33: dissY
        % 34: Cf0
        % 35: teta
        % 36: teddy
        % 37: Ma
        % 38: CFL
        % 39: dt
        % 40: rho maxval
        % 41: rho minval
        % 42: rho aveval
        % 43: rhou maxval
        % 44: rhou minval
        % 45: rhou aveval
        % 46: rhov maxval
        % 47: rhov minval
        % 48: rhov aveval
        % 49: rhow maxval
        % 50: rhow minval
        % 51: rhow aveval
        % 52: u maxval
        % 53: u minval
        % 54: u aveval
        % 55: v maxval
        % 56: v minval
        % 57: v aveval
        % 58: w maxval
        % 59: w minval
        % 60: w aveval
        % 61: KE maxval
        % 62: KE minval
        % 63: KE aveval
        % 64: rhoe maxval
        % 65: rhoe minval
        % 66: rhoe aveval
        % 67: e maxval
        % 68: e minval
        % 69: e aveval
        % 70: rhoY maxval
        % 71: rhoY minval
        % 72: rhoY aveval
        % 73: Y maxval
        % 74: Y minval
        % 75: Y aveval
        % 76: X maxval
        % 77: X minval
        % 78: X aveval
        % 79: P maxval
        % 80: P minval
        % 81: P aveval
        % 82: T maxval
        % 83: T minval
        % 84: T aveval
        
        
        M=importdata(filename,' ',1);
        format long
        
        iter=0;
        while M.data(iter+1,1)<1.0e-10
            iter=iter+1;
        end
        if is==0
            is=2:84;
        end
        is=is(is>1);
        is=is(is<=84);
        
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
            if i<=39 || mod(i-39,3)==1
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
                        varstr = 'Re';
                    case 14
                        varstr = 'Ret';
                    case 15
                        varstr = 'Rei';
                    case 16
                        varstr = 'Rek';
                    case 17
                        varstr = 'lambda';
                    case 18
                        varstr = 'ldiss';
                    case 19
                        varstr = 'eta';
                    case 20
                        varstr = 'etamax';
                    case 21
                        varstr = 'etamin';
                    case 22
                        varstr = 'delta';
                    case 23
                        varstr = 'deltaeta';
                    case 24
                        varstr = 'uprime';
                    case 25
                        varstr = 'ueta';
                    case 26
                        varstr = 'diss';
                    case 27
                        varstr = 'KE';
                    case 28
                        varstr = 'nuave';
                    case 29
                        varstr = 'Smodavg';
                    case 30
                        varstr = 'Sbar';
                    case 31
                        varstr = 'bDave';
                    case 32
                        varstr = 'Ymodavg';
                    case 33
                        varstr = 'dissY';
                    case 34
                        varstr = 'Cf0';
                    case 35
                        varstr = 'teta';
                    case 36
                        varstr = 'teddy';
                    case 37
                        varstr = 'Ma';
                    case 38
                        varstr = 'CFL';
                    case 39
                        varstr = 'dt';
                    case 40
                        varstr = 'rho';
                    case 43
                        varstr = 'rhou';
                    case 46
                        varstr = 'rhov';
                    case 49
                        varstr = 'rhow';
                    case 52
                        varstr = 'u';
                    case 55
                        varstr = 'v';
                    case 58
                        varstr = 'w';
                    case 61
                        varstr = 'KE';
                    case 64
                        varstr = 'rhoe';
                    case 67
                        varstr = 'e';
                    case 70
                        varstr = 'rhoY';
                    case 73
                        varstr = 'Y';
                    case 76
                        varstr = 'X';
                    case 79
                        varstr = 'P';
                    case 82
                        varstr = 'T';
                    otherwise
                        varstr = 'time';
                end
                figure(i)
                set(gca,'FontSize',16)
                if i>39
                    myvar=M.data(iter+begoff:end-endoff,i);
                    plot(mytime(mymask),myvar(mymask),linestys(fiter))
                    hold on
                    myvar=M.data(iter+begoff:end-endoff,i+1);
                    plot(mytime(mymask),myvar(mymask),linestys(fiter))
                    hold on
                    myvar=M.data(iter+begoff:end-endoff,i+2);
                    plot(mytime(mymask),myvar(mymask),linestys(fiter))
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
                filebase='turb_testRS_1';
            case 2
                filebase='turb_case41';
            case 3
                filebase='turb_case42';
            otherwise
                filebase='turb_case01';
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

