function showme_statread_turb
close all

dim=[3, 3, 3];
j_mx=[3, 5, 5];
np=[4, 64, 256];
numfiles=1;
is = 0;%40:86;
is2 = 0;%[3:6];
linestys = ['b' 'g' 'r' 'k' 'c' 'm'];
dostats=1;
dolog=1;
begoff=0;
endoff=0;
dorestart=0;
%donegcheck=1;

logstats = 5+dim+j_mx+12*np;

if dostats==1
    for fiter=1:numfiles
        switch fiter
            case 1
                filebase='turb_testy_5';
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
        % 37: CFLreport
        % 38: CFLconv
        % 39: CFLacou
        % 40: Ma
        % 41: maxsos
        % 42: dt
        % 43: VolXheavy
        % 44: VolXlight
        % 45: VolXmixed
        % 46: rho maxval
        % 47: rho minval
        % 48: rho aveval
        % 49: rhou maxval
        % 50: rhou minval
        % 51: rhou aveval
        % 52: rhov maxval
        % 53: rhov minval
        % 54: rhov aveval
        % 55: rhow maxval
        % 56: rhow minval
        % 57: rhow aveval
        % 58: u maxval
        % 59: u minval
        % 60: u aveval
        % 61: v maxval
        % 62: v minval
        % 63: v aveval
        % 64: w maxval
        % 65: w minval
        % 66: w aveval
        % 67: KE maxval
        % 68: KE minval
        % 69: KE aveval
        % 70: rhoe maxval
        % 71: rhoe minval
        % 72: rhoe aveval
        % 73: e maxval
        % 74: e minval
        % 75: e aveval
        % 76: rhoY maxval
        % 77: rhoY minval
        % 78: rhoY aveval
        % 79: Y maxval
        % 80: Y minval
        % 81: Y aveval
        % 82: X maxval
        % 83: X minval
        % 84: X aveval
        % 85: P maxval
        % 86: P minval
        % 87: P aveval
        % 88: T maxval
        % 89: T minval
        % 90: T aveval
        
        
        M=importdata(filename,' ',1);
        format long
        
        iter=0;
        while M.data(iter+1,1)<1.0e-10
            iter=iter+1;
        end
        if is==0
            is=2:90;
        end
        is=is(is>1);
        is=is(is<=90);
        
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
            if i<=42 || mod(i-42,3)==1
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
                        varstr = 'CFLreport';
                    case 38
                        varstr = 'CFLconv';
                    case 39
                        varstr = 'CFLacou';
                    case 40
                        varstr = 'Ma';
                    case 41
                        varstr = 'max speed of sound';
                    case 42
                        varstr = 'dt';
                    case 43
                        varstr = 'VolX';
                    case 46
                        varstr = 'rho';
                    case 49
                        varstr = 'rhou';
                    case 52
                        varstr = 'rhov';
                    case 55
                        varstr = 'rhow';
                    case 58
                        varstr = 'u';
                    case 61
                        varstr = 'v';
                    case 64
                        varstr = 'w';
                    case 67
                        varstr = 'KE';
                    case 70
                        varstr = 'rhoe';
                    case 73
                        varstr = 'e';
                    case 76
                        varstr = 'rhoY';
                    case 79
                        varstr = 'Y';
                    case 82
                        varstr = 'X';
                    case 85
                        varstr = 'P';
                    case 88
                        varstr = 'T';
                    otherwise
                        varstr = 'time';
                end
                figure(i)
                set(gca,'FontSize',16)
                if i>42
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
                filebase='turb_testy_5';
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

