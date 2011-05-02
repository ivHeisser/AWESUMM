function showme_statread_turb
close all

dim=3;
j_mx=6;
np=32;
numfiles=6;
is = 0;%[10];
is2 = [3:6];
linestys = ['b' 'g' 'r' 'k' 'c' 'm'];
dolog=0;

logstats = 5+dim+j_mx+12*np;

for fiter=1:numfiles
    switch fiter
        case 1
            filebase='turb_case01';
        case 2
            filebase='turb_case02';
        case 3
            filebase='turb_case03';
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
    
    
    M=importdata(filename,' ',1);
    format long
    
    iter=0;
    while M.data(iter+1,1)<1.0e-10
        iter=iter+1;
    end
    if is==0
        is=2:39;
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
            otherwise
                varstr = 'time';
        end
        figure(i)
        set(gca,'FontSize',16)
        if (i<8 || i>12) && i~=38
            plot(M.data(iter:end,1),M.data(iter:end,i),linestys(fiter))
        else
            plot(M.data(iter+1:end,1),M.data(iter+1:end,i),linestys(fiter))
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

if dolog==1
    for fiter=1:numfiles
        switch fiter
            case 1
                filebase='turb_case01';
            case 2
                filebase='turb_case02';
            case 3
                filebase='turb_case03';
            case 4
                filebase='turb_case04';
            case 5
                filebase='turb_case05';
            case 6
                filebase='turb_case06';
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

