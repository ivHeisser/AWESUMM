function [timeout, varsout, breaks] = showme_statread(filebase,dim,j_mx,np,is,maxtime)

sis=is(is>1);
lis=-is(is<1);

linestys = 'b';
begoff=0;
endoff=0;
dorestart=2;
donegcheck=1;
dovels=1;
myavgnum=1700;

logstats = 5+dim+j_mx+12*np;

curind=1;
breaks=1;

if not(isempty(sis))
    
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
    % 16: CFLreport
    % 17: CFLconv
    % 18: CFLacou
    % 19: Ma
    % 20: maxsos
    % 21: dt
    % 22: layertop
    % 23: layerbot
    % 24: layerwid
    % 25: VolXtop
    % 26: VolXbot
    % 27: VolXmix
    % 28: diffpts
    % 29: rho maxval
    % 30: rho minval
    % 31: rho aveval
    % 32: rhou maxval
    % 33: rhou minval
    % 34: rhou aveval
    % 35: rhov maxval
    % 36: rhov minval
    % 37: rhov aveval
    % 38: rhow maxval
    % 39: rhow minval
    % 40: rhow aveval
    % 41: u maxval
    % 42: u minval
    % 43: u aveval
    % 44: v maxval
    % 45: v minval
    % 46: v aveval
    % 47: w maxval
    % 48: w minval
    % 49: w aveval
    % 50: KE maxval
    % 51: KE minval
    % 52: KE aveval
    % 53: rhoe maxval
    % 54: rhoe minval
    % 55: rhoe aveval
    % 56: e maxval
    % 57: e minval
    % 58: e aveval
    % 59: rhoY maxval
    % 60: rhoY minval
    % 61: rhoY aveval
    % 62: Y maxval
    % 63: Y minval
    % 64: Y aveval
    % 65: X maxval
    % 66: X minval
    % 67: X aveval
    % 68: P maxval
    % 69: P minval
    % 70: P aveval
    % 71: T maxval
    % 72: T minval
    % 73: T aveval
    % ..: ydiff
    % ..: zdiff
    % ..: difflayer
    
    M=importdata(filename,' ',1);
    
    format long
    
    iter=0;
    while M.data(iter+1,1)<1.0e-10
        iter=iter+1;
    end
    
    diffpts=M.data(1,28);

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
    
    for j=1:length(sis)
        i=sis(j);
        if i<=21 || (mod(i-21,3)==1 && i<=27 && i>11) || (mod(i-28,3)==1 && i<=73 && i>28) || (mod(i-73,5)==1 && i>73)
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
                    varstr = 'CFLreport';
                case 17
                    varstr = 'CFLconv';
                case 18
                    varstr = 'CFLacou';
                case 19
                    varstr = 'Ma';
                case 20
                    varstr = 'max speed of sound';
                case 21
                    varstr = 'dt';
                case 22
                    varstr = 'mixlayer';
                case 25
                    varstr = 'VolX';
                case 28
                    varstr = 'diffpts';
                case 29
                    varstr = 'rho';
                case 32
                    varstr = 'rhou';
                case 35
                    varstr = 'rhov';
                case 38
                    varstr = 'rhow';
                case 41
                    varstr = 'u';
                case 44
                    varstr = 'v';
                case 47
                    varstr = 'w';
                case 50
                    varstr = 'KE';
                case 53
                    varstr = 'rhoe';
                case 56
                    varstr = 'e';
                case 59
                    varstr = 'rhoY';
                case 62
                    varstr = 'Y';
                case 65
                    varstr = 'X';
                case 68
                    varstr = 'P';
                case 71
                    varstr = 'T';
                otherwise
                    varstr = 'time';
            end
            if i>73
                varstr=['difflayer at y=',num2str(M.data(1,i)),' and z=', num2str(M.data(1,i+1))];
            end
            if i>21 && i<=73
                myvar=M.data(iter+begoff:end-endoff,i);
                myvar=myvar(mymask);
                mytime1=mytime(mymask);
                if donegcheck==1 && i==22
                    mytime1=mytime1(myvar>0);
                    myvar=myvar(myvar>0);
                end
                if dovels==1 && i==22
                    [myveltimet, myvelt] = calcvel(mytime1,myvar,myavgnum);
                end
                myvar=myvar(mytime1<=maxtime);
                mytime1=mytime1(mytime1<=maxtime);
                newind=curind+length(myvar);
                breaks = [breaks newind];
                timeout(curind:newind-1)=mytime1;
                varsout(curind:newind-1)=myvar;
                curind=newind;
                
                myvar=myvelt(myveltimet<=maxtime);
                mytime1=myveltimet(myveltimet<=maxtime);
                newind=curind+length(myvar);
                breaks = [breaks newind];
                timeout(curind:newind-1)=mytime1;
                varsout(curind:newind-1)=myvar;
                curind=newind;
                
                myvar=M.data(iter+begoff:end-endoff,i+1);
                myvar=myvar(mymask);
                mytime1=mytime(mymask);
                if i==22
                    myvar=-myvar;
                end
                if donegcheck==1 && i==22
                    mytime1=mytime1(myvar>0);
                    myvar=myvar(myvar>0);
                end
                if dovels==1 && i==22
                    [myveltimeb, myvelb] = calcvel(mytime1,myvar,myavgnum);
                end
                myvar=myvar(mytime1<=maxtime);
                mytime1=mytime1(mytime1<=maxtime);
                newind=curind+length(myvar);
                breaks = [breaks newind];
                timeout(curind:newind-1)=mytime1;
                varsout(curind:newind-1)=myvar;
                curind=newind;
                
                myvar=myvelb(myveltimeb<=maxtime);
                mytime1=myveltimeb(myveltimeb<=maxtime);
                newind=curind+length(myvar);
                breaks = [breaks newind];
                timeout(curind:newind-1)=mytime1;
                varsout(curind:newind-1)=myvar;
                curind=newind;                
                
                myvar=M.data(iter+begoff:end-endoff,i+2);
                myvar=myvar(mymask);
                mytime1=mytime(mymask);
                if donegcheck==1 && i==22
                    mytime1=mytime1(myvar>0);
                    myvar=myvar(myvar>0);
                end
                if dovels==1 && i==22
                    [myveltimew, myvelw] = calcvel(mytime1,myvar,myavgnum);
                end
                myvar=myvar(mytime1<=maxtime);
                mytime1=mytime1(mytime1<=maxtime);
                newind=curind+length(myvar);
                breaks = [breaks newind];
                timeout(curind:newind-1)=mytime1;
                varsout(curind:newind-1)=myvar;
                curind=newind;
                
                myvar=myvelw(myveltimew<=maxtime);
                mytime1=myveltimew(myveltimew<=maxtime);
                newind=curind+length(myvar);
                breaks = [breaks newind];
                timeout(curind:newind-1)=mytime1;
                varsout(curind:newind-1)=myvar;
                curind=newind;                                
                
            elseif i>73
                myvar=M.data(iter+begoff:end-endoff,i+2);
                mytime1=mytime(mymask);
                myvar=myvar(mymask);
                if donegcheck==1
                    mytime1=mytime1(myvar>0);
                    myvar=myvar(myvar>0);
                end
                myvar=myvar(mytime1<=maxtime);
                mytime1=mytime1(mytime1<=maxtime);
                newind=curind+length(myvar);
                breaks = [breaks newind];
                timeout(curind:newind-1)=mytime1;
                varsout(curind:newind-1)=myvar;
                curind=newind;                
                
                myvar=M.data(iter+begoff:end-endoff,i+3);
                mytime1=mytime(mymask);
                myvar=-myvar(mymask);
                if donegcheck==1
                    mytime1=mytime1(myvar>0);
                    myvar=myvar(myvar>0);
                end
                myvar=myvar(mytime1<=maxtime);
                mytime1=mytime1(mytime1<=maxtime);
                newind=curind+length(myvar);
                breaks = [breaks newind];
                timeout(curind:newind-1)=mytime1;
                varsout(curind:newind-1)=myvar;
                curind=newind;                
                
                myvar=M.data(iter+begoff:end-endoff,i+4);
                mytime1=mytime(mymask);
                myvar=myvar(mymask);
                if donegcheck==1
                    mytime1=mytime1(myvar>0);
                    myvar=myvar(myvar>0);
                end
                myvar=myvar(mytime1<=maxtime);
                mytime1=mytime1(mytime1<=maxtime);
                newind=curind+length(myvar);
                breaks = [breaks newind];
                timeout(curind:newind-1)=mytime1;
                varsout(curind:newind-1)=myvar;
                curind=newind;                
                
            else
                myvar=M.data(iter+begoff:end-endoff,i);
                mytime1=mytime(mymask);                
                myvar=myvar(mytime1<=maxtime);
                mytime1=mytime1(mytime1<=maxtime);
                newind=curind+length(myvar);
                breaks = [breaks newind];
                timeout(curind:newind-1)=mytime1;
                varsout(curind:newind-1)=myvar;
                curind=newind;                
            end
            display(['For i=',num2str(i),'   ',varstr])
        end
    end
end

if not(isempty(lis))
    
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
        i=lis(j);
        if i<=5+dim+j_mx || i-5-dim-j_mx<=12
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
                varstr=['nwlt on j=',num2str(i-5-dim)];
            end
            if i>5+dim+j_mx
                npiter = i-5-dim-j_mx;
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
            if i>5+dim
                for jj=1:np
                    myvar=M.data(iter+begoff:end-endoff,i+(jj-1)*12);
                    mytime1=mytime(mymask);
                    myvar=myvar(mytime1<=maxtime);
                    mytime1=mytime1(mytime1<=maxtime);
                    newind=curind+length(myvar);
                    breaks = [breaks newind];
                    timeout(curind:newind-1)=mytime1;
                    varsout(curind:newind-1)=myvar;
                    curind=newind;
                end
            else
                myvar=M.data(iter+begoff:end-endoff,i);
                mytime1=mytime(mymask);
                myvar=myvar(mytime1<=maxtime);
                mytime1=mytime1(mytime1<=maxtime);
                newind=curind+length(myvar);
                breaks = [breaks newind];
                timeout(curind:newind-1)=mytime1;
                varsout(curind:newind-1)=myvar;
                curind=newind;
            end
            display(['For i=',num2str(i),'   ',varstr])
        end
    end
end
end

function [veltime, vel] = calcvel(time1,var,avgnum)

smootht=zeros(1,floor(length(time1)/avgnum)-1);
smoothv=smootht;

for i=1:floor(length(time1)/avgnum)-1
    itst=avgnum*(i-1)+1;
    smootht(i)=sum(time1(itst:itst+avgnum-1))/avgnum;
    smoothv(i)=sum(var(itst:itst+avgnum-1))/avgnum;
end
vel=1/2*((smoothv(3:end)-smoothv(2:end-1))./(smootht(3:end)-smootht(2:end-1)) + (smoothv(2:end-1)-smoothv(1:end-2))./(smootht(2:end-1)-smootht(1:end-2)));
veltime=smootht(2:end-1);
end

