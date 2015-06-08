function [outstuff] = showme_statread_new(filebase,At,numdts)
close all

%filebase = 'rt_Rico12';%LST_6';
%filebase = 'rt_LST_6';

%linestys = 'b';
%begoff=0;
%endoff=0;
%dovels=1;
%myavgnum=1000;

%numdts=0;%10000;
skiplines=0;
dorestart=1;
np = 4;
j_mx = 6;
dim = 2;


      % ***STATS***
      %    1   - 8                :           t,eps,mynwlt_global,nwltper,nwltcomp,nwltpermx,nwltcompmx, timer_val(2), 
      %    9   - 15               :           scl_global(nden),scl_global(nvel(1)),scl_global(nprs),scl_global(nspc(1)),scl_global(nvon(1)),scl_global(nton),scl_global(nson(1)), 
      %    16  - 32               :           CFLreport,CFLnonl,CFLconv,CFLacou,CFLvisc,CFLthrm,CFLspec,CFLvort,CFLmods,CFLbffv,CFLbfft,CFLbffs,CFLdiff,diffdamp,MAreport,maxsos,dt, 
      %    33  - 39               :           layertop,layerbot,layerwidth,centxrhoval,centxrhoYval,centxYval,centxXval, 
      %    40  - 51               :           VolXtop,VolXbot,VolXmix,VolYtop,VolYbot,VolYmix,VolDtop,VolDbot,VolDmix,VolVtop,VolVbot,VolVmix, 
      %    52  - 73               :           Rebm,Rebd,Rebk,Resm,Resd,Resk,Recm,Recd,Reck,Revm,Revd,Revk,Rerm,Rerd,Rerk,Rehm,Rehd,Rehk,Relm,Reld,Relk,ptsdifftot
      %    74  - 118              :           maxvals(i),minvals(i),avevals(i)  [x 15]
      %    119 - 118+5*ptsdifftot :           ydifflay(i), zdifflay(i), difftop(i), diffbot(i), difflay(i)   [x ptsdifftot]

      % ***RESLOG***
      %  1          - 4                 :              t,  dt,  j_lev,  nwlt,  
      %  5          - 4+dim+1           :              nxyz(1),  nxyz(2),  eps,  
      %  6+dim      - 5+dim+j_mx        :              nwlt(j=1),  nwlt(j=2),  nwlt(j=3),  nwlt(j=4),  nwlt(j=5),  nwlt(j=6),  
      %  6+dim+j_mx - 5+dim+j_mx+12*np  :              NWLT,  GHO,  SEND,  RECV,  TIMER(1),  TIMER(2),  TIMER(3),  TIMER(4),  TIMER(5),  TIMER(6),  TIMER(7),  TIMER(8)   [x np]    


curstr=strcat('plots/Long2d/',filebase);

if dim==2
[mytime, mysvars] = readstatorlog(filebase,[33,34,123,126,127,128,136,137,138, 40:51, 36:39],numdts,dorestart,np,j_mx,dim,skiplines);
%121,132 : 33,34

figure
for i=1:4
subplot(2,2,i)
plot(mytime,mysvars(10+(i-1)*3,:),mytime,mysvars(11+(i-1)*3,:))%,mytime,mysvars(12+(i-1)*3,:))
end
savestat(strcat(curstr,'.vols'))

figure
plot(mytime,mysvars(22,:),mytime,mysvars(23,:),mytime,mysvars(24,:),mytime,mysvars(25,:))
savestat(strcat(curstr,'.cent'))

figure
plot(mytime,mysvars(4,:)-mysvars(7,:),mytime,-(mysvars(5,:)-mysvars(8,:)),mytime,mysvars(6,:)-mysvars(9,:))
savestat(strcat(curstr,'.diff'))
%saveas(gcf,['plots/Rico/',filebase,'.diff.fig'])

%mysvars(1,:) = smooth(mysvars(1,:));
%mysvars(2,:) = smooth(mysvars(2,:));

[veltime1, vel1, avgvar1] = calcvel(mytime,mysvars(1,:),1e-2);
%[veltime2, vel2, avgvar2] = calcvel(mytime,mysvars(3,:)/2,10e-2);
[veltime3, vel3, avgvar3] = calcvel(mytime,-mysvars(2,:),1e-2);

%vel1 = smooth(vel1);
%vel3 = smooth(vel3);

[lveltime1, lvel1, lavgvar1] = calcvel(mytime,log(mysvars(1,:)),1e-2);
%[veltime2, vel2, avgvar2] = calcvel(mytime,mysvars(3,:)/2,10e-2);
[lveltime3, lvel3, lavgvar3] = calcvel(mytime,log(-mysvars(2,:)),1e-2);

figure
subplot(2,1,1)
%plot(mytime, mysvars(1,:),mytime,-mysvars(2,:),mytime,mysvars(3,:)/2,mytime,mysvars(1,:)-mysvars(3,:)/2,veltime1,avgvar1,veltime2,avgvar2)
plot(mytime, mysvars(1,:),mytime,-mysvars(2,:))
%plot(mytime, mysvars(1,:),mytime,-mysvars(2,:),veltime1,avgvar1,veltime3,avgvar3)
%figure
subplot(2,1,2)
%plot(veltime1,vel1,veltime2,vel2,veltime1,vel1-vel2)
plot(veltime1,vel1,veltime3,vel3)
savestat(strcat(curstr,'.hvbs'))
%saveas(gcf,['plots/Rico/',filebase,'.hvbs.fig'])
outstuff=zeros(length(veltime1),5);
outstuff(:,1)=veltime1;
outstuff(:,2)=avgvar1;
outstuff(:,3)=vel1;
outstuff(:,4)=avgvar3;
outstuff(:,5)=vel3;

figure
subplot(2,1,1)
%plot(mytime, mysvars(1,:),mytime,-mysvars(2,:),mytime,mysvars(3,:)/2,mytime,mysvars(1,:)-mysvars(3,:)/2,veltime1,avgvar1,veltime2,avgvar2)
plot(lveltime1,lavgvar1,lveltime3,lavgvar3)
%figure
subplot(2,1,2)
%plot(veltime1,vel1,veltime2,vel2,veltime1,vel1-vel2)
plot(lveltime1,lvel1,lveltime3,lvel3)
savestat(strcat(curstr,'.hvbslog'))
%saveas(gcf,['plots/Rico/',filebase,'.hvbs.fig'])

figure
plot(veltime1,(vel1./avgvar1) - sqrt(At),veltime3,(vel3./avgvar3) - sqrt(At*(1+At)))
%plot(veltime1,(vel1./avgvar1) - sqrt(At),veltime3,(vel3./avgvar3) - sqrt(At*exp(At^2)))
%plot(veltime1,vel3-vel1,veltime3,avgvar3-avgvar1)
hold on
plot(veltime1,veltime1*0,'k',veltime3,veltime3*0,'k')
hold off
set(gca,'ylim',[-0.2 0.2])

figure
plot(avgvar1,vel1,avgvar3,vel3)

else
%[mytime, mysvars] = readstatorlog(filebase,[33,34,123,151,152,153,166,167,168,176,177,178,191,192,193],numdts,dorestart,np,j_mx,dim,skiplines);
[mytime, mysvars] = readstatorlog(filebase,[33,34,123,146,147,148,156,157,158,186,187,188,196,197,198, 40:51, 36:39],numdts,dorestart,np,j_mx,dim,skiplines);



figure
for i=1:4
subplot(2,2,i)
plot(mytime,mysvars(16+(i-1)*3,:),mytime,mysvars(17+(i-1)*3,:))%,mytime,mysvars(12+(i-1)*3,:))
end
savestat(strcat(curstr,'.vols'))

figure
plot(mytime,mysvars(28,:),mytime,mysvars(29,:),mytime,mysvars(30,:),mytime,mysvars(31,:))
savestat(strcat(curstr,'.cent'))

figure
dtop=max(max(max(max(max(abs(mysvars(4,:)-mysvars(7,:)),abs(mysvars(4,:)-mysvars(10,:))),abs(mysvars(4,:)-mysvars(13,:))),abs(mysvars(7,:)-mysvars(10,:))),abs(mysvars(7,:)-mysvars(13,:))),abs(mysvars(10,:)-mysvars(13,:)));
dbot=max(max(max(max(max(abs(mysvars(5,:)-mysvars(8,:)),abs(mysvars(5,:)-mysvars(11,:))),abs(mysvars(5,:)-mysvars(14,:))),abs(mysvars(8,:)-mysvars(11,:))),abs(mysvars(8,:)-mysvars(14,:))),abs(mysvars(11,:)-mysvars(14,:)));
dwid=max(max(max(max(max(abs(mysvars(6,:)-mysvars(9,:)),abs(mysvars(6,:)-mysvars(12,:))),abs(mysvars(6,:)-mysvars(15,:))),abs(mysvars(9,:)-mysvars(12,:))),abs(mysvars(9,:)-mysvars(15,:))),abs(mysvars(12,:)-mysvars(15,:)));
plot(mytime,dtop,mytime,dbot,mytime,dwid)
figure
plot(mytime,mysvars(4,:),mytime,mysvars(7,:),mytime,mysvars(10,:),mytime,mysvars(13,:))
%mysvars(4,end)
%mysvars(7,end)
%mysvars(10,end)
%mysvars(13,end)
%plot(mytime,mysvars(5,:),mytime,mysvars(8,:),mytime,mysvars(11,:),mytime,mysvars(14,:))
%mysvars(5,end)
%mysvars(8,end)
%mysvars(11,end)
%mysvars(14,end)
%plot(mytime,mysvars(6,:),mytime,mysvars(9,:),mytime,mysvars(12,:),mytime,mysvars(15,:))
%mysvars(6,end)
%mysvars(9,end)
%mysvars(12,end)
%mysvars(15,end)

[veltime1, vel1, avgvar1] = calcvel(mytime,mysvars(1,:),2e-2);
%[veltime2, vel2, avgvar2] = calcvel(mytime,mysvars(3,:)/2,10e-2);
[veltime3, vel3, avgvar3] = calcvel(mytime,-mysvars(2,:),2e-2);
savestat(strcat(curstr,'.diff'))
%saveas(gcf,['plots/Rico/',filebase,'.diff.fig'])

figure
subplot(2,1,1)
%plot(mytime, mysvars(1,:),mytime,-mysvars(2,:),mytime,mysvars(3,:)/2,mytime,mysvars(1,:)-mysvars(3,:)/2,veltime1,avgvar1,veltime2,avgvar2)
plot(mytime, mysvars(1,:),mytime,-mysvars(2,:),veltime1,avgvar1,veltime3,avgvar3)
%figure
subplot(2,1,2)
%plot(veltime1,vel1,veltime2,vel2,veltime1,vel1-vel2)
plot(veltime1,vel1,veltime3,vel3)
savestat(strcat(curstr,'.hvbs'))
%saveas(gcf,['plots/Rico/',filebase,'.hvbs.fig'])
outstuff=zeros(length(veltime1),5);
outstuff(:,1)=veltime1;
outstuff(:,2)=avgvar1;
outstuff(:,3)=vel1;
outstuff(:,4)=avgvar3;
outstuff(:,5)=vel3;
end
end

function savestat(curstr)
if 1==1
     set(gcf,'PaperPositionMode','auto')
     print ('-depsc2', [curstr, '.eps' ])
     saveas(gcf,[curstr,'.fig'])
end
end

function [mytime, mysvars] = readstatorlog(filebase,is,numdts,dorestart,np,j_mx,dim,skiplines)

if is(1)>0
filename = strcat('../stats/',filebase,'.stats.txt');
else
filename = strcat('../results/',filebase,'.p0_log');
end

fid = fopen(filename);

if numdts==0
chunksize = 1e6; % read chuncks of 1MB at a time
nLines = 0;
while ~feof(fid)
    ch = fread(fid, chunksize, '*uchar');
    if isempty(ch)
        break
    end
    display(['Checking number of lines, currently = ',num2str(nLines)])
    nLines = nLines + sum(ch == sprintf('\n'));
end

%nLines = 0;
%while (fgets(fid) ~= -1),
%   nLines = nLines+1;
%end
fclose(fid);
fid = fopen(filename);
display(['Done, Number of lines =',num2str(nLines)])
if is(1)>0
   numdts=nLines-5;
else
   numdts=nLines-15;
end
end

diffpts=-10;

if is(1)>0
    while diffpts<0
        C0 = textscan(fid,'%n',73,'HeaderLines',1);
        mydat=cell2mat(C0(:));
        if length(mydat(:))==73
            diffpts = mydat(73);
            datnum = 73+45+5*diffpts;
            textscan(fid,'%[^\n]',1,'bufsize',10000);
        else
            display('Finding diffpts... Not here...')
            textscan(fid,'%[^\n]',1);
            numdts=numdts-1;
        end
    end
else
    datnum = 5+dim+j_mx+12*np;
    textscan(fid,'%n',datnum,'HeaderLines',12);
end

mytime=zeros(1,numdts);
myvars=zeros(length(is),numdts);

for i=1:numdts/(skiplines+1)
    C0 = textscan(fid,'%n',datnum,'HeaderLines',skiplines);
    mydat=cell2mat(C0(:));
    if length(mydat(:))==datnum
        mytime(i) = mydat(1);
        for j=1:length(is)
            myvars(j,i) = mydat(abs(is(j)));
        end
        if mod(i,1000)==0; display(['At iter=',num2str(i), ' out of ', num2str(numdts/(skiplines+1))]); end
    else
        display(['Incomplete stats at iter=',num2str(i)])
        textscan(fid,'%[^\n]',1);
        mytime(i) = -10;
    end
end
fclose(fid);

mymask=(mytime>=0);
mytime=mytime(mymask);
mysvars= zeros(length(is),length(mytime));
for j=1:length(is)
   mysvars(j,:) = myvars(j,mymask);
end
myvars = mysvars;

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

mytime = mytime(mymask);
mysvars= zeros(length(is),length(mytime));
for j=1:length(is)
   mysvars(j,:) = myvars(j,mymask);
end
end

function [veltime, vel, avgvar] = calcvel(time1,var,deltgoal,avgnum)
mint = min(time1);
maxt = max(time1);
trange = maxt-mint;
numt = ceil(trange/deltgoal);
delt = trange/(numt);

veltime = (mint+delt/2):delt:(maxt-delt/2);
avgvar = zeros(size(veltime));
numvar = zeros(size(veltime));
talvar = zeros(size(veltime));
for i=1:length(var)
   curind = min(max(floor((time1(i)-mint)/delt),0),numt-1)+1;
   if i==1 
      curdelt = time1(i+1) - time1(i);
   elseif i==length(var)
      curdelt = time1(i) - time1(i-1);
   else
      curdelt = (time1(i+1) - time1(i-1))/2;
   end 
   talvar(curind) = talvar(curind) + 1;
   numvar(curind) = numvar(curind) + curdelt;
   avgvar(curind) = avgvar(curind) + var(i)*curdelt;
end
%plot(talvar)
checkmask = (numvar>0);
veltime = veltime(checkmask);
avgvar = avgvar(checkmask)./numvar(checkmask);
vel=avgvar;
vel(2:end-1) = ( (avgvar(3:end)-avgvar(2:end-1))./(veltime(3:end)-veltime(2:end-1)) + (avgvar(2:end-1)-avgvar(1:end-2))./(veltime(2:end-1)-veltime(1:end-2)) )/2;
vel(1) = (avgvar(2)-avgvar(1))/(veltime(2)-veltime(1));
vel(end) = (avgvar(end)-avgvar(end-1))/(veltime(end)-veltime(end-1));
end

