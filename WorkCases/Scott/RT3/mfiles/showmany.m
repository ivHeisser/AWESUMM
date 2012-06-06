function showmany
 

statnums=[0 317 447 712];% 1460];
numplots=length(statnums);
filename='APSlobo/rt_APScase0';
callmany(statnums,filename)

statnums=[0 317 447 712];%statnums=[0 0 730 850];%59 127 293];% 730 850];% 1200 1460];
numplots=length(statnums);
filename='APSlobo/rt_APScase1';
callmany(statnums,filename)

statnums=[0 317 447 712];%statnums=[0 0 730 850];%[0 59 140 293];% 730 850];% 1200 1460];
numplots=length(statnums);
filename='APSlobo/rt_APScase2';
callmany(statnums,filename)

statnums=[0 457 712 969];%[0 59 140 339];%730 850];% 1200 1460];
numplots=length(statnums);
filename='APSlobo/rt_APScase3';
callmany(statnums,filename)


statnums=[0 457 712 969];%statnums=[0 730 850 1200];%[0 59 140 339];%730 850];% 1200 1460];statnums=[0 730 850 1200];% 1460];
numplots=length(statnums);
filename='APSlobo/rt_APScase4';
callmany(statnums,filename)


statnums=[0 457 712 969];%statnums=[0 730 850 1200];%[0 127 293 339];%730 850];% 1200 1460];statnums=[0 730 850 1200];% 1460];
numplots=length(statnums);
filename='APSlobo/rt_APScase5';
callmany(statnums,filename)

statnums=[0 712 969 1259];%statnums=[0 59 730 850 1200 1460];
numplots=length(statnums);
filename='APSlobo/rt_APScase6';
callmany(statnums,filename)


statnums=[0 712 969 1259];%statnums=[0 850 1460 1741];%statnums=[0 730 850 1200 1460];
numplots=length(statnums);
filename='APSlobo/rt_APScase7';
callmany(statnums,filename)


statnums=[0 712 969 1259];%statnums=[0 850 1460 1820];%statnums=[0 730 850 1200 1460];
numplots=length(statnums);
filename='APSlobo/rt_APScase8';
callmany(statnums,filename)


statnums=[0 0 77 447]%; 850 1200 1460];
numplots=length(statnums);
filename='APSlobo/rt_APScase9';
callmany(statnums,filename)

end

    function callmany(statnums,filename)
        close all
        
        posfrac = [0.9 0.85];         %Percentage of screen size to set figure size... [horizontal vertical]... less than 1
        axesshift = [-0.05 0.0 0.02 0.0];  %relative shift applied to axes if centerting is needed... [left bottom width height]... normalized units, so width=1 uses the entire figure
        savestr = 'evol';
        
        scrsz = get(0,'ScreenSize');
        if length(axesshift)~=4
            axesshift=[0 0 0 0];
        end
        if length(posfrac)==2
            for ii=1:2
                posfrac(ii)=max(min(posfrac(ii),1),0);
            end
        else
            posfrac=[0.5 0.5];
        end
        figure('Position',[scrsz(3)*(1.0-posfrac(1))/2 scrsz(4)*(1.0-posfrac(2))/2  scrsz(3)*posfrac(1) scrsz(4)*posfrac(2)])
        
        numplots=length(statnums);
        
        for i=1:numplots
            subplot(1,numplots,i)
            showall(0,'p',0,'Y',filename,statnums(i));
        end
        
        set(gcf,'PaperPositionMode','auto')
        curstr=strcat('plots/',filename,'_',savestr,'.fig');
        saveas(gcf,curstr)
        curstr=[curstr, '.png' ];
        print('-dpng',curstr)
        
        close all
    end