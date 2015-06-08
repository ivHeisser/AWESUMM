function showallmany
%global count
%count=0;
list_names={'enstterms','veldecomp','baroterms','velstuff','veldecompcheck'};

maxj=4;

for iii=3:5
    
    if iii==3 || iii==4
        for jjj=1:maxj
            
            for i=(jjj-1:maxj:25)*60
                if i<=1100
                    ybot=-1;
                    ytop=1;
                elseif i<=1400
                    ybot=-1.5;
                    ytop=1.5;
                else
                    ybot=-2;
                    ytop=1.5;
                end
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM11',i, ybot, ytop, 0.10, 0.1)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM21',i, ybot, ytop, 0.30, 0.1)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM31',i, ybot, ytop, 0.50, 0.1)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM41',i, ybot, ytop, 0.75, 0.1)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM51',i, ybot, ytop, 1.00, 0.1)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM61',i, ybot, ytop, 1.50, 0.1)
            end
            
            for i=(jjj-1:maxj:25)*40
                if i<=600
                    ybot=-1;
                    ytop=1;
                elseif i<=700
                    ybot=-1.5;
                    ytop=1;
                elseif i<=800
                    ybot=-2;
                    ytop=1.5;
                elseif i<=900
                    ybot=-2.5;
                    ytop=1.5;
                else
                    ybot=-3;
                    ytop=2;
                end
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM12',i,ybot,ytop, 0.10, 0.3)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM22',i,ybot,ytop, 0.30, 0.3)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM32',i,ybot,ytop, 0.50, 0.3)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM42',i,ybot,ytop, 0.75, 0.3)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM52',i,ybot,ytop, 1.00, 0.3)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM62',i,ybot,ytop, 1.50, 0.3)
            end
            
            for i=(jjj-1:maxj:25)*32
                if i<=400
                    ybot=-1;
                    ytop=1;
                elseif i<=500
                    ybot=-1.5;
                    ytop=1;
                elseif i<=600
                    ybot=-2;
                    ytop=1.5;
                elseif i<=700
                    ybot=-3;
                    ytop=2;
                else
                    ybot=-3.5;
                    ytop=2.5;
                end
                if i<=704
                    showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM13',i,ybot,ytop, 0.10, 0.5)
                    showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM23',i,ybot,ytop, 0.30, 0.5)
                end
                if i<=768
                    showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM33',i,ybot,ytop, 0.50, 0.5)
                end
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM43',i,ybot,ytop, 0.75, 0.5)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM53',i,ybot,ytop, 1.00, 0.5)
                if i<=640
                    showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM63',i,ybot,ytop, 1.50, 0.5)
                end
            end
            
            for i=(jjj-1:maxj:25)*24
                if i<=300
                    ybot=-1;
                    ytop=1;
                elseif i<=400
                    ybot=-1.5;
                    ytop=1.5;
                elseif i<=500
                    ybot=-2.5;
                    ytop=2;
                else
                    ybot=-3.5;
                    ytop=2.5;
                end
                if i<=552
                    showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM14',i,ybot,ytop, 0.10, 0.7)
                    showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM24',i,ybot,ytop, 0.30, 0.7)
                    showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM34',i,ybot,ytop, 0.50, 0.7)
                end
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM44',i,ybot,ytop, 0.75, 0.7)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM54',i,ybot,ytop, 1.00, 0.7)
                if i<=480
                    showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM64',i,ybot,ytop, 1.50, 0.7)
                end
            end            
           
            for i=(jjj-1:maxj:25)*16
                if i<=200
                    ybot=-1;
                    ytop=1;
                elseif i<=300
                    ybot=-2;
                    ytop=1.5;
                else
                    ybot=-3;
                    ytop=2;
                end
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM15',i,ybot,ytop, 0.10, 0.9)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM25',i,ybot,ytop, 0.30, 0.9)
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM35',i,ybot,ytop, 0.50, 0.9)
                if i<=384
                    showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM45',i,ybot,ytop, 0.75, 0.9)
                end
                showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM55',i,ybot,ytop, 1.00, 0.9)
                if i<=368
                    showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM65',i,ybot,ytop, 1.50, 0.9)
                end
            end
        end
        
    elseif 1==1
        
        
        
        for i=(0:12)*60
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM11',i,-1 , 1, 0.10, 0.1)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM21',i,-1 , 1, 0.30, 0.1)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM31',i,-1 , 1, 0.50, 0.1)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM41',i,-1 , 1, 0.75, 0.1)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM51',i,-1 , 1, 1.00, 0.1)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM61',i,-1 , 1, 1.50, 0.1)
        end
        
        for i=(0:12)*40
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM12',i,-1 , 1, 0.10, 0.3)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM22',i,-1 , 1, 0.30, 0.3)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM32',i,-1 , 1, 0.50, 0.3)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM42',i,-1 , 1, 0.75, 0.3)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM52',i,-1 , 1, 1.00, 0.3)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM62',i,-1 , 1, 1.50, 0.3)
        end
        
        for i=(0:12)*32
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM13',i,-1 , 1, 0.10, 0.5)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM23',i,-1 , 1, 0.30, 0.5)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM33',i,-1 , 1, 0.50, 0.5)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM43',i,-1 , 1, 0.75, 0.5)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM53',i,-1 , 1, 1.00, 0.5)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM63',i,-1 , 1, 1.50, 0.5)
        end
        
        for i=(0:12)*24
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM14',i,-1 , 1, 0.10, 0.7)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM24',i,-1 , 1, 0.30, 0.7)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM34',i,-1 , 1, 0.50, 0.7)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM44',i,-1 , 1, 0.75, 0.7)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM54',i,-1 , 1, 1.00, 0.7)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM64',i,-1 , 1, 1.50, 0.7)
        end
        
        
        for i=(0:12)*16
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM15',i,-1 , 1, 0.10, 0.9)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM25',i,-1 , 1, 0.30, 0.9)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM35',i,-1 , 1, 0.50, 0.9)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM45',i,-1 , 1, 0.75, 0.9)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM55',i,-1 , 1, 1.00, 0.9)
            showall(1,'p',0,char(list_names(iii)),'rt_Long2dRepsM65',i,-1 , 1, 1.50, 0.9)
        end
        
        
        
    end
    
end


end
