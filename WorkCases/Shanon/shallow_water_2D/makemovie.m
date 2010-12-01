function makemovie

set(gca, 'nextplot', 'replacechildren')
scrsz=get(0, 'ScreenSize')
set(0, 'ShowHiddenHandles', 'on')
xshift=400;
yshift=scrsz(4)/scrsz(3)*xshift;
newpos=[scrsz(1)+xshift/2,scrsz(2)+yshift/2,scrsz(3)-xshift,scrsz(4)-yshift]

n=[1:1:200];
n=[n, 220:20:4340]
switchnum=length(n);
n2=[0:50:1550]
n = [n];
for i=1:length(n)
 %   showme3D_Shanon('sw_basic.', 0, 10, 'k',1, 1, 'eta', 0,  'Ux', 0, 'Uy', 0, 'Mask', 0, 0, 0, 0, 0, n(i))
%     if i<=switchnum
         showme_vecplot('sw_basic_wrotation.', n(i), 0)
%         %showme_streamlines('sw_sq_sg_Re_0_5_sb.', n(i), 0)
%     else
%         showme_vecplot('sw_sq_sg_Re_0_5_p2.', n(i), 0)
%     end
    %showme_streamlines('sw_sq_sg_Re_0_5.', n(i), 0)
    %BP_error(n(i))    
    set(gcf, 'Color', [1 1 1])
    set(gcf,'Position',newpos)
    G(i)=getframe(gcf);
    close all
    close all hidden
end

movie2avi(G, 'swbasic_wrotation2.avi')

close all
