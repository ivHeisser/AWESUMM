
local_dir = pwd
aviFileName = strcat(local_dir,'/myavi.avi');
framesPerSec = 5;
aviobj = avifile(aviFileName,'fps',framesPerSec);

myend=20;  %MYSTUFF
h=figure('Visible','off');
x=-myend:myend;  %MYSTUFF

for i=1:myend
   filename=strcat(strcat('myfile',num2str(i)),'.tif');
   plot(x,(1-2*(i-1)/(myend-1))*x);  %MYSTUFF
   axis([-myend myend -myend myend])  %MYSTUFF
   
  % imwrite(h,strcat('myfile',num2str(i)),'tif');
   saveas(h,filename);
   img=imread(filename);
   rbgim=uint8(cat(3,img(:,:,1),img(:,:,2),img(:,:,3)));
%   g(i)=im2frame(rbgim);
%   if i==1
%      g(2:myend)=g(1); 
%   end
   f=im2frame(rbgim);
   aviobj = addframe(aviobj,f);
   delete(filename)
end

%scrsz = get(0,'ScreenSize');
%figure('Position',[1 scrsz(4)  scrsz(3) scrsz(4)-100])
%movie(g,1,1)

aviobj = close(aviobj);


%Now type the folowing to compress avi for most windows, uses mencoder
%
%
%  opt="vbitrate=2160000:mbd=2:keyint=132:vqblur=1.0:cmp=2:subcmp=2:dia=2:mv0:last_pred=3"
%  mencoder -ovc lavc -lavcopts vcodec=msmpeg4v2:vpass=1:$opt -nosound -o /dev/null myavi.avi
%  mencoder -ovc lavc -lavcopts vcodec=msmpeg4v2:vpass=2:$opt -nosound -o mycompavi.avi myavi.avi
%  rm -f divx2pass.log
%  
%
%To see full movie:            mplayer myavi.avi
%To see compressed movie:      mplayer mycompavi.avi
