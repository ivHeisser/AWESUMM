function showall4all(ptype,filegen,xmin,xmax)

filebase=['../results/',filegen,'.'];

mycommand = [' ls ', filebase,'*res | awk -F ', filebase,' ''{print $2}'' | awk -F . ''{print $1 }'' '];

[stat,res] = system(mycommand);

myres=str2num(res);

numleft=100;
iter=1;
while length(myres)>0
   stnumlist(iter) = myres(1);
   myres=myres(myres~=stnumlist(iter));
   iter=iter+1;
end

for i=1:length(stnumlist)
   showall(1,'p',0,ptype,filegen,stnumlist(i),xmin, xmax)
end

end
