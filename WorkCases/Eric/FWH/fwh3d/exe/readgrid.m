function readgrid(fname)
%READGRID Summary of this function goes here
%   Detailed explanation goes here

fid=fopen(fname);
%Read index counts
%ixyzlimits=ones(3);
ixyzlimits=fscanf(fid,'%i',3)

x=zeros(ixyzlimits(1),ixyzlimits(2),ixyzlimits(3));
y=zeros(ixyzlimits(1),ixyzlimits(2),ixyzlimits(3));
z=zeros(ixyzlimits(1),ixyzlimits(2),ixyzlimits(3));
%read x values
for i=1:ixyzlimits(1)
    for j=1:ixyzlimits(2)
        for k=1:ixyzlimits(3)
            x(i,j,k)=fscanf(fid,'%f',1);
        end
    end
end

%read y values
for i=1:ixyzlimits(1)
    for j=1:ixyzlimits(2)
        for k=1:ixyzlimits(3)
            y(i,j,k)=fscanf(fid,'%f',1);
        end
    end
end

%read z values
for i=1:ixyzlimits(1)
    for j=1:ixyzlimits(2)
        for k=1:ixyzlimits(3)
            z(i,j,k)=fscanf(fid,'%f',1) ; 
        end
    end
end

fclose(fid)

%Plot
for i=1:ixyzlimits(1)
    for j=1:ixyzlimits(2)
        for k=1:ixyzlimits(3)
            hold on
            plot3(x(i,j,k),y(i,j,k),z(i,j,k),'m+')
            hold off
        end
    end
end

end

