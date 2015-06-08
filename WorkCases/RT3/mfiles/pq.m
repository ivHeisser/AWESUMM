for p = 2:100
    for q=1:p-1
        if (p^2-q^2)/(p^2+q^2)<0.12
            display([num2str(p),' ',num2str(q), ' ',num2str((p^2-q^2)/(p^2+q^2),10)])
        end
    end
end
