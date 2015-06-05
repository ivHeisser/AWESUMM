dim = 4;
il_obs_level = 1;
prd =  [0 0 0 0 0];
Mxyz = [2 2 2 2 2];
ila_nobs = Mxyz((1:dim))*2^(il_obs_level-1) + 1 - prd(1:dim);
il_nobs  = uint32( prod( ila_nobs ) );
ila_prodinf = uint32( ones(1, dim) );
ila_coords  = uint32( zeros(dim, il_nobs) );
for ibi=2:dim
    ila_prodinf(ibi) = ila_prodinf(ibi-1)*ila_nobs(ibi-1);
end
ila_prodinf
for il_idx = 1:il_nobs
    il_val = il_idx-1 %work with 0 based indexes
    for ibi = dim:-1:2
        ila_coords(ibi, il_idx) = idivide( il_val, ila_prodinf(ibi) ) + 1; %add 1 to move to 1 base indexes
        il_val = mod( il_val, ila_prodinf(ibi) )
    end
    ila_coords(1, il_idx) = il_val+1; %add 1 to move to 1 base indexes
end
ila_coords'
