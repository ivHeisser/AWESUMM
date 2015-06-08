function getallstats
if 1==0
    [data14] = showme_statread_new('rt_Long2dRepsM14');
    [data14] = showme_statread_new('rt_Long2dRepsM24');
    [data14] = showme_statread_new('rt_Long2dRepsM34');
    [data14] = showme_statread_new('rt_Long2dRepsM44');
    [data14] = showme_statread_new('rt_Long2dRepsM54');
    [data14] = showme_statread_new('rt_Long2dRepsM64');
elseif 2==0
    [data14] = showme_statread_new('rt_Long2Dlo14');
    [data14] = showme_statread_new('rt_Long2Dlo24');
    [data14] = showme_statread_new('rt_Long2Dlo34');
    [data14] = showme_statread_new('rt_Long2Dlo44');
    [data14] = showme_statread_new('rt_Long2Dlo54');
    [data14] = showme_statread_new('rt_Long2Dlo64');
    
    [data14] = showme_statread_new('rt_Long2Dhi14');
    [data14] = showme_statread_new('rt_Long2Dhi24');
    [data14] = showme_statread_new('rt_Long2Dhi34');
    [data14] = showme_statread_new('rt_Long2Dhi44');
    [data14] = showme_statread_new('rt_Long2Dhi54');
    [data14] = showme_statread_new('rt_Long2Dhi64');
else
    [data14] = showme_statread_new('rt_LongRe10k11',0.1,0);
    [data14] = showme_statread_new('rt_LongRe10k21',0.1,0);
    [data14] = showme_statread_new('rt_LongRe10k31',0.1,0);
    [data14] = showme_statread_new('rt_LongRe10k41',0.1,0);
    [data14] = showme_statread_new('rt_LongRe10k51',0.1,0);
    [data14] = showme_statread_new('rt_LongRe10k61',0.1,0);
    
    [data14] = showme_statread_new('rt_LongRe10k12',0.3,0);
    [data14] = showme_statread_new('rt_LongRe10k22',0.3,0);
    [data14] = showme_statread_new('rt_LongRe10k32',0.3,0);
    [data14] = showme_statread_new('rt_LongRe10k42',0.3,0);
    [data14] = showme_statread_new('rt_LongRe10k52',0.3,0);
    [data14] = showme_statread_new('rt_LongRe10k62',0.3,0);
    
    [data14] = showme_statread_new('rt_LongRe10k13',0.5,0);
    [data14] = showme_statread_new('rt_LongRe10k23',0.5,0);
    [data14] = showme_statread_new('rt_LongRe10k33',0.5,0);
    [data14] = showme_statread_new('rt_LongRe10k43',0.5,0);
    [data14] = showme_statread_new('rt_LongRe10k53',0.5,0);
    [data14] = showme_statread_new('rt_LongRe10k63',0.5,0);
    
    [data14] = showme_statread_new('rt_LongRe10k14',0.7,0);
    [data14] = showme_statread_new('rt_LongRe10k24',0.7,0);
    [data14] = showme_statread_new('rt_LongRe10k34',0.7,0);
    [data14] = showme_statread_new('rt_LongRe10k44',0.7,0);
    [data14] = showme_statread_new('rt_LongRe10k54',0.7,0);
    [data14] = showme_statread_new('rt_LongRe10k64',0.7,0);
    
    [data14] = showme_statread_new('rt_LongRe10k15',0.9,0);
    [data14] = showme_statread_new('rt_LongRe10k25',0.9,0);
    [data14] = showme_statread_new('rt_LongRe10k35',0.9,0);
    [data14] = showme_statread_new('rt_LongRe10k45',0.9,0);
    [data14] = showme_statread_new('rt_LongRe10k55',0.9,0);
    [data14] = showme_statread_new('rt_LongRe10k65',0.9,0);
    
end
end
