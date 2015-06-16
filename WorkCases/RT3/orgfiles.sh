#!/bin/sh

filebase=$1   # 'results/rt_Rico11.'
iwrite=$2     # 960

d=1

while [ $d -eq 1 ]; do
   if [ `ls $filebase*res | wc -l` -eq 0 ]; then 
      d=0
   else
      ls $filebase*'res' | awk -F $filebase '{print $2}' | awk -F . '{print $1 > "allwrites.txt" }'
      curnum=$(head -1 allwrites.txt)
      rm 'allwrites.txt'
      if [ $curnum -lt $iwrite ]; then
         curdirname=$filebase""$curnum
         if [ ! -d "$curdirname" ]; then
            mkdir $curdirname
         fi
         mv $curdirname*'res' $curdirname
      else
         d=0
      fi
   fi
done

exit 0
