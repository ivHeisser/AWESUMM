#!/bin/sh
# Exact comparison of two solutions files

echo -e "\t________________\n\t$3"
echo -e "\tFILES:  $1\n\t        $2"

if [ $4 -eq 0 ]; then
  \cat $1 > tmp_1  2>tmp_1
  \cat $2 > tmp_2  2>tmp_2
else
  \tail -n $4 $1 > tmp_1  2>tmp_1
  \tail -n $4 $2 > tmp_2  2>tmp_2
fi

\diff tmp_1 tmp_2 > tmp_diff  2>tmp_diff

if [ -s tmp_diff ]; then
    echo -e "\tERROR, exact solution files do not match"
    echo -e "\t diff between files follows:"
    \cat tmp_diff
    \rm -rf tmp_1 tmp_2 tmp_diff
    exit 1
else
    echo -e "\tTEST PASSED, exact solution files match"
    \rm -rf tmp_1 tmp_2 tmp_diff
    exit 0
fi

