#!/bin/sh
#format m1qn3 output to plot files
#comments all descriptive lines of m1qn3, and insert a line for f0 and g0
#usage : m1qn3toplot.sh inFile outFile
#$1 file name of m1qn3 output
#$2 output filename
#$3 comment char (the comment char may varies depending on the plotting software: # for gnuplot, % for matlab, ...)
# assumption
# m1qn3 has 26 descriptive headlines and 9 descriptive tail lines
# f0 is on line 21 with the format x = {value of f0}
# g0 is on line 22 with the format x = {value of g0}
# f0 and g0 are processed and inserted as the first line of the data part of m1qn3 output
# the data part of m1qn3 output has 6 colums data : iter, simul, stepsize, f, |g|, |g|/|g0|
function print_usage(){
  echo "________________________________________________________________"
  echo "$1"
  echo 'm1qn3toplot.sh : format m1qn3 output to plot file by commenting all descriptive lines' >&2
  echo '                  and inserting a line for f0 and g0' >&2
  echo '-------------------'
  echo "usage : m1qn3toplot.sh inFile outFile" >&2
  echo '  - inFile m1qn3 output file' >&2
  echo '  - outFile cost function output file to be produced' >&2
  echo '  - comment_char character to put at the beginning of descriptive lines to comment them' >&2
  echo '     the comment char may varies depending on the plotting software: # for gnuplot, % for matlab, ... ' >&2
}

error_msg=
#check arguments
if [ $# -lt 3 ]
then
  error_msg="bad number of arguments, requires 3 arguments"
else
  inFile=$1
  outFile="$2"
  cChar="$3"
  shift 3
  suf=$@ #take all other arguments as files to copy
  if [ ! -f "$inFile" ]
  then
    error_msg="[$inFile] is not a regular file"
  fi
fi

if [ ! -z "${error_msg}" ]
then
  print_usage "${error_msg}"
  exit
fi
f0=`sed -n '21p' ${inFile} | sed 's/D/E/g' | sed 's/^.*=//'` # extracting f0
g0=`sed -n '22p' ${inFile} | sed 's/D/E/g' | sed 's/^.*=//'` # extracting g0
head -n 26 ${inFile} | sed "s/^/${cChar}/" > ${outFile} # processing headlines
echo "     0      1  0.00E+00 ${f0}   ${g0}  1.0000E+00" >> ${outFile} #inserting a line for f0 and g0
head -n -9 ${inFile} | sed '1,26d' | sed 's/D/E/g' >> ${outFile} #processing data lines
tail -n 9 ${inFile} | sed "s/^/${cChar}/" >> ${outFile} # processing tail lines

