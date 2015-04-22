#!/usr/bin/bash

# Identify input file name
template_file="Taylor_Green_vortex.inp"
REYNOLDS=(1 2 4 8 15 25 50)

# ERIC: loops over parameters
for i in ${REYNOLDS[@]}; do
     # initialize output file name 
     file="Taylor_Green_Re"
     file="$file$( printf '%d' $i )"
     file="$file.inp"

     # ERIC: check that input and output are not the same

     # Check if file currently exists
     #if [ ! -f "$file" ] ; then
     if [ -f "$file" ] ; then  # overwrite with a new file
         rm -f "$file"
     fi
     touch "$file"

     # Read control file and write new file line by line, substituting parameters where required 
     while read -r line
     do

        # read in next file line
        line_in="$line"
        line_out="$line"  # initialize default output as input

        #ERIC: compare the entry to see if it needs to be modified
        if [[ $line == "file_gen ="* ]]; then  # String to search
            line_out="file_gen = 'Taylor_Green_Re$( printf '%d' $i ).'  " # Replace line: add extra space at end of line for newline resolution
        fi

        if [[ $line == "results_dir ="* ]]; then  # String to search
            line_out="results_dir = '/lustre/work1/erbr9570/Taylor_Green_Re$( printf '%d' $i )/'  " # Replace line: add extra space at end of line for newline resolution
        fi

        if [[ $line == "Re = 200"* ]]; then  # String to search
            line_out="Re = $( printf '%d' $i ) " # Replace line: add extra space at end of line for newline resolution
        fi


        # Append to the end of file 
        echo "${line_out%?}" >> "$file"  # Strip final character to avoid line ending conflict
     done < "$template_file"
done # Reynolds numbers
exit $?


