#!/usr/bin/bash

# Identify input file name
template_file="Taylor_Green_vortex.inp"

# ERIC: loops over parameters
     
     # initialize output file name 
     file="test_out.txt"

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
        if [[ $line == IC* ]]; then  # String to search
            line_out=$'KILLED\n'     # Replace line output, newline character necessary
        fi

        # Append to the end of file 
        echo "${line_out%?}" >> "$file"  # Strip final character to avoid line ending conflict
     done < "$template_file"

exit $?
