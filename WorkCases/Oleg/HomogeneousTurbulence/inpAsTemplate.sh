#!/usr/bin/bash

     # Identify input file name
     template_file="Taylor_Green_vortex.inp"
     
     # initialize output file name 
     file="test_out.txt"

     # ERIC: check that input and output are not the same

     # ERIC: check if file already exists and do something about it
     # check if file exists. this is not required as echo >> would 
     # would create it any way. but for this example I've added it for you
     # -f checks if a file exists. The ! operator negates the result
     #if [ ! -f "$file" ] ; then
     if [ -f "$file" ] ; then
         # if not create the file
         #touch "$file"
         rm -f "$file"
     fi
     touch "$file"

     # "open the file to edit" ... not required. echo will do
     
     # go in a while loop
     while read -r line
     do 
        # ask input from user. read will store the 
        # line buffered user input in the var $user_input
        # line buffered means that read returns if the user
        # presses return
        #read user_input

        # until user types  ":q" ... using the == operator
        #if [ "$user_input" == ":q" ] ; then
        #    return # return from function
        #fi

        # read in next file line
        line_in="$line"
        #line_out="$line"

        #ERIC: compare the entry to see if it needs to be modified
        if [[ $line_in = IC* ]];
        then
            line_out="KILLED"
        else
            line_out="$line"
        fi

        # write to the end of the file. if the file 
        # not already exists it will be created
        #echo "$line_out" 
        echo "$line_out" >> "$file"
     done < "$template_file"

exit $?
