#!/bin/sh
# Compare results of a test run for two databases
# arguments: 1$base_name, 2$db1, 3$db2, 4$ending_res, 5$do_I_C_marker(0,1), 6$L1_comparator_treshold, $7DO_RESTART_CASE

base_name=$1
db1_name=$2
db2_name=$3
if [ $# -ne 7 ]; then exit 1; fi

#Use high resolution exact solution errors
file_ending_run=".err.exact.soln_HighPrec"
file_ending_restart="_restart.err.exact.soln_HighPrec"
file_ending_restart_from_IC="_IC_as_restart.err.exact.soln_HighPrec"
#result file to compare
ending_res=$4
L1_comparator_treshold=$6

function print_status() {
    if [ $1 -eq 0 ]; then
	echo -ne "  [OK]     \t"
    elif [ $1 -eq 2 ]; then
	echo -ne "  [WARNING]\t"
    else
	echo -ne "  [FAILED] \t"
    fi
    echo -e "$2"
}

#  Put header for this comparison
echo -e "\n******************************************************" >> TEST.REPORT
echo "Test case  $base_name Compare: $db1_name $db2_name" >> TEST.REPORT

# compare full run
\sh ../util/compare_exact_solns.sh \
   results/${base_name}_${db1_name}${file_ending_run} \
   results/${base_name}_${db2_name}${file_ending_run} \
   "Compare full run: ${db1_name}${file_ending_run}, ${db2_name}${file_ending_run}" \
   0 >> TEST.REPORT
print_status $? "(DB: ${db1_name}, ${db2_name}) (exact solution) compare full runs"


if [ "$7" = "yes" ]; then
# compare restart
\sh ../util/compare_exact_solns.sh \
   results/${base_name}_${db1_name}${file_ending_restart} \
   results/${base_name}_${db2_name}${file_ending_restart} \
   "Compare restart: ${db1_name}${file_ending_restart}, ${db2_name}${file_ending_restart}" \
   0 >> TEST.REPORT
print_status $? "(DB: ${db1_name}, ${db2_name}) (exact solution) compare restart"
fi


if [ $5 -eq "1" ]; then
# compare restart from IC file in restart format
\sh ../util/compare_exact_solns.sh \
   results/${base_name}_${db1_name}${file_ending_restart_from_IC} \
   results/${base_name}_${db2_name}${file_ending_restart_from_IC} \
   "Compare restart from IC file in restart format: ${db1_name}${file_ending_restart_from_IC}, ${db2_name}${file_ending_restart_from_IC}" \
   0 >> TEST.REPORT
print_status $? "(DB: ${db1_name}, ${db2_name}) (exact solution) compare restart from IC file in restart format"
fi


# compare *.res files (full runs)
echo -e "\t#compare *.res files" >> TEST.REPORT
\sh ../util/compare_exact_solns.sh \
    results/c${base_name}_${db1_name}${ending_res} \
    results/c${base_name}_${db2_name}${ending_res} \
    "(*.res files) results/${base_name}_${db1_name}${ending_res}, results/${base_name}_${db2_name}${ending_res}" 0 >> TEST.REPORT
ps=$?
print_status $ps "(DB: ${db1_name}, ${db2_name}) (*.res file) compare full runs, diff"
if [ $ps -ne 0 ]; then
    # start the comparator (compare grid, verbouse level 0, treshold, all variables)
    echo -e "# result file comparator started\n# please examine the log files TEST_LOGS/compare_solns.*.log" >> TEST.REPORT
    ../util/compare_solns \
    results/c${base_name}_${db1_name}${ending_res} \
    results/c${base_name}_${db2_name}${ending_res} \
    TEST_LOGS/tmp_compare_solns_out -g -t $L1_comparator_treshold \
    >> TEST_LOGS/compare_solns.all.log 2>>TEST_LOGS/compare_solns.all.log
    \sh ../util/analyze_compare_solns_output.sh $? TEST_LOGS/tmp_compare_solns_out
    ps=$?
    \cat TEST_LOGS/tmp_compare_solns_out >> TEST_LOGS/compare_solns.out.log 2>>TEST_LOGS/compare_solns.all.log
    \rm -f TEST_LOGS/tmp_compare_solns_out
fi
print_status $ps "(DB: ${db1_name}, ${db2_name}) (*.res file) compare full runs, result comparator util/compare_solns"

exit 0
