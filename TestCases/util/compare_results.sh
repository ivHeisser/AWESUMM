#!/bin/sh
# Compare results of a test run.
# arguments: 1$base_name, 2$db, 3$db_good, 4$ending_res, 5$do_I_C_marker(0,1) 6$L1_comparator_threshold 7$DO_RESTART_CASE
base_name=$1
db_name=$2
if [ $# -ne 7 ]; then exit 1; fi

# Set file name ending for different runs to compare
file_ending_run=".err.exact.soln"
file_ending_restart="_restart.err.exact.soln"
file_ending_restart_from_IC="_IC_as_restart.err.exact.soln"
#saved exact solutions
db_good=$3
file_ending_run_good_solution=${db_good}${file_ending_run}
file_ending_restart_good_soln=${db_good}${file_ending_restart}
file_restart_IC_good_soln=${db_good}${file_ending_restart_from_IC}
#saved result file
ending_res=$4
L1_comparator_threshold=$6


function print_status() {
    if [ $1 -eq 0 ]; then
	echo -ne "  [OK]     \t"
    elif [ $1 -eq 2 ]; then
	echo -ne "  [WARNING]\t"
    elif [ $1 -eq 3 ]; then
	echo -ne "  [SKIPPED]\t"
    else
	echo -ne "  [FAILED] \t"
    fi
    echo -e "$2"
}

#  Put header for this comparison
echo -e "\n******************************************************" >> TEST.REPORT
echo "Test case  $base_name $db_name" >> TEST.REPORT


if [ -s results_good/${base_name}_${file_ending_run_good_solution} ]; then
# compare full run to saved good solution
\sh ../util/compare_exact_solns.sh \
    results/${base_name}_${db_name}${file_ending_run} \
    results_good/${base_name}_${file_ending_run_good_solution} \
    "Compare full run to saved good solution" 0  >> TEST.REPORT
    ps=$?
else
    ps=3
fi
print_status $ps "(exact solution) compare saved good solution to full run"


if [ $5 -eq "1" ]; then
# compare restart from IC file in restart format to saved good solution
\sh ../util/compare_exact_solns.sh \
    results/${base_name}_${db_name}${file_ending_restart_from_IC} \
    results_good/${base_name}_${file_restart_IC_good_soln} \
    "Compare restarted from IC file in restart format to saved good solution" 0  >> TEST.REPORT
print_status $? "(exact solution) compare saved good solution to restart from IC file in restart format"
fi


if [ "$7" = "yes" ]; then
# compare full run to restart
\sh ../util/compare_exact_solns.sh \
    results/${base_name}_${db_name}${file_ending_run} \
    results/${base_name}_${db_name}${file_ending_restart} \
    "Compare full run to restarted run"  4  >> TEST.REPORT
print_status $? "(exact solution) compare full run to restart"
fi

if [ -s results_good/c${base_name}_${db_good}${ending_res} ]; then
# compare *.res files to the saved good *.res
\sh ../util/compare_exact_solns.sh \
    results_good/c${base_name}_${db_good}${ending_res} \
    results/c${base_name}_${db_name}${ending_res} \
    "(*.res files) results_good/c${base_name}_${db_good}${ending_res}, results/c${base_name}_${db_name}${ending_res}" 0 >> TEST.REPORT
    ps=$?

    if [ $ps -ne 0 ]; then
	# start the comparator (compare grid, verbouse level 0, threshold, all variables)
	echo -e "# result file comparator started\n# please examine the log files TEST_LOGS/compare_solns.*.log" >> TEST.REPORT
	../util/compare_solns \
	results_good/c${base_name}_${db_good}${ending_res} \
	results/c${base_name}_${db_name}${ending_res} \
	TEST_LOGS/tmp_compare_solns_out -g -t $L1_comparator_threshold \
	>> TEST_LOGS/compare_solns.all.log 2>>TEST_LOGS/compare_solns.all.log
	\sh ../util/analyze_compare_solns_output.sh $? TEST_LOGS/tmp_compare_solns_out
	ps=$?
	\cat TEST_LOGS/tmp_compare_solns_out >> TEST_LOGS/compare_solns.out.log 2>>TEST_LOGS/compare_solns.all.log
	\rm -f TEST_LOGS/tmp_compare_solns_out
	print_status $ps "(*.res file) compare full run to saved good, result comparator util/compare_solns with L1 threshold $L1_comparator_threshold"
    else
	# files are identical
	print_status $ps "(*.res file) compare full run to saved good, diff"
    fi
else
    ps=3
    print_status $ps "(*.res file) compare full run to saved good"
fi


if [ "$7" = "yes" ]; then
# compare *.res files after restart and a full run
\sh ../util/compare_exact_solns.sh \
    results/c${base_name}_${db_name}_restart${ending_res} \
    results/c${base_name}_${db_name}${ending_res} \
    "(*.res files) results/c${base_name}_${db_name}_restart${ending_res}, results/c${base_name}_${db_name}${ending_res}" 0 >> TEST.REPORT
    ps=$?
    
    if [ $ps -ne 0 ]; then
	# start the comparator (compare grid, verbouse level 0, threshold, all variables)
	echo -e "# result file comparator started\n# please examine the log files TEST_LOGS/compare_solns.*.log" >> TEST.REPORT
	../util/compare_solns \
	results/c${base_name}_${db_name}_restart${ending_res} \
	results/c${base_name}_${db_name}${ending_res} \
	TEST_LOGS/tmp_compare_solns_out -g -t $L1_comparator_threshold \
	>> TEST_LOGS/compare_solns.all.log 2>>TEST_LOGS/compare_solns.all.log
	\sh ../util/analyze_compare_solns_output.sh $? TEST_LOGS/tmp_compare_solns_out
	ps=$?
	\cat TEST_LOGS/tmp_compare_solns_out >> TEST_LOGS/compare_solns.out.log 2>>TEST_LOGS/compare_solns.all.log
	\rm -f TEST_LOGS/tmp_compare_solns_out
	print_status $ps "(*.res file) compare full run to restart, result comparator util/compare_solns with L1 threshold $L1_comparator_threshold"
    else
	# files are identical
	print_status $ps "(*.res file) compare full run to restart, diff"
    fi
fi

exit 0
