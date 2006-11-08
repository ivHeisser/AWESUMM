#
# Run test case:
# array of vortices in the x-y plane
#

TEST_CASE_DIR  = TestCases/SmallVortexArrayTest1/
TEST_CASE_NAME = case_small_vortex_array

#
# set executable name based on DB and CASE
#
ifeq ($(DEBUG),YES)
  DEBUG_STR = _debug
else
  DEBUG_STR = 
endif
EXEC = ${TEST_CASE_DIR}/wlt_3d_${DB}_${TEST_CASE_NAME}$(DEBUG_STR).out
TEST_INP = ./${TEST_CASE_NAME}_${DB}.inp
TEST_OUT = results/${TEST_CASE_NAME}_${DB}.RUNTEST.output
RESTART_TEST_INP = ./${TEST_CASE_NAME}_${DB}_restart.inp
RESTART_TEST_OUT = results/${TEST_CASE_NAME}_${DB}_restart.RUNTEST.output
IC_AS_RESTART_TEST_INP = ./${TEST_CASE_NAME}_${DB}_IC_as_restart.inp
IC_AS_RESTART_TEST_OUT = results/${TEST_CASE_NAME}_${DB}_IC_as_restart.RUNTEST.output


TEST.REPORT:  clean_results ${TEST_OUT} ${RESTART_TEST_OUT} ${IC_AS_RESTART_TEST_OUT}
	echo "Comparing results"  ${TEST_CASE_NAME}  ${DB} ${DB2} ${DB3}
	./compare_results  ${TEST_CASE_NAME}  ${DB}
ifdef DB2
	./compare_dbs ${TEST_CASE_NAME}  ${DB} ${DB2}
endif
ifdef DB3
	./compare_dbs ${TEST_CASE_NAME}  ${DB} ${DB3}
endif

${TEST_OUT}: $(EXEC)
	./$(notdir ${EXEC}) ${TEST_INP} >  ${TEST_OUT}

 ${RESTART_TEST_OUT}:  ${TEST_OUT}
	echo "Running restart test"
	 ./$(notdir ${EXEC}) ${RESTART_TEST_INP} >  ${RESTART_TEST_OUT}

${IC_AS_RESTART_TEST_OUT}: ${TEST_OUT}
	echo "Running IC as restart test"
	./$(notdir ${EXEC}) ${IC_AS_RESTART_TEST_INP} > \
	    ${IC_AS_RESTART_TEST_OUT}

clean_results:
	rm -f results/*${TEST_CASE_NAME}_${DB}*.res \
	results/*${TEST_CASE_NAME}_${DB}*.exact.soln \
	results/*${TEST_CASE_NAME}_${DB}*.exact.soln_HighPrec \
	results/*${TEST_CASE_NAME}_${DB}*._log 

clean:
	(cd ../..; gmake DB=$(DB) CASE=${TEST_CASE_DIR}/$(TEST_CASE_NAME) clean )

$(EXEC):
	(cd ../..; \
	gmake DB=$(DB) CASE=${TEST_CASE_DIR}/$(TEST_CASE_NAME) wlt_3d )
