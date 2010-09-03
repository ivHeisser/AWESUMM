#
# Run test case:
# elliptic problem with awcm-fas method
#
ifeq ($(MP),1)
MULTIPROC=1
WLT_COMPILE_HOSTNAME=mpi.eddy.mun.ca
EXECTYPE=parallel
else
MULTIPROC=0
WLT_COMPILE_HOSTNAME=eddy.math.mun.ca
EXECTYPE=$(DB)
endif

AWCM_HOME = /home/alamj/awcm/asrc/
TEST_CASE_DIR  = TestCases/stnse/
TEST_CASE_NAME = stnse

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
TEST_OUT = ./${TEST_CASE_NAME}_${DB}.RUNTEST.output
RESTART_TEST_INP = ./${TEST_CASE_NAME}_${DB}_restart.inp
RESTART_TEST_OUT = ./${TEST_CASE_NAME}_${DB}_restart.RUNTEST.output
IC_AS_RESTART_TEST_INP = ./${TEST_CASE_NAME}_${DB}_IC_as_restart.inp
IC_AS_RESTART_TEST_OUT = ./${TEST_CASE_NAME}_${DB}_IC_as_restart.RUNTEST.output


ifndef DB 
	DB=db_tree
endif

ifdef DB2
	./compare_dbs ${TEST_CASE_NAME}  ${DB} ${DB2}
endif
ifdef DB3
	./compare_dbs ${TEST_CASE_NAME}  ${DB} ${DB3}
endif

${TEST_OUT}: $(EXEC)
#	./$(notdir ${EXEC}) ${TEST_INP} >  ${TEST_OUT}
	mv wlt_3d_${EXECTYPE}_${TEST_CASE_NAME}$(DEBUG_STR).out awcm

clean_results:
	rm -f results/*${TEST_CASE_NAME}_${DB}*.res \
	results/*${TEST_CASE_NAME}_${DB}*.exact.soln \
	results/*${TEST_CASE_NAME}_${DB}*.exact.soln_HighPrec \
	results/*${TEST_CASE_NAME}_${DB}*._log 

clean:
	(cd $(AWCM_HOME); gmake DB=$(DB) CASE=${TEST_CASE_DIR}/$(TEST_CASE_NAME) clean )

$(EXEC):
	(cd $(AWCM_HOME); \
	gmake -f Makefile.awcm DB=$(DB) CASE=${TEST_CASE_DIR}/$(TEST_CASE_NAME) awcm )

vis:
	(cd ../..; \
	gmake DB=$(DB) CASE=${TEST_CASE_DIR}/$(TEST_CASE_NAME) vis )
	mv res2vis_$(DB)_$(TEST_CASE_NAME).out res2vis
