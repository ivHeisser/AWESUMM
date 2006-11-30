TOP = ../
ifndef WLT_COMPILE_HOSTNAME
$(error Please define WLT_COMPILE_HOSTNAME)
endif
include $(TOP)makefiles.machine_specific/makefile.$(WLT_COMPILE_HOSTNAME)

# do nothing
all: makefile

# run all tests in TestCases/: (compile all) (run all) (run all numerous)
tests: test1 test2 test3

test1:
	@(\mkdir -p TEST_LOGS && \
	\sh util/RUN.sh TEST_LOGS/compile_all.log TEST_LOGS/compile_err.log > TEST_LOGS/COMPILE.log)
test2: util/compare_solns
	@(\mkdir -p TEST_LOGS && \
	\sh util/RUN_2.sh TEST_LOGS/run_all.log TEST_LOGS/run_err.log > TEST_LOGS/RUN.log)
util/compare_solns:
	@(cd util && make)
test3: util/compare_solns
	@(\mkdir -p TEST_LOGS && \
	\sh util/RUN_3.sh TEST_LOGS/run_numerous_all.log TEST_LOGS/run_numerous_err.log > TEST_LOGS/RUN_numerous.log)


clean:
	@(cd util && gmake clean); \
	(\rm -rf */$(CLEANFLS))

# clean the output of the tests, all the executables and the results
distclean:
	@\rm -rf TEST_LOGS ; \
	(cd util && gmake distclean); \
	(\sh util/clean_results.sh); \
	(\rm -rf */$(CLEANFLS)  */wlt_3d*.out  */TEST.REPORT  */TEST_LOGS  TEST_LOGS  *~ */*~ */*/*~)
