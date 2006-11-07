
# do nothing
all: makefile

# run tests
tests:
	(\mkdir -p TEST_LOGS && \
	\sh util/RUN.sh TEST_LOGS/compile_all.log TEST_LOGS/compile_err.log > TEST_LOGS/COMPILE.log)



clean:
	@(cd util && gmake clean)

# clean the results of the tests
# clean all the executables and the results
distclean:
	@\rm -rf TEST_LOGS ; \
	(cd util && gmake distclean)

