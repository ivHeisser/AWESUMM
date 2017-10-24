
# include machine specific settings based on WLT_COMPILE_HOSTNAME environment variable
ifndef WLT_COMPILE_HOSTNAME
$(error Please define WLT_COMPILE_HOSTNAME)
endif
include ../makefiles.machine_specific/makefile.$(WLT_COMPILE_HOSTNAME)

# Define rule to make .o and .cc.o files
%.cc.o : ./%.cxx
	$(CC) $(CCFLAG) $(GTESTINCFLAG) -c $< -o $@

# Define list of all object files to be made
GTESTOBJ     =       sample1.cc.o sample1_unittest.cc.o #\

all: $(GTESTOBJ)
	$(CC) $(CCFLAG) $(GTESTINCFLAG) $(GTESTOBJ) gtest_main.cxx -o gtest.out $(GTESTLIBFLAG)

#g++ -c /home/alex/wlt/googletest_git/googletest/samples/sample1_unittest.cc  -I/opt/gtest/include
#g++ -I/opt/gtest/include ~/wlt/googletest_git/googletest/src/gtest_main.cc sample1.o sample1_unittest.o -pthread -L/opt/gtest/lib/ -lgtest

.PHONY: clean
clean:
	@\rm -rf $(CLEANFLS);

.PHONY: distclean
distclean:
	@\rm -rf $(CLEANFLS) *~ gtest.out

