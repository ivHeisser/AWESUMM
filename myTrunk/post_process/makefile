
# include machine specific settings based on WLT_COMPILE_HOSTNAME environment variable
ifndef WLT_COMPILE_HOSTNAME
$(error Please define WLT_COMPILE_HOSTNAME)
endif
#include ../makefiles.machine_specific/makefile.$(WLT_COMPILE_HOSTNAME)
include ../makefiles.machine_specific/makefile.ifort_gcc.64



# Define rule to make .o and .cc.o files
%.o :: ../%.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@ 
%.cc.o : ../tree-c/%.cxx
	$(CC) $(CCFLAG) -c $< -o $@

# Define list of all object files to be made
ifneq (,$(findstring ENDIENNESS_SMALL,$(ENDIENNESS)))
   EOBJ    =  endienness_small.o
else
   EOBJ    =  endienness_big.o 
endif
OBJ  	=  	shared_modules.o wlt_3d_main_vars.o debug_vars.o \
		wavelet_filters_vars.o wavelet_3d_vars.o wavelet_3d_wrk_vars.o \
		additional_nodes.o io_3d_vars.o wavelet_3d.o wavelet_3d_wrk.o \
		user_case_stubs.o elliptic_solve_3d_vars.o ${EOBJ} input_files_reader.o \
		io.cc.o io_3d.o 

ifeq ($(LINK),$(FC))
   LINKFLAGS:=${FFLAGS}
else
   LINKFLAGS:=${CCFLAG}
endif

all: c_wlt_inter.out res2matlab.out

c_wlt_inter.out: $(OBJ) c_wlt_inter.f90
	$(LINK) $(LINKFLAGS) $(OBJ)  c_wlt_inter.f90 -o c_wlt_inter.out $(LINKLIB)

res2matlab.out: $(OBJ) res2matlab.f90
	$(LINK) $(LINKFLAGS) $(OBJ)  res2matlab.f90 -o res2matlab.out $(LINKLIB)

tests:
	@(cd view_spectra && gmake tests); \
	(cd visualization && gmake tests); \
	(cd interpolation && gmake tests)
clean:
	@\rm -rf $(CLEANFLS); \
	(cd view_spectra && gmake clean); \
	(cd visualization && gmake clean); \
	(cd interpolation && gmake clean); \
	(cd convert_output_format && gmake clean); \
	(cd transform_test && gmake clean)
distclean:
	@\rm -rf $(CLEANFLS) *~ c_wlt_inter.out res2matlab.out; \
	(cd view_spectra && gmake distclean); \
	(cd visualization && gmake distclean); \
	(cd interpolation && gmake distclean); \
	(cd convert_output_format && gmake distclean); \
	(cd transform_test && gmake distclean)


# What is going on in the following directories ?
#  amira.visualization/
#  compare_results/
#  sliceomatic/
