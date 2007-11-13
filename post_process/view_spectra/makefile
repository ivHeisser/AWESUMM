TOP=../../
ifndef WLT_COMPILE_HOSTNAME
$(error Please define WLT_COMPILE_HOSTNAME)
endif
include $(TOP)makefiles.machine_specific/makefile.$(WLT_COMPILE_HOSTNAME)

# Set DB related flags
FFLAGS += $(DBEXTRAFLAG)
CCFLAG += $(DBEXTRAFLAG)

# Define rule to make .o ans .cc.o files
%.o : $(TOP)%.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
%.cc.o : $(TOP)C++/%.cxx
	$(CC) $(CCFLAG) -c $< -o $@
%.local.o: %.local.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@

# Define list of all object files to be made
# fft_util.o
ifneq (,$(findstring ENDIENNESS_SMALL,$(ENDIENNESS)))
   EOBJ    =  endienness_small.o
else
   EOBJ    =  endienness_big.o 
endif

OBJ	=	user_case_stubs.o user_case.PARAMS.o \
		shared_modules.o wlt_3d_main_vars.o debug_vars.o \
		wavelet_3d_vars.o io_3d_vars.o $(DATA_STRUCT_SPECIFIC_WLT_VARS) \
		wavelet_filters_vars.o elliptic_solve_3d_vars.o\
		additional_nodes.o \
		wavelet_3d.o coord_mapping.o $(DATA_STRUCT_SPECIFIC_WLT) \
		wavelet_filters.o vector_util.o util_3d.o input_files_reader.o \
		${EOBJ} io.cc.o io_3d.o \
		tll_tree.cc.o \
		fft.interface.temperton.o fft.o fft_util.o \
		turb_stats.local.o spectra.o fftpacktvms.o
		#tree.cc.o interface.cc.o  tll_tree.cc.o amr.cc.o \

ifeq ($(LINK),$(FC))
   LINKFLAGS:=${FFLAGS}
else
   LINKFLAGS:=${CCFLAG}
endif

all: c_wlt_turbstats.out

c_wlt_turbstats.out: $(OBJ) c_wlt_turbstats.local.o
	$(LINK) $(LINKFLAGS) $(OBJ) c_wlt_turbstats.local.o $(LINKLIB) -o c_wlt_turbstats.out

#c_wlt_turbstats.levfilt.out: $(OBJ) c_wlt_turbstats.levfilt.o
#	$(LINK) $(LINKFLAGS) $(OBJ) c_wlt_turbstats.levfilt.o $(LINKLIB) -o c_wlt_turbstats.levfilt.out

$(OBJ): makefile

user_case.PARAMS.o: $(TOP)$(CASE).PARAMS.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@

fftpacktvms.o: ../../fft/fftpacktvms.f
	$(FC77) $(F77FLAGS)  $(RSIZE8) ../../fft/fftpacktvms.f -c -o fftpacktvms.o

fft.interface.temperton.o: ../../fft/fft.interface.temperton.f90
	$(FC) $(RSIZE8) $(FFLAGS) ../../fft/fft.interface.temperton.f90  -c -o fft.interface.temperton.o

fft.o: ../../fft/fft.f90
	$(FC) $(FFLAGS) ../../fft/fft.f90 -c -o fft.o

fft_util.o: ../../fft/fft_util.f90
	$(FC) $(RSIZE8) $(FFLAGS) ../../fft/fft_util.f90 -c -o fft_util.o

spectra.o: ../../fft/spectra.f90
	$(FC) $(FFLAGS) ../../fft/spectra.f90 -c -o spectra.o



tests:
	@\mkdir -p adaptive/TEST_LOGS && \
	\sh adaptive/test_in/RUN.sh all.log err.log > adaptive/TEST_LOGS/RUN.log

clean:
	@\rm  -rf $(CLEANFLS); \
	(cd adaptive/ && gmake clean)

distclean:
	@\rm -rf $(CLEANFLS) c_wlt_turbstats.out c_wlt_turbstats.levfilt.out adaptive/TEST_LOGS; \
	(cd adaptive/ && gmake distclean)

