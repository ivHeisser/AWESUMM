# GNU Makefile for for c_wlt_turbstats program
# (Must use gnu make)
#

# include machine specific settings based on HOSTNAME environment variable
TOP=../../
include $(TOP)makefiles.machine_specific/makefile.$(WLT_COMPILE_HOSTNAME)

# Define rule to make f90 files
%.o : ../../%.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@

# Define list of all object files to be made
# fft_util.o
ifneq (,$(findstring ENDIENNESS_SMALL,$(ENDIENNESS)))
   EOBJ    =  endienness_small.o
else
   EOBJ    =  endienness_big.o 
endif

OBJ	=	user_case_stubs.o $(TOP)$(CASE).PARAMS.o \
		shared_modules.o wlt_3d_main_vars.o debug_vars.o \
		wavelet_3d_vars.o io_3d_vars.o $(DATA_STRUCT_SPECIFIC_WLT_VARS) \
		wavelet_filters_vars.o elliptic_solve_3d_vars.o\
		additional_nodes.o \
		wavelet_3d.o coord_mapping.o $(DATA_STRUCT_SPECIFIC_WLT) \
		wavelet_filters.o vector_util.o util_3d.o input_files_reader.o \
		${EOBJ} io_3d.o \
		fft.interface.temperton.o fft.o fft_util.o \
		turb_stats.o spectra.o

c_wlt_turbstats.out : $(OBJ) fftpacktvms.o c_wlt_turbstats.f90 
	$(FC) $(FFLAGS)  $(OBJ) fftpacktvms.o c_wlt_turbstats.f90 \
	-o c_wlt_turbstats.out

c_wlt_turbstats.levfilt.out : $(OBJ) fftpacktvms.o c_wlt_turbstats.levfilt.f90 
	$(FC) $(FFLAGS)  $(OBJ) fftpacktvms.o c_wlt_turbstats.levfilt.f90\
	-o c_wlt_turbstats.levfilt.out

$(OBJ): makefile

$(TOP)$(CASE).PARAMS.o: $(TOP)$(CASE).PARAMS.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@

fftpacktvms.o: ../../fft/fftpacktvms.f
	$(FC77) $(F77FLAGS)  $(RSIZE8) ../../fft/fftpacktvms.f -c -o fftpacktvms.o

#	$(FC77) $(RSIZE8) ../../fft/fftpacktvms.f -c -o fftpacktvms.o


fft.interface.temperton.o: ../../fft/fft.interface.temperton.f90
	$(FC) $(RSIZE8) $(FFLAGS) ../../fft/fft.interface.temperton.f90  -c -o fft.interface.temperton.o

fft.o: ../../fft/fft.f90
	$(FC) $(FFLAGS) ../../fft/fft.f90 -c -o fft.o

fft_util.o: ../../fft/fft_util.f90
	$(FC) $(RSIZE8) $(FFLAGS) ../../fft/fft_util.f90 -c -o fft_util.o

spectra.o: ../../fft/spectra.f90
	$(FC) $(FFLAGS) ../../fft/spectra.f90 -c -o spectra.o

turb_stats.o: turb_stats.f90
	$(FC) $(FFLAGS) turb_stats.f90 -c -o turb_stats.o

tests:
	(\mkdir -p adaptive/TEST_LOGS && \
	\sh adaptive/test_in/RUN.sh > adaptive/TEST_LOGS/all.log 1>>adaptive/TEST_LOGS/all.log 2>>adaptive/TEST_LOGS/all.log)

clean:
	@\rm  -rf $(CLEANFLS); \
	(cd adaptive/ && gmake clean)

distclean:
	@\rm -rf $(CLEANFLS) c_wlt_turbstats.out c_wlt_turbstats.levfilt.out adaptive/TEST_LOGS; \
	(cd adaptive/ && gmake distclean)

