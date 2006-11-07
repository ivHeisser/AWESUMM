# GNU Makefile for for c_wlt_turbstats program
# (Must use gnu make)
#

TOP = ../../../

# include machine specific settings based on HOSTNAME environment variable
include $(TOP)makefiles.machine_specific/makefile.$(HOSTNAME)


# Define rule to make f90 files
%.o : ../../../%.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@

# Define list of all object files to be made
# fft_util.o
ifneq (,$(findstring ENDIENNESS_SMALL,$(ENDIENNESS)))
   EOBJ    =  endienness_small.o
else
   EOBJ    =  endienness_big.o 
endif
ifeq ($(DB),db_lines)
   LOCAL_SUBSTITUTIONS=user_case.db_lines.o
else
   LOCAL_SUBSTITUTIONS=
endif
OBJ  	=     	user_case_stubs.o $(LOCAL_SUBSTITUTIONS) \
		shared_modules.o wlt_3d_main_vars.o debug_vars.o \
		wavelet_3d_vars.o io_3d_vars.o $(DATA_STRUCT_SPECIFIC_WLT_VARS) \
		wavelet_filters_vars.o elliptic_solve_3d_vars.o \
		additional_nodes.o \
		wavelet_3d.o coord_mapping.o $(DATA_STRUCT_SPECIFIC_WLT) \
		wavelet_filters.o vector_util.o util_3d.o input_files_reader.o \
		${EOBJ} io_3d.o \
                fft1.o wlt_xxx.o parameters.o ft_aux.o turb_stats.o bins.o

c_wlt_turbstats.$(DB).out : $(OBJ)  c_wlt_turbstats.f90 
	$(FC) $(FFLAGS)  $(OBJ) c_wlt_turbstats.f90 -o c_wlt_turbstats.$(DB).out

user_case.db_lines.o: user_case.db_lines.f90
	$(FC) $(FFLAGS) user_case.db_lines.f90 -c

fft1.o: $(TOP)fft/adaptive/fft1.f
	$(FC77) $(F77FLAGS) $(TOP)fft/adaptive/fft1.f -c $(LOCALOPT)

bins.o: $(TOP)TestCases/util/bins.f90
	$(FC) $(FFLAGS) -c $(TOP)TestCases/util/bins.f90

wlt_xxx.o: $(TOP)fft/adaptive/wlt_xxx.f90
	$(FC) $(FFLAGS) -c $(TOP)fft/adaptive/wlt_xxx.f90

ft_aux.o: $(TOP)fft/adaptive/ft_aux.f90 parameters.o
	$(FC) $(FFLAGS) -c $(TOP)fft/adaptive/ft_aux.f90

user_case_stubs.o: $(TOP)user_case_stubs.f90
	$(FC) $(FFLAGS) $(TOP)user_case_stubs.f90 -c -o

turb_stats.o: turb_stats.f90 parameters.o
	$(FC) $(FFLAGS) turb_stats.f90 -c -o turb_stats.o

parameters.o: parameters.f90
	$(FC) $(FFLAGS) parameters.f90 -c -o parameters.o

clean:
	@\rm -rf $(CLEANFLS)
distclean: clean
	@\rm -rf  c_wlt_turbstats.*.out *~ test_in/*~

