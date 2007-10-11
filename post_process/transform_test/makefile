TOP = ../../

# include machine specific settings based on WLT_COMPILE_HOSTNAME environment variable
ifndef WLT_COMPILE_HOSTNAME
$(error Please define WLT_COMPILE_HOSTNAME)
endif
include $(TOP)makefiles.machine_specific/makefile.$(WLT_COMPILE_HOSTNAME)

# Define rule to make f90 files
%.o : $(TOP)%.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
%.cc.o : $(TOP)tree-c/%.cxx
	$(CC) $(CCFLAG) -c $< -o $@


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
		wavelet_filters.o vector_util.o util_3d.o \
		input_files_reader.o \
		${EOBJ} io.cc.o io_3d.o 

all: $(OBJ)  c_wlt_turbstats.f90 
	$(FC) $(FFLAGS)  $(OBJ) c_wlt_turbstats.f90 \
	-o x.$(DB).out

user_case_stubs.o: $(TOP)user_case_stubs.f90
	$(FC) $(FFLAGS) $(TOP)user_case_stubs.f90 -c

user_case.db_lines.o: user_case.db_lines.f90
	$(FC) $(FFLAGS) user_case.db_lines.f90 -c

clean:
	@\rm -rf $(CLEANFLS)
distclean: clean
	@\rm -rf x.db_*.out *~

