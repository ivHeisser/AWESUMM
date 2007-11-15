TOP = ../../
ifndef WLT_COMPILE_HOSTNAME
$(error Please define WLT_COMPILE_HOSTNAME)
endif
include $(TOP)makefiles.machine_specific/makefile.$(WLT_COMPILE_HOSTNAME)

# Define rule to make f90 files
%.o :: $(TOP)%.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
%.cc.o : $(TOP)C++/%.cxx
	$(CC) $(CCFLAG) -c $< -o $@


# Define list of all object files to be made
ifneq (,$(findstring ENDIENNESS_SMALL,$(ENDIENNESS)))
  EOBJ = endienness_small.o
else
  EOBJ = endienness_big.o
endif
OBJ     =       shared_modules.o wlt_3d_main_vars.o debug_vars.o \
		wavelet_filters_vars.o wavelet_3d_vars.o wavelet_3d_wrk_vars.o \
                additional_nodes.o io_3d_vars.o wavelet_3d.o wavelet_3d_wrk.o \
                user_case_stubs.o elliptic_solve_3d_vars.o \
		parallel.o ${EOBJ} \
		input_files_reader.o io.cc.o io_3d.o \
		com_sol_aux.o com_sol.o bins.o
ifeq ($(LINK),$(FC))
   LINKFLAGS:=${FFLAGS}
else
   LINKFLAGS:=${CCFLAG}
endif
all: compare_solns

bins.o: bins.f90
	$(FC) $(FFLAGS) -c bins.f90

compare_solns : $(OBJ)
	$(LINK) $(LINKFLAGS) $(OBJ) $(LINKLIB) -o compare_solns

com_sol_aux.o: com_sol_aux.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@

com_sol.o: com_sol.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@

$(OBJ): makefile

clean:
	@\rm -rf $(CLEANFLS)
distclean: clean
	@\rm -rf *~ compare_solns

