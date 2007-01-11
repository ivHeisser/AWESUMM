TOP = ../../
ifndef WLT_COMPILE_HOSTNAME
$(error Please define WLT_COMPILE_HOSTNAME)
endif
include $(TOP)makefiles.machine_specific/makefile.$(WLT_COMPILE_HOSTNAME)

ifeq ($(SUPPORT_CGNS),YES)
CCFLAG += -DCGNS_LIB -I $(CGNSINC)
LINKLIB += -L $(CGNSLIBDIR) -lcgns
endif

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

OBJ  	=     	user_case_stubs.o user_case.PARAMS.o \
		shared_modules.o wlt_3d_main_vars.o debug_vars.o \
		wavelet_3d_vars.o io_3d_vars.o $(DATA_STRUCT_SPECIFIC_WLT_VARS) \
		wavelet_filters_vars.o elliptic_solve_3d_vars.o \
		additional_nodes.o \
		wavelet_3d.o coord_mapping.o $(DATA_STRUCT_SPECIFIC_WLT) \
                wavelet_filters.o vector_util.o util_3d.o input_files_reader.o \
		${EOBJ} io_3d.o \
		tree.cc.o interface.cc.o amr.cc.o code_aux.o code1.o

EXEC = $(TOP)$(dir ${CASE})/res2vis_$(DB)_$(basename $(notdir ${CASE}))$(DEBUG_STR).out

res2vis : $(OBJ)
	$(LINK) $(FFLAGS) $(OBJ) $(LINKLIB) -o $(EXEC)


$(OBJ): makefile

code_aux.o: code_aux.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
code1.o: code1.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
user_case.PARAMS.o: $(TOP)$(CASE).PARAMS.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
user_case_stubs.o: $(TOP)user_case_stubs.f90
	$(FC) $(FFLAGS) -c $(TOP)user_case_stubs.f90

tests:
	@(\mkdir -p TEST_LOGS && \
        \sh test_in/RUN.sh TEST_LOGS/run_all.log TEST_LOGS/run_err.log > TEST_LOGS/RUN.log)
clean:
	@\rm -rf $(CLEANFLS)
distclean: clean
	@\rm -rf  */*~  *~ *.vtk *.q *.xyz ParaViewTrace* TEST_LOGS/ results/

# --- C tree ---
#CDIR = $(TOP)tree-c/
#tree.o: $(CDIR)tree.cc $(CDIR)$(XOBJ) $(CDIR)tree.h
#	$(CC) $(CCFLAG) -c $(CDIR)tree.cc
#interface.o: $(CDIR)interface.cc $(CDIR)$(XOBJ) $(CDIR)tree.h $(CDIR)interface.h $(CDIR)amr.h
#	$(CC) $(CCFLAG) -c $(CDIR)interface.cc
#xx.o: $(CDIR)xx.cc $(CDIR)xx.h
#	$(CC) $(CCFLAG) -c $(CDIR)xx.cc
#amr.o:  $(CDIR)tree.cc $(CDIR)interface.cc $(CDIR)amr.cc \
#	$(CDIR)tree.h  $(CDIR)interface.h  $(CDIR)amr.h
#	$(CC) $(CCFLAG) -c $(CDIR)amr.cc
# --- C tree ---
%.cc.o : $(TOP)tree-c/%.cc
	$(CC) $(CCFLAG) -c $< -o $@
