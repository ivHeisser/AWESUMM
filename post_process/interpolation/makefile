TOP = ../../
ifndef WLT_COMPILE_HOSTNAME
$(error Please define WLT_COMPILE_HOSTNAME)
endif
include $(TOP)makefiles.machine_specific/makefile.$(WLT_COMPILE_HOSTNAME)


# Set DB related flags
FFLAGS += $(DBEXTRAFLAG)
CCFLAG += $(DBEXTRAFLAG)

# stand alone interpolation requires USE_TLL_TREE for AMR::interpolate ()
# and PERIODIC_AMR to allow interpolation for periodic data
CCFLAG += -DUSE_TLL_TREE -DPERIODIC_AMR

# make global f90 files
%.o : ../../%.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
# make global C++ files
%.cc.o : $(TOP)C++/%.cxx
	$(CC) $(CCFLAG) -c $< -o $@
# make local f90 files
%.local.o : %.local.f90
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
		${EOBJ} io.cc.o io_3d.o \
		tll_tree.cc.o \
		$(CC_OBJ) code_aux.o user_array.local.o
ifeq ($(LINK),$(FC))
   LINKFLAGS:=${FFLAGS}
else
   LINKFLAGS:=${CCFLAG}
endif

#EXEC = $(TOP)$(dir ${CASE})/res2vis_$(DB)_$(basename $(notdir ${CASE}))$(DEBUG_STR).out
#EXEC1 = int_$(DB)_$(basename $(notdir ${CASE}))$(DEBUG_STR).out
EXEC2 = int2_$(DB)_$(basename $(notdir ${CASE}))$(DEBUG_STR).out

all: $(EXEC2)


#$(EXEC1) : $(OBJ) int.local.o
#	$(LINK) $(LINKFLAGS) $(OBJ) int.local.o $(LINKLIB) -o $(EXEC1)
$(EXEC2) : $(OBJ) int2.local.o
	$(LINK) $(LINKFLAGS) $(OBJ) int2.local.o $(LINKLIB) -o $(EXEC2)

$(OBJ): makefile

user_case.PARAMS.o: $(TOP)$(CASE).PARAMS.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
user_case_stubs.o: $(TOP)user_case_stubs.f90
	$(FC) $(FFLAGS) -c $(TOP)user_case_stubs.f90
code_aux.o: $(TOP)post_process/visualization/code_aux.f90
	$(FC) $(FFLAGS) -c $(TOP)post_process/visualization/code_aux.f90

tests:
	@(\mkdir -p TEST_LOGS && \
        \sh test_in/RUN.sh TEST_LOGS/run_all.log TEST_LOGS/run_err.log > TEST_LOGS/RUN.log)
clean:
	@\rm -rf $(CLEANFLS)
distclean: clean
	@\rm -rf int_*.out int2_*.out */*~  *~ *.vtk *.q *.xyz ParaViewTrace* TEST_LOGS/ results/
