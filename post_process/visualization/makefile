TOP = ../../
ifndef WLT_COMPILE_HOSTNAME
$(error Please define WLT_COMPILE_HOSTNAME)
endif
include $(TOP)makefiles.machine_specific/makefile.$(WLT_COMPILE_HOSTNAME)

ifeq ($(SUPPORT_CGNS),YES)
CCFLAG += -DCGNS_LIB -I $(CGNSINC)
LINKLIB += -L $(CGNSLIBDIR) -lcgns
endif

# Set DB related flags
FFLAGS += $(DBEXTRAFLAG)
CCFLAG += $(DBEXTRAFLAG)

# Set MPI related flags
EXECTYPE = $(DB)
ifeq ($(MULTIPROC),1)
FFLAGS += -DMULTIPROC $(MPIFLAGS) $(MPIINC)
CCFLAG += -DMULTIPROC 
LINKLIB += $(MPILIB)
EXECTYPE = parallel
endif
# Zoltan library (domain decomposition)
ifeq ($(SUPPORT_ZOLTAN),YES)
ifeq ($(MULTIPROC),1)
  CCFLAG += $(ZOLTANINC) $(MPIINC)
endif
else
  ZOLTANLIB=
  ZOLTANINC=
endif

# Set RES2VIS related flag for  "SUBROUTINE read_solution(...) [io_3d.f90]"
FFLAGS += -DVIS_IO3D

# Define rule to make f90 files
%.o : $(TOP)%.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
%.cc.o : $(TOP)C++/%.cxx
	$(CC) $(CCFLAG) -c $< -o $@
%.db.o : $(TOP)C++/db_tree/%.cxx
	$(CC) $(CCFLAG) -c $< -o $@

# Define list of all object files to be made
# fft_util.o
OBJ  	=     	user_case_stubs.o user_case.PARAMS.o \
		shared_modules.o wlt_3d_main_vars.o debug_vars.o \
		wavelet_3d_vars.o io_3d_vars.o $(DATA_STRUCT_SPECIFIC_WLT_VARS) \
		wavelet_filters_vars.o elliptic_solve_3d_vars.o \
		$(DOMAIN_DECOMPOSITION) curvilinear.o \
		autoCAD_geometry.o wavelet_3d.o parallel.o error_handling.o variable_mapping.o additional_nodes.o \
		coord_mapping.o \
		$(DATA_STRUCT_SPECIFIC_WLT) $(CC_ZOLTAN) \
                wavelet_filters.o vector_util.o util_3d.o input_files_reader.o curvilinear_mesh.o distance.o \
		io.cc.o io_3d.o \
		code_aux.o code1.o #$(CC_OBJ) db_tree_vars.o

EXEC = $(TOP)$(dir ${CASE})/res2vis_${EXECTYPE}_$(basename $(notdir ${CASE}))$(DEBUG_STR).out

ifeq ($(LINK),$(FC))
   LINKFLAGS:=${FFLAGS}
else
   LINKFLAGS:=${CCFLAG}
endif
res2vis : $(OBJ)
	$(LINK) $(LINKFLAGS) $(OBJ) $(LINKLIB) $(ZOLTANLIB) -o $(EXEC)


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
	@\rm -rf $(EXEC) */*~  *~ *.vtk *.q *.xyz ParaViewTrace* TEST_LOGS/ results/

