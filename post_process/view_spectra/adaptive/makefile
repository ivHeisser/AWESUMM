# GNU Makefile for for c_wlt_turbstats program
# (Must use gnu make)
#

TOP = ../../../
ifndef WLT_COMPILE_HOSTNAME
$(error Please define WLT_COMPILE_HOSTNAME)
endif
include $(TOP)makefiles.machine_specific/makefile.$(WLT_COMPILE_HOSTNAME)

# Set DB related flags
FFLAGS += $(DBEXTRAFLAG)
CCFLAG += $(DBEXTRAFLAG)

# Set MPI related flags
EXECTYPE = $(DB)
ifeq ($(MULTIPROC),1)
FFLAGS += -DMULTIPROC $(MPIFLAGS) $(MPIINC)
LINKLIB += $(MPILIB)
EXECTYPE = parallel
endif

# Define rule to make .o and .cc.o files
%.o : $(TOP)%.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
%.cc.o : $(TOP)C++/%.cxx
	$(CC) $(CCFLAG) -c $< -o $@
%.local.o : %.local.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@


# Define list of all object files to be made
# fft_util.o

# shared global variables
SHARED_OBJ =    shared_modules.o wlt_3d_main_vars.o debug_vars.o

OBJ     =       ${SHARED_OBJ} \
	     	user_case_stubs.o user_case.PARAMS.o curvilinear.o \
		shared_modules.o wlt_3d_main_vars.o debug_vars.o \
		wavelet_3d_vars.o io_3d_vars.o $(DATA_STRUCT_SPECIFIC_WLT_VARS) \
		wavelet_filters_vars.o elliptic_solve_3d_vars.o \
		wavelet_3d.o \
		domain_geometric.o domain_zoltan_empty.o \
		parallel.o error_handling.o variable_mapping.o autoCAD_geometry.o \
		coord_mapping.o additional_nodes.o \
		$(DATA_STRUCT_SPECIFIC_WLT) \
		wavelet_filters.o vector_util.o util_3d.o input_files_reader.o \
		io.cc.o distance.o io_3d.o \
		tll_tree.cc.o \
                fft1.o wlt_xxx.o parameters.local.o ft_aux.o turb_stats.local.o bins.o


ifeq ($(LINK),$(FC))
   LINKFLAGS:=${FFLAGS}
else
   LINKFLAGS:=${CCFLAG}
endif


EXEC = $(TOP)$(dir ${CASE})/c_wlt_turbstats_adaptive_${EXECTYPE}_$(basename $(notdir ${CASE}))$(DEBUG_STR).out

all: $(OBJ)  c_wlt_turbstats.local.o
	$(LINK) $(LINKFLAGS) $(OBJ) c_wlt_turbstats.local.o $(LINKLIB) -o $(EXEC)



user_case.PARAMS.o: $(TOP)$(CASE).PARAMS.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@

fft1.o: $(TOP)fft/adaptive/fft1.f
	$(FC77) $(F77FLAGS) $(TOP)fft/adaptive/fft1.f -c $(LOCALOPT)

bins.o: $(TOP)TestCases/util/bins.f90
	$(FC) $(FFLAGS) -c $(TOP)TestCases/util/bins.f90

wlt_xxx.o: $(TOP)fft/adaptive/wlt_xxx.f90
	$(FC) $(FFLAGS) -c $(TOP)fft/adaptive/wlt_xxx.f90

ft_aux.o: $(TOP)fft/adaptive/ft_aux.f90 parameters.local.o
	$(FC) $(FFLAGS) -c $(TOP)fft/adaptive/ft_aux.f90



clean:
	@\rm -rf $(CLEANFLS)
distclean: clean
	@\rm -rf  *~ test_in/*~

