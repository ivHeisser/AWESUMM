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


# Tree DB (C++ variable size nodes)
ifeq ($(DB),db_tree)
CC_OBJ = tree.cc.o interface.cc.o amr.cc.o
DATA_STRUCT_SPECIFIC_WLT = db_tree.o wavelet_3d_tree.o $(CC_OBJ)
DATA_STRUCT_SPECIFIC_WLT_VARS = db_tree_vars.o wavelet_3d_tree_vars.o
DATA_STRUCT_SPECIFIC_VT = variable_thresholding.o
ifdef MP
MULTIPROC=1
endif
endif


# shared global variables
SHARED_OBJ =    shared_modules.o wlt_3d_main_vars.o debug_vars.o


OBJ	=	${SHARED_OBJ} \
		user_case_stubs.o user_case.PARAMS.o curvilinear.o \
		wavelet_3d_vars.o io_3d_vars.o $(DATA_STRUCT_SPECIFIC_WLT_VARS) \
		wavelet_filters_vars.o elliptic_solve_3d_vars.o \
		parallel.o error_handling.o variable_mapping.o \
		autoCAD_geometry.o additional_nodes.o \
		wavelet_3d.o coord_mapping.o $(DATA_STRUCT_SPECIFIC_WLT) \
		wavelet_filters.o vector_util.o util_3d.o input_files_reader.o \
		curvilinear_mesh.o distance.o geometry_helper.o \
                freundBC.o equations_compressible.o equations_compressible_utils.o \
                compressible_mean_vars.o \
		sgs_util.o \
		$(DATA_STRUCT_SPECIFIC_VT) \
		io.cc.o io_3d.o tll_tree.cc.o \
		fft.interface.temperton.o fft.o fft_util.o \
		turb_stats.local.o spectra.o fftpacktvms.o

ifeq ($(LINK),$(FC))
   LINKFLAGS:=${FFLAGS}
else
   LINKFLAGS:=${CCFLAG}
endif



EXEC = $(TOP)$(dir ${CASE})/c_wlt_turbstats_$(DB)_$(basename $(notdir ${CASE}))$(DEBUG_STR).out
EXEC2 = $(TOP)$(dir ${CASE})/c_wlt_turbstats_time_average_$(DB)_$(basename $(notdir ${CASE}))$(DEBUG_STR).out

all: c_wlt_turbstats c_wlt_turbstats_time_average
c_wlt_turbstats: $(OBJ) c_wlt_turbstats.local.o
	$(LINK) $(LINKFLAGS) $(OBJ) c_wlt_turbstats.local.o $(LINKLIB) -o $(EXEC)
c_wlt_turbstats_time_average: $(OBJ) stats_timeavg.local.o
	$(LINK) $(LINKFLAGS) $(OBJ) stats_timeavg.local.o $(LINKLIB) -o $(EXEC2)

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
	@\rm -rf $(CLEANFLS)  adaptive/TEST_LOGS; \
	(cd adaptive/ && gmake distclean)

