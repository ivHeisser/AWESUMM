# GNU Makefile for wavelet collocation solver
# (Must use gnu make)
#
# Calling arguments:
# DB  which database routines to use
# CASE which case to link to
#
# Example call:
# gmake DB=db_wrk CASE=case_isoturb_timeint_cn wlt_3d
# gmake DB=db_wrk CASE=case_isoturb_Lagrangian_Mdl wlt_3d
# gmake DB=db_lines CASE=case_isoturb_timeint_cn wlt_3d
#
# Running Test Cases:
# gmake DB=db_wrk TEST_CASE_elliptic_tst1
# gmake DB=db_wrk TEST_CASE_small_vortex_array_tst1
#
#
# First, include the master makefile.  
# This low-level makefile assumes that master.Makefile  
# is two directories above the current directory.  
TOP = .  
include ./makefile.globals


# Define rule to make .f90 and .f files
ifeq ($(FIX_LFCR),YES)

%.o : %.f90
	dos2unix $<
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
.f.o  : 
	dos2unix $<
	$(FC77) $(F77FLAGS) -c $< -o $@

else

%.o : %.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
.f.o : 
	$(FC77) $(F77FLAGS) -c $< -o $@
endif

# Define list of all object files to be made
ifneq (,$(findstring ENDIENNESS_SMALL,$(ENDIENNESS)))
   EOBJ    =  endienness_small.o
   @echo 'endienness = ' $(ENDIENNESS)
else
   EOBJ    =  endienness_big.o 
   @echo 'endienness = ' $(ENDIENNESS)
endif


#
# Get data structure type compiling for from command line arg
#

# Lines DB
ifeq ($(DB),db_lines)
DATA_STRUCT_SPECIFIC_WLT = db_lines_V2_backend.o db_lines_V2_frontend.o   wavelet_3d_lines.o
DBNAME = dblines
theDB: 
	@echo 'DB is defined: ' $(DB)
else

# Pseudo Lines DB
ifeq ($(DB),pseudo_db_lines)
DATA_STRUCT_SPECIFIC_WLT = db_lines.o wavelet_3d_lines.o
DATA_STRUCT_SPECIFIC_WLT_VARS = wavelet_3d_lines_vars.o
DBNAME = pseudo_dblines
theDB: 
	@echo 'DB is defined: ' $(DB)
else

# working array version
ifeq ($(DB),db_wrk)
DATA_STRUCT_SPECIFIC_WLT = wavelet_3d_wrk.o
DATA_STRUCT_SPECIFIC_WLT_VARS = wavelet_3d_wrk_vars.o
DBNAME = wrk
theDB: 
	@echo 'DB is defined: ' $(DB)
	@echo 'OBJ =  ' $(OBJ)
	@echo 'TEST_CASE_NAM =  ' $(TEST_CASE_NAME)
	@echo 'TEST_INP  =  ' $(TEST_INP)
	@echo 'TEST_OUT  =  ' $(TEST_OUT)
	@echo 'EXEC  =  ' $(EXEC)
	@echo 'CASE  =  ' $(CASE)

else
theDB:
	$(error 'DB is not correctly defined. Db types: db_lines, db_wrk')

endif
endif
endif

#
# set executable name based on DB and CASE
#
EXEC = $(dir ${CASE})/wlt_3d_${DBNAME}_$(basename $(notdir ${CASE})).out

#ifeq "$(VERSION)" "PROFILE"

SHARED_OBJ =    shared_modules.o
#reverse_endian.o (place after ${EOBJ})
#OLD OBJ  	=       ${EOBJ}  fft/fftpacktvms.o fft/fft.interface.temperton.o \
#OLD		fft/fft.o  \
#OLD		fft/fft_util.o fft/spectra.o fft/ch_resolution_fs.o \
#OLD		wavelet_3d.o  user_case_db_defs.o  $(DATA_STRUCT_SPECIFIC_WLT)\
#OLD		elliptic_solve_3d.o vector_util.o util_3d.o  input_files_reader.o  $(CASE).o \
#OLD		time_int_cn.o read_data_wray.o read_init.o   \
#OLD		 io_3d.o  default_util.o user_elliptic_IC.o \
#OLD		time_integration_meth2_aux.o time_integration_meth2.o   \
#OLD		time_int_krylov_3d.o  \
#OLD		gaussq.o dgamma.o r1mach.o d1mach.o \
#OLD		wlt_3d_main.o 



OBJ  	=       shared_modules.o ${EOBJ}  fft/fftpacktvms.o fft/fft.interface.temperton.o \
		fft/fft.o  \
		wavelet_3d_vars.o  additional_nodes.o fft/fft_util.o fft/spectra.o fft/ch_resolution_fs.o \
		zgetri.o zgetrf.o  elliptic_solve_3d_vars.o io_3d_vars.o \
		$(DATA_STRUCT_SPECIFIC_WLT_VARS) wavelet_3d.o  $(DATA_STRUCT_SPECIFIC_WLT)   \
		elliptic_solve_3d.o vector_util.o input_files_reader.o wavelet_filters_vars.o \
		util_3d.o wavelet_filters.o  $(CASE).o \
		io_3d.o default_util.o  read_data_wray.o \
		read_init.o time_int_cn.o time_int_krylov_3d.o \
		wlt_3d_main.o reverse_endian.o \
		r1mach.o needblas.o gaussq.o dtrsm.o dqage.o dqag.o dgels.o dgeev.o \
		dgamma.o derfc.o derf.o d1mach.o \
		wlt_3d_main.o 


ifndef LIB_LAPACK
LAPACK_OBJ = dgels.o zgetri.o zgetrf.o dgeev.o  dqag.o \
		derfc.o derf.o  dqage.o needblas.o  dtrsm.o 
endif


ifneq (,$(findstring YES,$(SUPPORT_HDF))) 
READNETCDF = read_netcdf.o 
NETCDFLINK = read_netcdf.o \
-I$(HDFINC) $(HDFLIBDIR)/libmfhdf.a  \
$(HDFLIBDIR)/libdf.a  $(LIBJPEG)/libjpeg.a $(LIBJPEG)/libz.a $(LIBS) 
else
READNETCDF = read_netcdf_no_netcdf_lib.o
NETCDFLINK = read_netcdf_no_netcdf_lib.o
endif



wlt_3d : theDB theCase  $(READNETCDF) $(OBJ)     $(LAPACK_OBJ)
	@echo 'endienness = ' $(ENDIENNESS)
	@echo 'Compiling on ' $(COMPILE_MACHINE)
	@echo 'OBJ =  ' $(OBJ)
	$(FC) $(FFLAGS) $(SHARED_OBJ)  $(OBJ) $(NETCDFLINK) $(LIB_LAPACK) $(LAPACK_OBJ) -o $(EXEC)



all: wlt_3d.out  isopost inter 



#
# Get case we are compiling for from command line arg
#
theCase:
ifdef CASE
	@echo 'CASE is defined: ' $(CASE)
else
	$(error 'ERROR: CASE is not defined. The correct syntax is: gmake CASE=casename')
endif



read_netcdf.o: read_netcdf.f90
	$(FC) -c $(FFLAGS)  -I$(HDFINC) $< -o $@

#
# we link in a version of endienness_xxx.f90 that will return
# the endienness of this machine
ifneq (,$(findstring ENDIENNESS_BIG,$(ENDIENNESS)))
endienness.o: endienness_big.f90
	$(FC) -c $(FFLAGS) $< -o endienness.o
else
endienness.o: endienness_small.f90
	$(FC) -c $(FFLAGS) $< -o endienness.o
endif

#time_integration_meth2.o: time_integration_meth2.f90
#	$(FC) -c $(FFLAGS) -O3 $(FPPFLAGS) -I$(HDFINC) $< -o $@
#else
#wlt_3d.out : $(OBJ)  read_netcdf_no_netcdf_lib.o
#	echo 'case that does not support netcdf'
#	echo $(SUPPORT_HDF)
#	$(FC) $(FFLAGS) $(OBJ)  read_netcdf_no_netcdf_lib.o -o wlt_3d.out
#endif

#$(OBJ): makefile

fft/fftpacktvms.o: fft/fftpacktvms.f
	$(FC77) $(F77FLAGS)  $(RSIZE8) fft/fftpacktvms.f -c -o fft/fftpacktvms.o


# post processing for isotropic turbulence (D.G.)
isopost: theDB
	(cd post_process/view_spectra ;  \
	gmake ENDIENNESS=$(ENDIENNESS) DATA_STRUCT_SPECIFIC_WLT=$(DATA_STRUCT_SPECIFIC_WLT) )

# General postprocessing
inter: theDB
	(cd post_process ;  \
	gmake ENDIENNESS=$(ENDIENNESS) DATA_STRUCT_SPECIFIC_WLT=$(DATA_STRUCT_SPECIFIC_WLT) )

# postprocessing to convert output data to different graphics file formats.
convert: theDB
	(cd post_process/convert_output_format ; \
	gmake ENDIENNESS=$(ENDIENNESS) DATA_STRUCT_SPECIFIC_WLT=$(DATA_STRUCT_SPECIFIC_WLT) )



#########################################################################################################
# BEGIN TEST CASES
#########################################################################################################



#
# Elliptic case, 3D with non-periodic BC's
# For any case we must define two things:
# 1) TEST_CASE_NAME
# 2) TEST_CASE_DIR
#
TEST_CASE_elliptic_tst1:	TEST_CASE_NAME = case_elliptic_poisson
TEST_CASE_elliptic_tst1:	TEST_CASE_DIR  = TestCases/EllipticTest1
TEST_CASE_elliptic_tst1:	TEST_CASE


#
# Time evolution of decaying isotropic turbulence case, 3D with periodic BC's
# For any case we must define two things:
# 1) TEST_CASE_NAME
# 2) TEST_CASE_DIR
#
TEST_CASE_isoturb_tst1:	TEST_CASE_NAME = case_isoturb_Lagrangian_Mdl.DeltaMij
TEST_CASE_isoturb_tst1:	TEST_CASE_DIR  = TestCases/IsoturbTest1
TEST_CASE_isoturb_tst1:	TEST_CASE


#
# Time evolution of decaying isotropic turbulence case, 3D with periodic BC's
# For any case we must define two things:
# 1) TEST_CASE_NAME
# 2) TEST_CASE_DIR
#
TEST_CASE_small_vortex_array_tst1:	TEST_CASE_NAME = case_small_vortex_array
TEST_CASE_small_vortex_array_tst1:	TEST_CASE_DIR  = TestCases/SmallVortexArrayTest1
TEST_CASE_small_vortex_array_tst1:	TEST_CASE


#
# Run Generic TEST CASE
#
TEST_CASE:	TEST_INP = ./${TEST_CASE_NAME}.inp
TEST_CASE:	TEST_OUT = ./${TEST_CASE_NAME}.testing.output
TEST_CASE:	EXEC = $(dir ${CASE})/wlt_3d_${DBNAME}_${TEST_CASE_NAME}.out
TEST_CASE:  CASE = ${TEST_CASE_DIR}/${TEST_CASE_NAME}
TEST_CASE: clean
	(gmake DB=$(DB) CASE=$(CASE) wlt_3d );
	(cd $(dir ${EXEC}) ; rm -f results/*.res results/*.exact.soln results/*._log ; ./$(notdir ${EXEC}) ${TEST_INP} >  ${TEST_OUT} );


#########################################################################################################
# END BEGIN TEST CASES
#########################################################################################################

#OLD: @\rm   $(CLEANFLS); \

clean:
	@\rm   $(CLEANFLS); \
	(cd post_process ; gmake --ignore-errors clean) ;\
	(cd post_process/view_spectra ; gmake --ignore-errors clean) ;\
	(cd post_process/convert_output_format ; gmake --ignore-errors clean) ;\
	(find .   \(  -name '*.o' \)  -exec rm -f  {} \; ) ;

tartest:
	echo $(FTAR)

tar:
	tar $(FTAR) ./wlt_3d.tar.gz \
		$(TAR_MACHINE_SPECIFIC)  \
		./wavelet_3d.f90 input_files_reader.f90 \
		./db_lines.f90 ./user_case_db_defs.f90 \
		./db_lines_V2_frontend.f90 ./db_lines_V2_backend.f90 \
		./wavelet_3d_lines.f90 ./default_util.f90 \
		./wlt_3d_main.f90  ./elliptic_solve_3d.f90  ./io_3d.f90  \
		./util_3d.f90 ./shared_modules.f90 ./vector_util.f90 \
		./time_int_krylov_3d.f90 ./wavelet_3d_wrk.f90 \
		./user_elliptic_IC.f90 ./sgs_models.f90 \
		./time_integration_meth2_aux.f90 ./time_integration_meth2.f90\
		./user_case.f90 \
		./case_isoturb.f90 ./case_vortex_array.f90 ./case_channel.f90 \
		./case_sphere.f90 ./case_vortex_timeint_cn.f90 ./case_isoturb_timeint_cn.f90 \
		./case_isoturb_Lagrangian_Mdl.V2.f90 ./case_isoturb_Lagrangian_Mdl.f90  \
		./case_isoturb_Lagrangian_Mdl.f90 \
		./read_netcdf.f90 ./read_netcdf_no_netcdf_lib.f90 ./time_int_cn.f90 \
		./read_init.f90    \
		./user_case_stubs.f90 \
		./dgels.f ./zgetri.f ./zgetrf.f ./dgeev.f \
		./gaussq.f ./dqag.f ./d1mach.f \
		./derfc.f ./derf.f ./dgamma.f ./dqage.f \
		./needblas.f ./r1mach.f ./dtrsm.f \
		./endienness_big.f90  \
		./endienness_small.f90 \
		./makefile ./makefile.globals ./post_process/makefile \
		./poisson_3d_template.inp \
		./post_process/c_wlt_3d.m  \
		./post_process/c_wlt_3d_movie.m  \
		./post_process/c_wlt_inter.f90    \
		./post_process/inter3d.m \
		./post_process/mycolorbar.m \
		./post_process/mycontourf.m  \
		./post_process/c_wlt_3d_isostats.m \
		./post_process/vor_pal.m \
		./post_process/view_spectra/c_wlt_turbstats.f90\
		./post_process/view_spectra/makefile \
		./fft/spectra.f90 \
		./fft/ch_resolution_fs.f90 \
		./fft/fftpacktvms.f \
		./fft/fft.interface.temperton.f90   \
		./fft/fft.f90  \
		./fft/fft_util.f90 \
		./read_data_wray.f90 \
		./reverse_endian.f 

#
# fix dos linefeed/return -> linefeed to compile correctly on unix
dos2unix:
	find .   \( -name '*.f90' -o -name '*.f'  \)  -exec  echo {} \; -exec dos2unix --dos2unix {} \;

