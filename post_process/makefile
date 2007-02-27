#set the compiler name
#FC	=	ifc 
# Set compiler flags FFLAGS
#
#optimized with debugging
#FFLAGS   =        -w95  -extend_source  -cm -tpp7 -xW -O3  -g   
#
#extra run time checks
#FFLAGS   =      -w95  -extend_source  -cm  -xW -O0  -g -CB -CA -CS -CV    
#
#just debugging
#FFLAGS   =      -w95  -extend_source  -cm  -xW -O0  -g     
# GNU Makefile for for c_wlt_turbstats program
# (Must use gnu make)
#


# include machine specific settings based on WLT_COMPILE_HOSTNAME environment variable
ifndef WLT_COMPILE_HOSTNAME
$(error Please define WLT_COMPILE_HOSTNAME)
endif
include ../makefiles.machine_specific/makefile.$(WLT_COMPILE_HOSTNAME)


# Define rule to make .o and .cc.o files
%.o :: ../%.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@ 
%.cc.o : ../tree-c/%.cc
	$(CC) $(CCFLAG) -c $< -o $@

# Define list of all object files to be made
#
ifneq (,$(findstring ENDIENNESS_SMALL,$(ENDIENNESS)))
   EOBJ    =  endienness_small.o
else
   EOBJ    =  endienness_big.o 
endif
OBJ  	=  	shared_modules.o wlt_3d_main_vars.o debug_vars.o \
		wavelet_filters_vars.o wavelet_3d_vars.o wavelet_3d_wrk_vars.o \
		additional_nodes.o io_3d_vars.o wavelet_3d.o wavelet_3d_wrk.o \
		user_case_stubs.o elliptic_solve_3d_vars.o ${EOBJ} input_files_reader.o \
		io.cc.o io_3d.o 

c_wlt_inter.out : $(OBJ) c_wlt_inter.f90 
	$(FC) $(FFLAGS) $(OBJ)  c_wlt_inter.f90 -o c_wlt_inter.out


#testing program to make vtk file format from output data file
#mk_vtk.out : c_wlt_mk_vtk.f90
#	$(FC) $(FFLAGS)  c_wlt_mk_vtk.f90 -o mk_vtk.out

tests:
	@(cd view_spectra && gmake tests); \
	(cd visualization && gmake tests)

clean:
	@\rm -rf $(CLEANFLS); \
	(cd view_spectra && gmake clean); \
	(cd visualization && gmake clean); \
	(cd interpolation && gmake clean); \
	(cd convert_output_format && gmake clean); \
	(cd transform_test && gmake clean)

distclean:
	@\rm -rf $(CLEANFLS) c_wlt_inter.out; \
	(cd view_spectra && gmake distclean); \
	(cd visualization && gmake distclean); \
	(cd interpolation && gmake distclean); \
	(cd convert_output_format && gmake distclean); \
	(cd transform_test && gmake distclean)


# What is going on in the following directories ?
#  amira.visualization/
#  compare_results/
#  sliceomatic/
