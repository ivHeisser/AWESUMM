# GNU Makefile for for c_wlt_turbstats program
# (Must use gnu make)
#

# First, include the master makefile.  
# This low-level makefile assumes that make.globals  
# is three levels above the current directory.  
TOP = ../../../
include $(TOP)makefile.globals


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
OBJ  	=     	shared_modules.o ${EOBJ}  wavelet_3d_vars.o  \
	        $(DATA_STRUCT_SPECIFIC_WLT_VARS) io_3d_vars.o  wavelet_filters_vars.o \
		util_3d.o additional_nodes.o \
		$(DATA_STRUCT_SPECIFIC_WLT) \
		elliptic_solve_3d_vars.o wavelet_3d.o \
		input_files_reader.o case_file_stubs.o  io_3d.o \
		fft1.o wlt_xxx.o ft_aux.o turb_stats.o bins.o

c_wlt_turbstats.out : $(OBJ)  c_wlt_turbstats.f90 
	$(FC) $(FFLAGS)  $(OBJ) c_wlt_turbstats.f90 \
	-o c_wlt_turbstats.out

#c_wlt_turbstats.levfilt.out : $(OBJ)  fftpacktvms.o  c_wlt_turbstats.levfilt.f90 
#	$(FC) $(FFLAGS)  $(OBJ) fftpacktvms.o c_wlt_turbstats.levfilt.f90\
#	-o c_wlt_turbstats.levfilt.out


$(OBJ): makefile

fft1.o: $(TOP)fft/adaptive/fft1.f
	$(FC77) $(TOP)fft/adaptive/fft1.f -c $(LOCALOPT)

bins.o: $(TOP)TestCases/util/bins.f90
	$(FC) $(FFLAGS) -c $(TOP)TestCases/util/bins.f90

wlt_xxx.o: $(TOP)fft/adaptive/wlt_xxx.f90
	$(FC) $(FFLAGS) -c $(TOP)fft/adaptive/wlt_xxx.f90

ft_aux.o: $(TOP)fft/adaptive/ft_aux.f90
	$(FC) $(FFLAGS) -c $(TOP)fft/adaptive/ft_aux.f90

case_file_stubs.o: ../case_file_stubs.f90
	$(FC) $(FFLAGS) ../case_file_stubs.f90 -c -o case_file_stubs.o

turb_stats.o: turb_stats.f90
	$(FC) $(FFLAGS) turb_stats.f90 -c -o turb_stats.o

clean:
	@\rm  $(CLEANFLS)
distclean: clean
	rm -rf c_wlt_turbstats.out

