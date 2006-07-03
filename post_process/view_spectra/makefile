# GNU Makefile for for c_wlt_turbstats program
# (Must use gnu make)
#

# First, include the master makefile.  
# This low-level makefile assumes that make.globals  
# is two directories above the current directory.  
TOP = ../../
include $(TOP)makefile.globals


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
OBJ  	=     	shared_modules.o ${EOBJ}  wavelet_3d_vars.o  \
	        $(DATA_STRUCT_SPECIFIC_WLT_VARS) io_3d_vars.o  wavelet_filters_vars.o \
		additional_nodes.o \
		$(DATA_STRUCT_SPECIFIC_WLT) \
		elliptic_solve_3d_vars.o wavelet_3d.o \
		input_files_reader.o case_file_stubs.o  io_3d.o fft.interface.temperton.o   \
		fft.o  spectra.o   turb_stats.o 



c_wlt_turbstats.out : $(OBJ)  fftpacktvms.o  c_wlt_turbstats.f90 
	$(FC) $(FFLAGS)  $(OBJ) fftpacktvms.o c_wlt_turbstats.f90 \
	-o c_wlt_turbstats.out

c_wlt_turbstats.levfilt.out : $(OBJ)  fftpacktvms.o  c_wlt_turbstats.levfilt.f90 
	$(FC) $(FFLAGS)  $(OBJ) fftpacktvms.o c_wlt_turbstats.levfilt.f90\
	-o c_wlt_turbstats.levfilt.out


$(OBJ): makefile

fftpacktvms.o: ../../fft/fftpacktvms.f
	$(FC77) $(F77FLAGS)  $(RSIZE8) ../../fft/fftpacktvms.f -c -o fftpacktvms.o


fft.interface.temperton.o: ../../fft/fft.interface.temperton.f90
	$(FC) $(FFLAGS) ../../fft/fft.interface.temperton.f90  -c -o fft.interface.temperton.o

fft.o: ../../fft/fft.f90
	$(FC) $(FFLAGS) ../../fft/fft.f90 -c -o fft.o

spectra.o: ../../fft/spectra.f90
	$(FC) $(FFLAGS) ../../fft/spectra.f90 -c -o spectra.o

case_file_stubs.o: case_file_stubs.f90
	$(FC) $(FFLAGS) case_file_stubs.f90 -c -o case_file_stubs.o

turb_stats.o: turb_stats.f90
	$(FC) $(FFLAGS) turb_stats.f90 -c -o turb_stats.o


clean:
	@\rm  $(CLEANFLS)

