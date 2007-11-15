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
OBJ  	=     	shared_modules.o   wavelet_3d.o wavelet_3d_wrk.o input_files_reader.o \
		parallel.o io_3d.o \
		  vector_util.o  write_amira_psi_format.o \
		 write_amira_am_format.o  ${EOBJ}



c_wlt_mkviz.out : $(OBJ)    c_wlt_mkviz.f90 
	$(FC) $(FFLAGS)  $(OBJ)  c_wlt_mkviz.f90\
	-o c_wlt_mkviz.test.out



$(OBJ): makefile

fftpacktvms.o: ../../fft/fftpacktvms.f
	$(FC77) $(F77FLAGS)  $(RSIZE8) ../../fft/fftpacktvms.f -c -o fftpacktvms.o


fft.interface.temperton.o: ../../fft/fft.interface.temperton.f90
	$(FC) $(FFLAGS) ../../fft/fft.interface.temperton.f90  -c -o fft.interface.temperton.o

fft.o: ../../fft/fft.f90
	$(FC) $(FFLAGS) ../../fft/fft.f90 -c -o fft.o

fft_util.o: ../../fft/fft_util.f90
	$(FC) $(FFLAGS) ../../fft/fft_util.f90 -c -o fft_util.o

#spectra.o: ../../fft/spectra.f90
#	$(FC) $(FFLAGS) ../../fft/spectra.f90 -c -o spectra.o

write_amira_psi_format.o: write_amira_psi_format.f90
	$(FC) $(FFLAGS) write_amira_psi_format.f90 -c -o write_amira_psi_format.o

write_amira_am_format.o: write_amira_am_format.f90
	$(FC) $(FFLAGS) write_amira_am_format.f90 -c -o write_amira_am_format.o


clean:
	@\rm  $(CLEANFLS)

