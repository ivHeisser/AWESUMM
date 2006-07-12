# GNU Makefile for for convert_output_format program
# (Must use gnu make)
# This make file should not be called directly.
# TO run type: gmake convert 
# the the main directory ../.. 
#

# First, include the master makefile.  
# This low-level makefile assumes that make.globals  
# is two directories above the current directory.  
TOP = ../../
include $(TOP)makefile.globals


# Define rule to make .f90 and .f files
ifeq ($(FIX_LFCR),YES)
%.o : ../../%.f90
	dos2unix $<
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
else
%.o : ../../%.f90
	$(FC) -c $(FFLAGS) $(FPPFLAGS) $< -o $@
endif


# Define list of all object files to be made
#
ifneq (,$(findstring ENDIENNESS_SMALL,$(ENDIENNESS)))
   EOBJ    =  endienness_small.o
else
   EOBJ    =  endienness_big.o 
endif
#old OBJ  	=     	shared_modules.o  wavelet_3d.o $(DATA_STRUCT_SPECIFIC_WLT) \
#old		write_vtk_format.o write_raw_data.o write_amira_psi_format.o input_files_reader.o \
#old		${EOBJ} io_3d.o

OBJ  	=     	shared_modules.o wavelet_3d_vars.o additional_nodes.o io_3d_vars.o \
                $(DATA_STRUCT_SPECIFIC_WLT_VARS) wavelet_3d.o $(DATA_STRUCT_SPECIFIC_WLT) \
                vector_util.o user_case_stubs.o input_files_reader.o ${EOBJ} \
                elliptic_solve_3d_vars.o wavelet_filters_vars.o io_3d.o \
                write_vtk_format.o write_raw_data.o convert_output_format.o vtkXMLWriter-Golds.o

convert_output_format.out : $(OBJ) convert_output_format.f90
		dos2unix convert_output_format.f90
	$(FC) $(FFLAGS) $(OBJ)  convert_output_format.f90 -o convert_output_format.out

write_vtk_format.o : write_vtk_format.f90
		dos2unix $<
	$(FC) -c $(FFLAGS)   write_vtk_format.f90 -o write_vtk_format.o 

write_amira_psi_format.o : write_amira_psi_format.f90
		dos2unix $<
	$(FC) -c $(FFLAGS)   write_amira_psi_format.f90 -o write_amira_psi_format.o 

write_raw_data.o :  write_raw_data.f90
		dos2unix $<
	$(FC) -c $(FFLAGS)   write_raw_data.f90 -o write_raw_data.o 



$(OBJ): makefile

clean:
	@\rm $(CLEANFLS)

