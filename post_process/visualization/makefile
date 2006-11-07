# GNU Makefile for for c_wlt_turbstats program
# (Must use gnu make)
#

TOP = ../../

# include machine specific settings based on HOSTNAME environment variable
include $(TOP)makefiles.machine_specific/makefile.$(WLT_COMPILE_HOSTNAME)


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
ifeq ($(DB),db_lines)
	LOCAL_SUBSTITUTIONS=user_case.db_lines.o
else
	LOCAL_SUBSTITUTIONS=
endif
OBJ  	=     	user_case_stubs.o $(LOCAL_SUBSTITUTIONS) \
		shared_modules.o wlt_3d_main_vars.o debug_vars.o \
		wavelet_3d_vars.o io_3d_vars.o $(DATA_STRUCT_SPECIFIC_WLT_VARS) \
		wavelet_filters_vars.o elliptic_solve_3d_vars.o \
		additional_nodes.o \
		wavelet_3d.o coord_mapping.o $(DATA_STRUCT_SPECIFIC_WLT) \
                wavelet_filters.o vector_util.o util_3d.o \
		input_files_reader.o \
		${EOBJ} io_3d.o \
		tree.o interface.o amr.o #xx.o

# --- C tree ---
#NOUNDERSCORE = -assume nounderscore -names uppercase
FFLIB = /usr/lib/libstdc++.so.5
XLIB =  #-L/usr/X11R6/lib/ -lX11
# --- C tree ---

res2vis : $(OBJ) code1.f90 code_aux.f90
	$(FC) $(FFLAGS) $(OBJ) code_aux.f90 code1.f90 $(FFLIB) $(XLIB) \
	-o res2vis


$(OBJ): makefile

user_case_stubs.o: $(TOP)user_case_stubs.f90
	$(FC) $(FFLAGS) -c $(TOP)user_case_stubs.f90

user_case.db_lines.o: user_case.db_lines.f90
	$(FC) $(FFLAGS) user_case.db_lines.f90 -c

clean:
	@\rm -rf $(CLEANFLS)
distclean: clean
	@\rm -rf res2vis *~ *.vtk *.q *.xyz ParaViewTrace*

# --- C tree ---
CDIR = $(TOP)tree-c/
CC = icc
CCFLAG = -g #-Dxgraphics -Dfoolproof #-O3 -unroll3
XOBJ = 
tree.o: $(CDIR)tree.cc $(CDIR)$(XOBJ) $(CDIR)tree.h
	$(CC) $(CCFLAG) -c $(CDIR)tree.cc
interface.o: $(CDIR)interface.cc $(CDIR)$(XOBJ) $(CDIR)tree.h $(CDIR)interface.h $(CDIR)amr.h
	$(CC) $(CCFLAG) -c $(CDIR)interface.cc
xx.o: $(CDIR)xx.cc $(CDIR)xx.h
	$(CC) $(CCFLAG) -c $(CDIR)xx.cc
amr.o:  $(CDIR)tree.cc $(CDIR)interface.cc $(CDIR)amr.cc \
	$(CDIR)tree.h  $(CDIR)interface.h  $(CDIR)amr.h      # $(CDIR)xx.cc $(CDIR)xx.h
	$(CC) $(CCFLAG) -c $(CDIR)amr.cc
# --- C tree ---
