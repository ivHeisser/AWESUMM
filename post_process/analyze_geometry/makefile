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
ifneq (,$(findstring ENDIENNESS_SMALL,$(ENDIENNESS)))
   EOBJ    =  endienness_small.o
else
   EOBJ    =  endienness_big.o 
endif

OBJ	= shared_modules.o autoCAD_geometry.o analyze_geometry.local.o
OBJ2D	= shared_modules.o autoCAD_geometry.2D.local.o analyze_geometry.2D.local.o

ifeq ($(LINK),$(FC))
   LINKFLAGS:=${FFLAGS}
else
   LINKFLAGS:=${CCFLAG}
endif

EXEC = analyze_geometry.out
EXEC2D = analyze_geometry.2D.out

all: 3D 2D

2D: $(OBJ2D)
	$(LINK) $(LINKFLAGS) $(OBJ2D) -o $(EXEC2D) $(LINKLIB)

3D: $(OBJ)
	$(LINK) $(LINKFLAGS) $(OBJ) -o $(EXEC) $(LINKLIB)

$(OBJ2D): makefile

$(OBJ): makefile

clean:
	@\rm  -rf $(CLEANFLS)

distclean:
	@\rm -rf $(CLEANFLS)  $(EXEC2D) $(EXEC)
