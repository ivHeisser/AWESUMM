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

OBJ	=	autoCAD_geometry.o

ifeq ($(LINK),$(FC))
   LINKFLAGS:=${FFLAGS}
else
   LINKFLAGS:=${CCFLAG}
endif

EXEC = analyze_geometry.out

all: $(OBJ) analyze_geometry.o 
	$(LINK) $(LINKFLAGS) $(OBJ) $(LINKLIB) -o $(EXEC)

$(OBJ): makefile

clean:
	@\rm  -rf $(CLEANFLS)

distclean:
	@\rm -rf $(CLEANFLS)  analyze_geometry.out
