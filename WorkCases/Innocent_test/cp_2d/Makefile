FC=ifort
#FC=gfortran
#COMPILE=$(FC) -c -O1 -fpp

# include machine specific settings based on WLT_COMPILE_HOSTNAME environment variable
ifndef WLT_COMPILE_HOSTNAME
$(error Please define WLT_COMPILE_HOSTNAME)
endif
include config/makefile.$(WLT_COMPILE_HOSTNAME)

COMPILE=$(FC) -c -g -warn nousage -warn errors -check bounds -check pointers -check uninit $(INCPATH)
LINK=$(FC) -g -warn nousage -warn errors -check bounds -check pointers -check uninit $(LIBPATH) -o
LIBRARY = -lnetcdf -lnetcdff
SRC_DIR = .
OBJ_DIR = obj

simulator_OBJ = $(OBJ_DIR)/m1qn3.o \
	$(OBJ_DIR)/conmin.o \
	$(OBJ_DIR)/ddot.o \
	$(OBJ_DIR)/general_constant.o \
	$(OBJ_DIR)/debug_tools.o \
	$(OBJ_DIR)/general_tools.o \
	$(OBJ_DIR)/randmod.o \
	$(OBJ_DIR)/random.o \
	$(OBJ_DIR)/nctools.o \
	$(OBJ_DIR)/conv_obs.o \
	$(OBJ_DIR)/ncconv_obs.o \
	$(OBJ_DIR)/covariance.o \
	$(OBJ_DIR)/cov_vars.o \
	$(OBJ_DIR)/com_tools.o \
	$(OBJ_DIR)/solver_tools.o \
	$(OBJ_DIR)/simul_tools.o \
	$(OBJ_DIR)/simulator.o

clean :
	rm -f $(OBJ_DIR)/*.o *.mod simulator  model_test

%.mod : $(OBJ_DIR)/%.o
	@#empty command

$(OBJ_DIR)/%.o : $(SRC_DIR)/%.f90
	$(COMPILE) -o $@ $<

#model_test
simulator: $(simulator_OBJ);
	$(LINK) simulator $(simulator_OBJ) $(LIBRARY)

model_test: general_constant.o general_tools.o debug_tools com_tools.o model_test.o;
	$(LINK) model_test model_test.o general_constant.o general_tools.o debug_tools.o com_tools.o

$(OBJ_DIR)/m1qn3.o : $(SRC_DIR)/m1qn3.f;
	$(COMPILE) -o $@ $<

$(OBJ_DIR)/ddot.o : $(SRC_DIR)/ddot.f;
	$(COMPILE) -o $@ $<
