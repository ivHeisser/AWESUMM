FC=ifort
#FC=gfortran
#COMPILE=$(FC) -c -O1 -fpp 
COMPILE=$(FC) -c -g -warn nousage -warn errors -check bounds -check pointers -check uninit -I/usr/local/netcdf-4.1/include
#-I/home/vasilyev/library/include
#-I/opt/hpc/intel/include
# -fbounds-check -Wall -I/usr/lib/gfortran/modules/
LIBPATH = -L/usr/local/netcdf-4.1/lib
#-L/home/vasilyev/library/lib
#-L/usr/local/netcdf-4.1/lib
#-L/opt/hpc/intel/lib64
LINK=$(FC) -g -warn nousage -warn errors -check bounds -check pointers -check uninit $(LIBPATH) -o
LIBRARY = -lnetcdf -lnetcdff
SRC_DIR = .
OBJ_DIR = obj

simulator_OBJ = $(OBJ_DIR)/m1qn3.o \
	$(OBJ_DIR)/ddot.o \
	$(OBJ_DIR)/general_constant.o \
	$(OBJ_DIR)/general_tools.o \
	$(OBJ_DIR)/debug_tools.o \
	$(OBJ_DIR)/nctools.o \
	$(OBJ_DIR)/conv_obs.o \
	$(OBJ_DIR)/ncconv_obs.o \
	$(OBJ_DIR)/com_tools.o \
	$(OBJ_DIR)/solver_tools.o \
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

#general_constant.o : general_constant.f90;
#	$(COMPILE) $<
#
#general_tools.o : general_tools.f90 general_constant.mod;
#	$(COMPILE) $<
#
#debug_tools.o : debug_tools.f90 general_constant.mod;
#	$(COMPILE) $<
#
#nctools.o: nctools.f90 general_constant.mod;
#	$(COMPILE) $<
#
#conv_obs.o:	conv_obs.f90 general_constant.mod debug_tools.mod debug_tools.mod;
#	$(COMPILE) $<
#
#ncconv_obs.o:	ncconv_obs.f90 nctools.mod conv_obs.mod general_tools.mod debug_tools.mod;
#	$(COMPILE) $<
#
#com_tools.o : com_tools.f90 general_constant.mod general_tools.mod debug_tools.mod;
#	$(COMPILE) $<
#
#solver_tools.o : solver_tools.f90 general_constant.mod general_tools.mod debug_tools.mod;
#	$(COMPILE) $<
#
#simulator.o : simulator.f90 com_tools.mod solver_tools.mod;
#	$(COMPILE) $<
#
#model_test.o: model_test.f90 com_tools.mod
#	$(COMPILE) $<
