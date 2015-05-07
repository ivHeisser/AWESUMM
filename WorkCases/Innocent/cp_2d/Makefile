FC=ifort
#FC=gfortran
#COMPILE=$(FC) -c -O1 -fpp 
COMPILE=$(FC) -c -g -warn nousage -warn errors -check bounds -check pointers -check uninit -I/usr/local/netcdf-4.1/include
# -fbounds-check -Wall -I/usr/lib/gfortran/modules/
LIBPATH = -L/usr/local/netcdf-4.1/lib
LINK=$(FC) -g -warn nousage -warn errors -check bounds -check pointers -check uninit $(LIBPATH) -o
LIBRARY = -lnetcdf -lnetcdff

clean : 
	rm -f *.o *.mod simulator  model_test

%.mod : %.o
	@#empty command
#model_test 
simulator: m1qn3.o ddot.o general_constant.o general_tools.o debug_tools.o nctools.o conv_obs.o ncconv_obs.o com_tools.o simulator.o solver_tools.o;
	$(LINK) simulator simulator.o m1qn3.o ddot.o general_constant.o general_tools.o debug_tools.o nctools.o conv_obs.o ncconv_obs.o com_tools.o solver_tools.o $(LIBRARY)

model_test: general_constant.o general_tools.o debug_tools com_tools.o model_test.o;
	$(LINK) model_test model_test.o general_constant.o general_tools.o debug_tools.o com_tools.o

m1qn3.o : m1qn3.f;
	$(COMPILE) $<

ddot.o : ddot.f;
	$(COMPILE) $<

general_constant.o : general_constant.f90;
	$(COMPILE) $<

general_tools.o : general_tools.f90 general_constant.mod;
	$(COMPILE) $<

debug_tools.o : debug_tools.f90 general_constant.mod;
	$(COMPILE) $<

nctools.o: nctools.f90 general_constant.mod;
	$(COMPILE) $<

conv_obs.o:	conv_obs.f90 general_constant.mod debug_tools.mod debug_tools.mod;
	$(COMPILE) $<

ncconv_obs.o:	ncconv_obs.f90 nctools.mod conv_obs.mod general_tools.mod debug_tools.mod;
	$(COMPILE) $<

com_tools.o : com_tools.f90 general_constant.mod general_tools.mod debug_tools.mod;
	$(COMPILE) $<

solver_tools.o : solver_tools.f90 general_constant.mod general_tools.mod debug_tools.mod;
	$(COMPILE) $<

simulator.o : simulator.f90 com_tools.mod solver_tools.mod;
	$(COMPILE) $<

model_test.o: model_test.f90 com_tools.mod
	$(COMPILE) $<