FC=ifort
#FC=gfortran
COMPILE=$(FC) -c
# -fbounds-check -Wall -I/usr/lib/gfortran/modules/
LINK=$(FC) -g -o

clean : 
	rm -f *.o *.mod assim model_test

%.mod : %.o
	@#empty command

assim: model_test simulator.o m1qn3.o ddot.o com_tools.o;
	$(LINK) assim simulator.o m1qn3.o ddot.o com_tools.o

model_test: model_test.o com_tools.o;
	$(LINK) model_test model_test.o com_tools.o

m1qn3.o : m1qn3.f;
	$(COMPILE) $<

ddot.o : ddot.f;
	$(COMPILE) $<

com_tools.o : com_tools.f90;
	$(COMPILE) $<

simulator.o : simulator.f90 com_tools.mod;
	$(COMPILE) $<

model_test.o: model_test.f90 com_tools.mod
	$(COMPILE) $<