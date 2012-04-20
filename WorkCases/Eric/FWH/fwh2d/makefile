PROG = fwh2d

# You can use green.o IF U2=0 and the code will run faster

OBJS =	fwh2d.o patches.o read_input.o read_patch_eric.o \
solver.o hankel_r4.o green.o output_Gpp.o nan.o

LIBS = -L./../fftpack -lfftpack -lc 


OPT = -O2 -ip

CC = icc
CFLAGS = $(OPT)
CXX = icc
CXXFLAGS = -O2
FC = ifort
FFLAGS = $(OPT)  
F90 = ifort
F90FLAGS = $(OPT) -DFLOATS='real(4)' -DCMPLX='complex(4)' -cpp 
LDFLAGS = 
EXEDIR = ./exe

# The following OBJS & LIBS & F90FLAGS are for double precision calculations

#OBJS = fwh2d.o patches.o read_input.o read_patch_eric.o \
#solver.o hankel.o green.o output_Gpp.o

#LIBS = -Lfftpack -lfftpack_dp -lc 

#F90FLAGS = $(OPT) -DFLOATS='real(8)' -DCMPLX='complex(8)' -cpp


all: $(PROG)

$(PROG): $(OBJS)
	$(F90) $(OPT) $(LDFLAGS) -o $(EXEDIR)/$@ $(OBJS) $(LIBS)

AUX:
	cc -O -o exe/pmax pmax.c -lm
	cc -O -o exe/obs obs.c -lm

tar:
	tar -cvf fwh2d$(DATE).tar *.F90 *.F *.f *.f90 *.c *.h make* mfile* exe/*.in
	gzip *.tar

clean:
	-rm -f *.o *.mod *.il *.pcl *.pc

.SUFFIXES: $(SUFFIXES) .f90 .F90 

.F90.o:
	$(F90) $(F90FLAGS) -c $(INCDIRS) $< 

.f90.o:
	$(F90) $(F90FLAGS) -c $(INCDIRS) $< 


include make.dependencies

