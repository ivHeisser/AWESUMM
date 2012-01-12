
PROG = fwh3d

OBJS =	read_patches_ascii.o patches.o read_input.o read_patch_mm.o \
solver.o green2.o gauss.o output_Gpp.o nan.o divide.o mympi.o fwh3d.o \
mpi_not.o

LIBS =	-L. -lfftpack 

OPT = -g
OPT = -O3 -ip

CC = icc
CFLAGS = $(OPT)
CXX = icc
CXXFLAGS = -O3 -ip
FC = mpif77
FFLAGS = $(OPT)
F90 = mpif77
F90FLAGS = $(OPT) -DFLOATS='real(4)' -DCMPLX='complex(4)' \
-DMPI_FLOATS='MPI_REAL' 
LDFLAGS = 
EXEDIR = ./exe

all: $(PROG)

$(PROG): $(OBJS)
	$(F90) $(OPT) $(LDFLAGS) -o $(EXEDIR)/$@ $(OBJS) $(LIBS)

tar:
	tar -cvf fwh3d$(DATE).tar *.F90 *.F *.f *.f90 *.c *.h makefile exe/*.in
	gzip *.tar

clean:
	-rm -f *.o *.mod *.d *.pc *.pcl

.SUFFIXES: 
.SUFFIXES: $(SUFFIXES) .f90 .F90 .c .f .o

.c.o:
	$(CC) $(CFLAGS) -c $(INCDIRS) $< 

.f.o:
	$(FC) $(FFLAGS) -c $(INCDIRS) $< 

.F90.o:
	$(F90) $(F90FLAGS) -c $(INCDIRS) $< 

.f90.o:
	$(F90) $(F90FLAGS) -c $(INCDIRS) $< 


include make.dependencies

