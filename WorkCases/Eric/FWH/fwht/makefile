PROG = fwht

OBJS = read_patches_ascii.o patches.o read_input.o read_patch_mm.o \
solver.o green2.o gauss.o mympi.o divide.o nan.o mpi_not.o

FOBJS = fwht.o output_Gpp.o $(OBJS) 


REOBJS = retime.o $(OBJS)

LIBS =	-L. -lfftpack

OPT = -O3

CC = icc
CFLAGS = $(OPT)
CXX = icc 
CXXFLAGS = -O3
FC = ifc 
FFLAGS = $(OPT)
F90 = ifc
F90FLAGS = $(OPT) -DFLOATS='real(4)' -DMPI_FLOATS='MPI_REAL'
LDFLAGS =
EXEDIR = ./exe


all: $(PROG)

$(PROG): $(FOBJS)
	$(F90) $(OPT) $(LDFLAGS) -o $(EXEDIR)/$@ $(FOBJS) $(LIBS)

retime: $(REOBJS)
	$(F90) $(OPT) $(LDFLAGS) -o $(EXEDIR)/$@ $(REOBJS) $(LIBSre)

tar:
	tar -cvf fwht$(DATE).tar *.F90 *.F *.f *.f90 *.c *.h makefile exe/*.in
	gzip *.tar

clean:
	-rm -f *.o *.mod

.SUFFIXES:

.SUFFIXES: .c .f .F .f90 .F90 .o

.c.o:
	$(CC) $(CFLAGS) -c $(INCDIRS) $< 

.f.o:
	$(FC) $(FFLAGS) -c $(INCDIRS) $< 

.F.o:
	$(FC) $(FFLAGS) -c $(INCDIRS) $< 

.F90.o:
	$(F90) $(F90FLAGS) -c $(INCDIRS) $< 

.f90.o:
	$(F90) $(F90FLAGS) -c $(INCDIRS) $< 


include make.dependencies

