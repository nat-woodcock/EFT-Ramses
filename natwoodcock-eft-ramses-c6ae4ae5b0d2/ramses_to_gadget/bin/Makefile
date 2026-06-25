#
# The compiler
# ------------
#
FC = ifort
#
# The key words of the compiler (optimization, etc)
# -----------------------------
#
# Activate the precompilation parameter OMP for calculations
# using openMP (-DOMP in most fortran90 compilers)
#
# Activate the precompilation parameter -DADD1US for
# fixing underscore problems while linking with fftw2.
#
# Activate big-endian/little-endian conversion compiling option when
# relevant to avoid problems while reading input simulations files.
#
#FCFLAGS=  -Vaxlib -CB -mcmodel=large -O -traceback
FCFLAGS=  -CB -mcmodel=large -O -traceback
#
# The path of FFTW2 (NOT 3) 
# -----------------
# 
# Use -lfftw -lrfftw for standard calculation
#
# Use  -lrfftw_threads -lrfftw -lfftw_threads -lfftw -lpthread for
# calculations with openMP.
#
#LIBS = -lrfftw_threads -lrfftw -lfftw_threads -lfftw -lpthread
#LIBS = $(LDFLAGS) -ldrfftw -ldfftw  -limf -lm
export RPATH=/cosma/local/Intel/Parallel_Studio_XE_2018/compilers_and_libraries_2018.2.199/linux/compiler/lib/intel64_lin/libimf.so
export LDFLAGS=-L/cosma/local/Intel/Parallel_Studio_XE_2018/compilers_and_libraries_2018.2.199/linux/compiler/lib/intel64_lin/libimf.so
 LIBS = $(LDFLAGS) -limf -lm

# In principle, no need to change anything from here.
INC =

OBJS =  ../src/gadget_ramses_tools.o \
        ../src/r2g_common.o \
        ../src/r2g.o

all:   r2g

r2g:  $(OBJS)
	 $(FC) $(FCFLAGS)  $(OBJS) -o $@ $(INC) $(LIBS)

clean: 
	/bin/rm  ../src/*.o *.mod 

.SUFFIXES:
.SUFFIXES: .f90 .F90 .o
.f90.o:
	$(FC) $(FCFLAGS)  $(INC) -c $< -o $@
.F90.o:
	$(FC) $(FCFLAGS)  $(INC) -c $< -o $@
