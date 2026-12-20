# Compiler and flags
Exe = ../TBSBIEM-v2.0.0-MPI
FC = mpif90
# (v9) no managed memory: device data are handled explicitly in mpi_conv.cuf
FCFLAGS = -acc -cuda -fast -O3 -DUSE_PINNED
# (v10) -DUSE_PINNED: page-locked host arrays for GPU transfers; remove it if it gives trouble
 
LDFLAGS = -fopenmp -Mfree -Mpreprocess
LIBS = -cudalib=cufft


# Test mode flag (set TEST=1 to enable)
ifdef TEST
    FCFLAGS += -DTEST
    Exe := $(Exe)-TEST
endif

ifdef Minfo
    FCFLAGS  += -g -Minfo=accel
endif

Files = kernel_new.cuf cuFFT2D.cuf mpi_conv.cuf main.cuf 
Obs = $(Files:.cuf=.o)

# Linking

                                                                     
$(Exe): $(Obs)
	$(FC) $(FCFLAGS) $(LDFLAGS) -o $(Exe) $(Obs) $(LIBS)

# Compilation
%.o: %.cuf
	$(FC) $(FCFLAGS) $(LDFLAGS) -c $<

              
clean:
	rm -f $(Obs) $(Exe) *.mod

               
.PHONY: clean