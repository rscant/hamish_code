#
# make file for HAMISH
#
# RSC 01-JAN-2008
# HDF5 after Judicael Grasset, Daresbury Laboratory 2021
#

# Fortran compiler
# modified for ARCHER
# modified for HDF5
FC = ftn
#FC = mpif77
#FC = h5pfc -g -fcheck=all -DHDF5 -cpp

# Compiler options
#
# Non-optimized compilation with bounds checking
#FFLAGS = -g -fimplicit-none -fbounds-check -Wall
# With traps and PIC
#FFLAGS = -g -fimplicit-none -fbounds-check -ffpe-trap=invalid,zero,denormal -fPIC -Wall
# With profiling
#FFLAGS = -pg -fimplicit-none -Wall
# With optimisation
#FFLAGS = -O3 -fimplicit-none -Wall
# modified for ARCHER2
FFLAGS = -O3 -fimplicit-none -fPIC -Wall -mcmodel=medium -fallow-argument-mismatch
# With optimisation and PIC
#FFLAGS = -O3 -fimplicit-none -fPIC -Wall

# Source files
SRC =   hamish.f steppr.f rhscel.f \
	csterm.f uhrate.f ehrate.f chrate.f \
        temper.f temprm.f tempin.f tempth.f enthpy.f cpmval.f cpaval.f \
	cpdval.f cvdval.f tranco.f trancd.f \
	rieman.f \
	crepol.f crepor.f creref.f crelib.f crestr.f creres.f crcond.f \
	cevlgp.f cevall.f cevalr.f \
       	cdvalx.f cdvaly.f cdvalz.f \
        cdvalc.f cdprim.f cdprmc.f c2valc.f c2prmc.f \
	cfluxf.f c2h2hf.f ch22hf.f cflbcf.f cfhtab.f \
	bcinit.f bcsync.f bcstep.f bcssym.f \
	bcdens.f bctemp.f bcvelc.f bcmasf.f bcpres.f \
        turbin.f partrb.f diftrb.f difcel.f difcbc.f \
        flamin.f erfunc.f erfinv.f \
	starth.f finish.f \
	output.f tempop.f reso1d.f \
	indata.f contin.f chemin.f conrep.f chmrep.f celrep.f \
	diffin.f difrep.f radcal.f radnin.f radrep.f \
	adaptm.f admchk.f dfinit.f refdat.f refcel.f resvar.f \
	derefn.f drfact.f drfgrc.f \
	refine.f refact.f refgrc.f refval.f \
	trebal.f retree.f releaf.f lhtree.f \
	adptin.f refdin.f \
	stinit.f stncon.f stngeo.f stncat.f stnlin.f stnrep.f stnout.f \
	adaptt.f dtinit.f rkstep.f rklast.f \
	sortem.f sortmc.f sortin.f sorti3.f sortri.f \
	remdup.f remdmc.f remdin.f remdi2.f remcen.f remdmi.f \
	svdcmp.f svbksb.f pythag.f \
	dbufup.f dunbuf.f dshift.f \
	pardom.f glodom.f contab.f domrep.f \
	parfer.f parbin.f parbal.f ptable.f partre.f parlay.f parcel.f \
	hdf5io.f \
	erinit.f erhand.f

# Include files
INC = com_hamish.h

# Libraries: need separate compilation in their own subdirectories
# FFTs; random number generators
# MPI libraries
LIBS = octlib/octlib.a mcmlib/mcmlib.a rndlib/rndlib.a parlib/parlib.a -lm

# Object files are the same as the source files but with .o rather than .f
OBJS=$(SRC:.f=.o)

# Default compilation of .f files to .o
.f.o: $(FC) $(INC) -c $<

# Full make of SENGA2
all: hamish

#hamish: $(OBJS)
#	$(FC) $(OBJS) -o hamish $(LIBS)

# Add -pg for profiling
hamish: $(OBJS)
	$(FC) $(OBJS) -o hamish $(LIBS)
#	$(FC) $(OBJS) -pg -o hamish $(LIBS)

# Command to clean up after
clean:
	$(RM) *.o hamish core
